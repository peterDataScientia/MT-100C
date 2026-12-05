"""Interface recombination diagnostic. Assumed neutral midgap-like traps, not measurements."""
import csv, math, shutil
from datetime import datetime
from pathlib import Path
from scripts import spectral_calibration as spec
from scripts import optical_sweep as opt
ROOT=Path(__file__).resolve().parents[1]
# Left-to-right definition: Spiro / Sb2Se3 / CdS / SnO2.
PROFILES={'reference':(0,0), 'back_1e11':(1,1e11),'back_1e13':(1,1e13),'front_1e11':(2,1e11),'front_1e13':(2,1e13),'front_1e14':(2,1e14)}
def prepare(home,label):
    base=spec.prepare(home,'combined')
    tag='D20_if_'+label
    raw=(home/'def'/(base+'.def')).read_bytes().replace((base+'.abs').encode(),(tag+'.abs').encode())
    (home/'def'/(tag+'.def')).write_bytes(raw)
    shutil.copyfile(home/'absorption'/(base+'.abs'),home/'absorption'/(tag+'.abs'))
    return tag
def interface_commands(label):
    i,nt=PROFILES[label]
    if not i: return []
    p=f'set interface{i}.IFdefect1.'
    return [p+'add_default',p+'singlelevel',p+'neutral',p+'abovehighestEV',p+'Et 0.6',p+f'Ntotal {nt:g}',p+'capture_cross_section.electrons 1e-15',p+'capture_cross_section.holes 1e-15']

def main():
    import argparse
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--prepare-only',type=Path)
    
    args=parser.parse_args()
    if args.prepare_only:
        for label in PROFILES: print(prepare(args.prepare_only,label))
        return
    import anyio
    from scaps_mcp.config import load_settings
    from scaps_mcp.runner import Runner
    s=load_settings()
    dest=ROOT/'runs'/('interface_'+datetime.now().strftime('%Y%m%d_%H%M%S'))
    dest.mkdir(parents=True)
    targets=[]
    with (ROOT/'data'/'D20_fig5_approx_digitized.csv').open() as f:
        for row in csv.DictReader(f):
            if row['curve']=='EQE': targets.append((float(row['x']),float(row['y'])))
    fields=['case','status','Voc_V','Jsc_mA_cm2','FF_pct','PCE_pct','Jgen_mA_cm2','Jrec_mA_cm2','EQE_RMSE_pp','J_at_042','run_id','errors']
    with (dest/'summary.csv').open('w',newline='') as f:
        writer=csv.DictWriter(f,fields); writer.writeheader()
        for label in PROFILES:
            stop = 0.60
            tag=prepare(s.home,label)
            script='\n'.join(['set quitscript.quitSCAPS','set errorhandling.overwritefile','clear all',f'load definitionfile {tag}.def',*interface_commands(label),f'save settings.definitionfile {tag}_applied.def','load spectrumfile AM1_5G 1 sun.spe','clear actions','action light','action workingpoint.temperature 298.15','action iv.startV 0',f'action iv.stopV {stop}','action iv.increment 0.005','action iv.doiv','action qe.startlambda 300','action qe.stoplambda 1100','action qe.increment 10','action qe.doqe','calculate singleshot',f'save results.iv {tag}.iv',f'save results.qe {tag}.qe'])+'\n'
            (dest/(tag+'.script')).write_text(script)
            for sub,ext in [('def','.def'),('absorption','.abs')]:
                shutil.copyfile(s.home/sub/(tag+ext),dest/(tag+ext))
            row={'case':label,'status':'failed'}
            print('Running',tag,flush=True)
            try:
                out=anyio.run(Runner(s).run,script,[tag+'.iv',tag+'.qe'])
                row.update(run_id=out.run_id,errors=str(out.errors))
                for name,path in out.files.items(): shutil.copyfile(path,dest/name)
                applied=s.home/'def'/(tag+'_applied.def')
                if applied.exists(): shutil.copyfile(applied,dest/applied.name)
                if not out.errors and not out.timed_out:
                    row.update(opt.metrics(dest/(tag+'.iv')))
                    # Do not accept extrapolated Voc or FF/PCE without a zero-current crossing.
                    currents=[]
                    for line in (dest/(tag+'.iv')).read_text(errors='replace').splitlines():
                        if len(line.split())==11:
                            try: v,j,*rest=map(float,line.split())
                            except ValueError: continue
                            if 0<=v<=stop+0.000001: currents.append(j)
                            if abs(v-0.42)<0.000001: row['J_at_042']=j
                    if not currents or min(currents)>0 or max(currents)<0:
                        for key in ('Voc_V','FF_pct','PCE_pct'): row.pop(key,None)
                        row['errors']='No zero-current crossing within converged voltage range'
                    qe={}
                    for line in (dest/(tag+'.qe')).read_text(errors='replace').splitlines():
                        try:
                            x,y,e=map(float,line.split())
                        except ValueError: continue
                        if 300<=x<=1100 and 0<=y<=100: qe[x]=y
                    if all(x in qe for x,y in targets):
                        row['EQE_RMSE_pp']=math.sqrt(sum((qe[x]-y)**2 for x,y in targets)/len(targets))
                    row['status']='ok' if all(k in row for k in fields[2:10]) else 'incomplete'
            except Exception as exc: row['errors']=repr(exc)
            writer.writerow(row); f.flush(); print(row,flush=True)
    print('RESULTS:',dest)
    print((dest/'summary.csv').read_text())

if __name__=='__main__': main()
