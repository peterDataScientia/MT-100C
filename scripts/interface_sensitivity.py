"""Interface recombination diagnostic. Assumed neutral midgap-like traps, not measurements."""
import csv, math, shutil, re
from datetime import datetime
from pathlib import Path
from scripts import spectral_calibration as spec
from scripts import optical_sweep as opt
ROOT=Path(__file__).resolve().parents[1]
# Left-to-right definition: Spiro / Sb2Se3 / CdS / SnO2.
PROFILES={'back_1e11':(1,1e11),'back_1e13':(1,1e13),'front_1e11':(2,1e11),'front_1e13':(2,1e13),'front_1e14':(2,1e14)}
def prepare(home,label):
    base=spec.prepare(home,'combined')
    tag='D20_if_'+label
    raw=(home/'def'/(base+'.def')).read_bytes().replace((base+'.abs').encode(),(tag+'.abs').encode())
    # SCAPS 3.3.07 cannot create the first interface defect through add_default.
    # Insert the native definition block, matching bundled CdTe/CIGS examples.
    case=PROFILES[label]
    entries=[(*case,0.60)] if isinstance(case,tuple) else case
    for i,nt,energy in entries:
        positions=list(re.finditer(rb'(?m)^interface properties\r?\n',raw))
        assert len(positions)==3
        pos=positions[i-1].end()
        next_layer=re.search(rb'(?m)^layer\r?\n',raw[pos:])
        assert next_layer
        end=pos+next_layer.start()
        block=(
            'interface recombination\r\n\r\n'
            'type : neutral\r\n'
            'sigma_nleft : 1.000e-19 [m^2]\r\n'
            'sigma_nright : 1.000e-19 [m^2]\r\n'
            'sigma_pleft : 1.000e-19 [m^2]\r\n'
            'sigma_pright : 1.000e-19 [m^2]\r\n'
            'Tunneling to trap: 0 (0: no tunneling, 1: with tunneling)\r\n'
            'Relative electron mass :  1.00e+00\r\n'
            'Relative hole mass :  1.00e+00\r\n'
            'energy distribution : single\r\n'
            'Reference for defect energy :  3 ; 3 = above highest EV; 4 = below lowest EC; 5 = above Ei left; 6 = above Ei right; 7 = above EV left; 8 = above EV right; 9 = above middle of interface gap\r\n'
            f'Et :  {energy:.3f} [eV]\r\n'
            'Ekar :  0.10 [eV]\r\n'
            f'N : {nt*1e4:.8e} [/m^2]\r\n\r\n\r\n'
        ).encode('ascii')
        raw=raw[:end].rstrip()+b'\r\n\r\n'+block+raw[end:]
    (home/'def'/(tag+'.def')).write_bytes(raw)
    shutil.copyfile(home/'absorption'/(base+'.abs'),home/'absorption'/(tag+'.abs'))
    return tag
def interface_commands(label):
    return []

def main():
    import argparse
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--prepare-only',type=Path)
    parser.add_argument('--refine',action='store_true')
    parser.add_argument('--mechanisms',action='store_true')
    parser.add_argument('--iv-only',action='store_true')
    
    args=parser.parse_args()
    if args.refine:
        PROFILES.clear()
        PROFILES.update({'back_2e13':(1,2e13),'back_5e13':(1,5e13),'back_1e14':(1,1e14),'back_2e14':(1,2e14),'front_1e13':(2,1e13),'front_1e14':(2,1e14)})
    if args.mechanisms:
        PROFILES.clear()
        PROFILES.update({'back_E020':[(1,1e13,0.2)],'back_E040':[(1,1e13,0.4)],'back_E080':[(1,1e13,0.8)],'dual_front_1e13':[(1,1e13,0.6),(2,1e13,0.6)],'dual_front_5e13':[(1,1e13,0.6),(2,5e13,0.6)],'dual_front_1e14':[(1,1e13,0.6),(2,1e14,0.6)]})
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
            if args.iv_only:
                script='\n'.join(line for line in script.splitlines() if not line.startswith(('action qe.','save results.qe ')))+'\n'
            (dest/(tag+'.script')).write_text(script)
            for sub,ext in [('def','.def'),('absorption','.abs')]:
                shutil.copyfile(s.home/sub/(tag+ext),dest/(tag+ext))
            row={'case':label,'status':'failed'}
            print('Running',tag,flush=True)
            try:
                out=anyio.run(Runner(s).run,script,[tag+'.iv'] if args.iv_only else [tag+'.iv',tag+'.qe'])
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
                    if not args.iv_only:
                        for line in (dest/(tag+'.qe')).read_text(errors='replace').splitlines():
                            try:
                                x,y,e=map(float,line.split())
                            except ValueError: continue
                            if 300<=x<=1100 and 0<=y<=100: qe[x]=y
                    if all(x in qe for x,y in targets):
                        row['EQE_RMSE_pp']=math.sqrt(sum((qe[x]-y)**2 for x,y in targets)/len(targets))
                    row['status']='ok' if all(k in row for k in fields[2:10] if not (args.iv_only and k=='EQE_RMSE_pp')) else 'incomplete'
            except Exception as exc: row['errors']=repr(exc)
            writer.writerow(row); f.flush(); print(row,flush=True)
    print('RESULTS:',dest)
    print((dest/'summary.csv').read_text())

if __name__=='__main__': main()

