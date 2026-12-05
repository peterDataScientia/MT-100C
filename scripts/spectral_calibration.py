"""D20 diagnostic runs: measured band alignment and provisional spectral sensitivity."""
import csv
import math
import re
import shutil
from datetime import datetime
from pathlib import Path
from scripts import optical_sweep as opt

ROOT = Path(__file__).resolve().parents[1]
BASE = ROOT / 'pilot' / 'def' / 'Sb2Se3_D20_pilot.def'
ABS = ROOT / 'pilot' / 'absorption'
# Prespecified sensitivity profiles, not measured absorption coefficients.
# Short-wave suppression and near-edge enhancement are tested independently.
PROFILES = {
    'alignment': (1.0, 1.0),
    'shortwave': (0.5, 1.0),
    'rededge': (1.0, 4.0),
    'combined': (0.5, 4.0),
}

def interp(x, knots):
    if x <= knots[0][0]: return knots[0][1]
    for (a,y),(b,z) in zip(knots,knots[1:]):
        if x <= b: return y+(z-y)*(x-a)/(b-a)
    return knots[-1][1]

def change_layer(raw, layer, field, value):
    pattern = r'(^name : '+re.escape(layer)+r'\r?\n[\s\S]*?^'+re.escape(field)+r' :\t)([^\r\n]+)'
    def rewrite(m):
        p = m.group(2).split('\t')
        assert len(p)==10, (field,p)
        for i in (0,1,2,5,6): p[i]=f'{value:.8e}'
        return m.group(1)+'\t'.join(p)
    raw, n = re.subn(pattern,rewrite,raw,flags=re.M)
    assert n==1,(layer,field,n)
    return raw

def prepare(home, label):
    short, red = PROFILES[label]
    tag = 'D20_spec_'+label
    for sub in ('def','absorption'): (home/sub).mkdir(parents=True,exist_ok=True)
    raw = BASE.read_bytes().decode('ascii')
    for layer,field,val in [('CdS','chi',3.92),('Sb2Se3','chi',4.26),('Spiro_OMeTAD','Eg',3.10)]:
        raw = change_layer(raw,layer,field,val)
    # Keep independently extracted absorber Eg=1.203 eV (rounded figure gives 1.20).
    name = tag+'.abs'
    assert raw.count(opt.BASE)==2
    (home/'def'/(tag+'.def')).write_bytes(raw.replace(opt.BASE,name).encode('ascii'))
    lines=['/ Provisional spectral sensitivity; NOT measured absorption','/ lambda nm alpha m^-1']
    for line in (ABS/opt.BASE).read_text().splitlines():
        if not line.strip() or line.startswith('/'): continue
        wl,a=map(float,line.split())
        factor=interp(wl,[(250,short),(450,short),(600,1),(800,1),(950,red),(1033,red),(1200,red)])
        lines.append(f'{wl:g} {a*1.389*factor:.8e}')
    (home/'absorption'/name).write_text('\n'.join(lines)+'\n',encoding='ascii')
    for file in ['Spiro_transparent_proxy.abs','CdS-base.abs','SnOx-base.abs']:
        # Do not overwrite built-in files already installed.
        dest=home/'absorption'/file
        if not dest.exists() and (ABS/file).exists(): shutil.copyfile(ABS/file,dest)
    return tag

def main():
    import argparse
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--prepare-only',type=Path)
    parser.add_argument('--retry-bulk',action='store_true',help='Use observed converged voltage limits for bulk diagnostics')
    args=parser.parse_args()
    if args.prepare_only:
        for label in PROFILES: print(prepare(args.prepare_only,label))
        return
    import anyio
    from scaps_mcp.config import load_settings
    from scaps_mcp.runner import Runner
    s=load_settings()
    dest=ROOT/'runs'/('spectral_'+datetime.now().strftime('%Y%m%d_%H%M%S'))
    dest.mkdir(parents=True)
    targets=[]
    with (ROOT/'data'/'D20_fig5_approx_digitized.csv').open() as f:
        for row in csv.DictReader(f):
            if row['curve']=='EQE': targets.append((float(row['x']),float(row['y'])))
    fields=['case','status','Voc_V','Jsc_mA_cm2','FF_pct','PCE_pct','Jgen_mA_cm2','Jrec_mA_cm2','EQE_RMSE_pp','run_id','errors']
    with (dest/'summary.csv').open('w',newline='') as f:
        writer=csv.DictWriter(f,fields); writer.writeheader()
        for label in PROFILES:
            if args.retry_bulk and label=='bulk_reference': continue
            stop = {'bulk_sigma_1e14':0.77,'bulk_sigma_1e13':0.765,'bulk_sigma_1e12':0.765,'bulk_midgap':0.77,'bulk_midgap_sigma_1e13':0.765}.get(label,0.81) if args.retry_bulk else 0.81
            tag=prepare(s.home,label)
            script='\n'.join(['set quitscript.quitSCAPS','set errorhandling.overwritefile','clear all',f'load definitionfile {tag}.def','load spectrumfile AM1_5G 1 sun.spe','clear actions','action light','action workingpoint.temperature 298.15','action iv.startV 0',f'action iv.stopV {stop}','action iv.increment 0.005','action iv.doiv','action qe.startlambda 300','action qe.stoplambda 1100','action qe.increment 10','action qe.doqe','calculate singleshot',f'save results.iv {tag}.iv',f'save results.qe {tag}.qe'])+'\n'
            (dest/(tag+'.script')).write_text(script)
            for sub,ext in [('def','.def'),('absorption','.abs')]:
                shutil.copyfile(s.home/sub/(tag+ext),dest/(tag+ext))
            row={'case':label,'status':'failed'}
            print('Running',tag,flush=True)
            try:
                out=anyio.run(Runner(s).run,script,[tag+'.iv',tag+'.qe'])
                row.update(run_id=out.run_id,errors=str(out.errors))
                for name,path in out.files.items(): shutil.copyfile(path,dest/name)
                if not out.errors and not out.timed_out:
                    row.update(opt.metrics(dest/(tag+'.iv')))
                    # Do not accept extrapolated Voc or FF/PCE without a zero-current crossing.
                    currents=[]
                    for line in (dest/(tag+'.iv')).read_text(errors='replace').splitlines():
                        if len(line.split())==11:
                            try: v,j,*rest=map(float,line.split())
                            except ValueError: continue
                            if 0<=v<=stop+0.000001: currents.append(j)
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
                    row['status']='ok' if all(k in row for k in fields[2:9]) else 'incomplete'
            except Exception as exc: row['errors']=repr(exc)
            writer.writerow(row); f.flush(); print(row,flush=True)
    print('RESULTS:',dest)
    print((dest/'summary.csv').read_text())

if __name__=='__main__': main()
