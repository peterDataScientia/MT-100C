"""Exploratory one-factor Salem absorber thickness sweep; not independent validation."""
import csv, hashlib, re, shutil
from datetime import datetime
from scripts.salem_audit import ROOT,TAG,rows
from scripts import optical_sweep as opt
THICKNESSES=(100,150,200,260,300,400,550,800,1200)
def main():
    import anyio
    from scaps_mcp.config import load_settings
    from scaps_mcp.runner import Runner
    s=load_settings()
    ref=sorted(p.parent for p in (ROOT/'runs').glob('salem_*/eqe_current_check.csv'))[-1]
    with (ref/'eqe_current_check.csv').open() as f:
        check=next(csv.DictReader(f))
    if abs(float(check['relative_difference_pct']))>3: raise ValueError('Reference EQE check failed')
    raw=(ref/(TAG+'.def')).read_bytes()
    alpha=ref/(TAG+'.abs')
    spectrum=ref/'AM1_5G 1 sun.spe'
    if hashlib.sha256(spectrum.read_bytes()).hexdigest()!=hashlib.sha256((s.home/'spectrum'/spectrum.name).read_bytes()).hexdigest():
        raise ValueError('Spectrum changed since benchmark')
    shutil.copyfile(alpha,s.home/'absorption'/alpha.name)
    dest=ROOT/'runs'/('salem_thickness_'+datetime.now().strftime('%Y%m%d_%H%M%S'))
    dest.mkdir(parents=True)
    shutil.copyfile(alpha,dest/alpha.name)
    shutil.copyfile(spectrum,dest/spectrum.name)
    shutil.copyfile(ref/(TAG+'.def'),dest/'reference.def')
    (dest/'reference_run.txt').write_text(str(ref))
    fields=['thickness_nm','status','Voc_V','Jsc_mA_cm2','FF_pct','PCE_pct','Jgen_mA_cm2','Jrec_mA_cm2','errors']
    with (dest/'summary.csv').open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=fields,extrasaction='ignore')
        writer.writeheader()
        for t in THICKNESSES:
            tag='Salem_fixed_'+str(t)+'nm'
            model,n=re.subn(rb'(^name : Sb2Se3\r?\nd : )[^\r\n]+',lambda m:m[1]+f'{t*1e-9:.8e} [m]'.encode(),raw,flags=re.M)
            if n!=1:raise ValueError('Absorber thickness field not unique')
            (dest/(tag+'.def')).write_bytes(model)
            (s.home/'def'/(tag+'.def')).write_bytes(model)
            script='\n'.join(['set quitscript.quitSCAPS','set errorhandling.overwritefile','clear all',f'load definitionfile {tag}.def','load spectrumfile AM1_5G 1 sun.spe','clear actions','action light','action workingpoint.temperature 298.15','action iv.startV 0','action iv.stopV 0.60','action iv.increment 0.005','action iv.doiv','calculate singleshot',f'save results.iv {tag}.iv'])+'\n'
            (dest/(tag+'.script')).write_text(script)
            out=anyio.run(Runner(s).run,script,[tag+'.iv'])
            for name,path in out.files.items():shutil.copyfile(path,dest/name)
            row=dict(thickness_nm=t,status='failed',errors=str(out.errors))
            p=dest/(tag+'.iv')
            if p.exists() and not out.timed_out:
                a=rows(p,11)
                if len(a)==121 and min(x[1] for x in a)<=0<=max(x[1] for x in a) and not out.errors:
                    row.update(opt.metrics(p));row['status']='ok'
                else:row['status']='incomplete'
            writer.writerow(row);f.flush();print(row,flush=True)
            if t==260 and (row['status']!='ok' or abs(row['Jsc_mA_cm2']-33.87840485)>.1 or abs(row['PCE_pct']-10.746)>.1):
                raise ValueError('260 nm reference drift: inspect inputs before interpreting sweep')
    print('RESULTS:',dest)
if __name__=='__main__':main()
