"""Provisional Salem 2023 benchmark (DOI 10.1088/2515-7655/acf688).
Tables 1-3: published layer parameters and targets. Supplement S2/S3 not verified:
contact velocities, interface cross sections, Gaussian widths and optics are
provisional. Never label this an exact reproduction or a calibrated Cao device.
"""
import argparse, csv, re, shutil
from pathlib import Path
from datetime import datetime
from scripts import spectral_calibration as spec
from scripts import interface_sensitivity as iface
from scripts import optical_sweep as opt

ROOT=Path(__file__).resolve().parents[1]
TARGET=dict(Voc_V=.466,Jsc_mA_cm2=33.64,FF_pct=67.06,PCE_pct=10.51)
# thickness nm, Eg, chi, eps, mu_n/p cm2/Vs, Nc/v cm-3, Na/d cm-3
LAYERS={
 'Spiro_OMeTAD':(150,3.17,2.05,3,2e-4,2e-4,2.2e18,1.8e19,2e19,0),
 'Sb2Se3':(260,1.2,4.13,10,5,1.5,2.2e18,1.8e19,7.25e15,0),
 'CdS':(60,2.3,4.23,10,100,25,2.2e18,1.9e19,0,1e17),
}
def replace_one(raw, pattern, value):
    result,n=re.subn(pattern,lambda m:value(m),raw,flags=re.M)
    if n!=1: raise ValueError((pattern,n))
    return result

def prepare(home):
    # Reuse tested interface serialization then discard SnO2, not present in Salem.
    label='salem2023_provisional_seed'
    iface.PROFILES[label]=[(1,5e12,.6),(2,5e12,.6)]
    seed=iface.prepare(home,label)
    raw=(home/'def'/(seed+'.def')).read_bytes().decode('ascii')
    raw=raw.replace('\r\n','\n')
    # Preserve the two interfaces in the three-layer device.
    start=raw.index('\ninterface properties\n',raw.index('\nname : CdS\n'))
    end=raw.index('\nfront contact\n',start)
    raw=raw[:start]+'\n'+raw[end:]
    for layer,vals in LAYERS.items():
        t,eg,chi,eps,mn,mp,nc,nv,na,nd=vals
        raw=replace_one(raw,r'(^name : '+re.escape(layer)+r'\n)d : [^\n]+',lambda m:m[1]+f'd : {t*1e-9:.8e} [m]')
        for field,value in [('Eg',eg),('chi',chi),('eps',eps),('mu_n',mn*1e-4),('mu_p',mp*1e-4),('Nc',nc*1e6),('Nv',nv*1e6),('Na(y)',na*1e6),('Nd(y)',nd*1e6)]:
            raw=spec.change_layer(raw,layer,field,value)
    # Remove invented bulk defects in transport layers; replace absorber with
    # two discrete acceptor approximations to published Gaussian distributions.
    for layer in LAYERS:
        pattern=r'(^name : '+re.escape(layer)+r'\n[\s\S]*?)\nsrhrecombination\n[\s\S]*?(?=\ninterface properties\n|\nfront contact\n)'
        def bulk(m):
            if layer!='Sb2Se3': return m[1]+'\n'
            blocks=[]
            for et,nt,sigma in [(0.609,1e13,3.23e-17),(0.691,4.27e12,3.3e-15)]:
                # Same cross section for both carriers provisionally.
                n=nt*1e6
                profile='\t'.join([f'{n:.8e}']*3+['1.000000e+00']*2+[f'{n:.8e}']*2+['0','1','[/m^3]'])
                blocks.append(f'\nsrhrecombination\n\ntype : single acceptor ( 1 level(s) )\nenergy distribution : single\nReference for defect energy :  0 ; above EV\nEkar :  0.1000 [eV]\nNt(x) :\t{profile}\nprofile : homogenous\nLkar : 1.000e+00 [m]\nNleft : {n:.8e} [/m^3]\nNright : {n:.8e} [/m^3]\nleveltype : acceptor\nsigma_n : {sigma*1e-4:.8e} [m^2]\nsigma_p : {sigma*1e-4:.8e} [m^2]\nEt : {et} [eV]\n')
            return m[1]+''.join(blocks)
        raw=replace_one(raw,pattern,bulk)
    raw=replace_one(raw,r'(^front contact\n[\s\S]*?^Fi_m : )[^\n]+',lambda m:m[1]+'4.70 [eV]')
    tag='Salem2023_provisional'
    # Use unscaled original absorber proxy, not Cao-fit spectral scaling.
    raw=raw.replace(seed+'.abs',tag+'.abs')
    shutil.copyfile(ROOT/'pilot/absorption'/opt.BASE,home/'absorption'/(tag+'.abs'))
    assert raw.count('\nlayer\n')==3 and raw.count('\ninterface recombination\n')==2
    assert raw.count('\nsrhrecombination\n')==2
    (home/'def'/(tag+'.def')).write_bytes(raw.replace('\n','\r\n').encode('ascii'))
    return tag

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--prepare-only',type=Path)
    args=p.parse_args()
    if args.prepare_only:
        print(prepare(args.prepare_only)); return
    import anyio
    from scaps_mcp.config import load_settings
    from scaps_mcp.runner import Runner
    s=load_settings(); tag=prepare(s.home)
    dest=ROOT/'runs'/('salem_'+datetime.now().strftime('%Y%m%d_%H%M%S'))
    dest.mkdir(parents=True)
    shutil.copyfile(s.home/'def'/(tag+'.def'),dest/(tag+'.def'))
    for mode in ('light','dark','qe'):
        q=tag+'_'+mode
        ext='qe' if mode=='qe' else 'iv'
        actions=['action qe.startlambda 300','action qe.stoplambda 1100','action qe.increment 10','action qe.doqe'] if mode=='qe' else ['action iv.startV 0','action iv.stopV 0.60','action iv.increment 0.005','action iv.doiv']
        script='\n'.join(['set quitscript.quitSCAPS','set errorhandling.overwritefile','clear all',f'load definitionfile {tag}.def','load spectrumfile AM1_5G 1 sun.spe','clear actions','action '+('dark' if mode=='dark' else 'light'),'action workingpoint.temperature 298.15',*actions,'calculate singleshot',f'save results.{ext} {q}.{ext}'])+'\n'
        (dest/(q+'.script')).write_text(script)
        out=anyio.run(Runner(s).run,script,[q+'.'+ext])
        for name,path in out.files.items(): shutil.copyfile(path,dest/name)
        print(mode, 'errors:',out.errors,'timeout:',out.timed_out,flush=True)
        if mode=='light' and not out.errors and not out.timed_out and (dest/(q+'.iv')).exists():
            file=dest/(q+'.iv')
            rows=[]
            for line in file.read_text(errors='replace').splitlines():
                if len(line.split())!=11: continue
                try: v,j,*_=map(float,line.split())
                except ValueError: continue
                if 0<=v<=.600001: rows.append(j)
            if rows and min(rows)<=0<=max(rows):
                metrics=opt.metrics(file)
                print('Provisional results:',metrics,'Published simulation target:',TARGET)
                with (dest/'comparison.csv').open('w',newline='') as f:
                    w=csv.writer(f); w.writerow(['metric','simulation','published','difference'])
                    for k,t in TARGET.items():
                        if k in metrics: w.writerow([k,metrics[k],t,metrics[k]-t])
            else: print('Incomplete: no current crossing')
    print('RESULTS:',dest)

if __name__=='__main__': main()
