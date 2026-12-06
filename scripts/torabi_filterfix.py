"""Torabi T400 pre-PAT diagnostic with explicit incident optical filter, not calibrated or an exact reproduction.
CdSe 100 nm, Eg 1.7, absorber 400 nm, effective Na 4.6e16: Torabi 2025 ch 5/7.
CdSe chi 4.35: https://journal.hep.com.cn/foe/EN/1159648942835163842
CdSe eps 8.92: https://arxiv.org/pdf/2003.00471
CdSe DOS from bulk masses 0.13,0.44 m0 (doi:10.1155/2014/939423).
Mobilities, doping of CdSe, SnO2 thickness (40 nm), defects, contact work
functions and absorber optics are provisional priors, not measured Torabi values.
FTO represented by front boundary. CdSe transmission is effective attenuation
proxy, not intrinsic alpha; front contact transmission 0.73 partitions long-wave loss (SCAPS 2903 scripting manual p.9).
No JV-derived resistance is applied in this initial diagnostic.
"""
import argparse,csv,math,re,shutil
from pathlib import Path
from datetime import datetime
from scripts import spectral_calibration as spec, optical_sweep as opt
ROOT=Path(__file__).resolve().parents[1]
TAG='Torabi_T400_filterfix'
TARGET=dict(Voc_V=.279,Jsc_mA_cm2=24.3,FF_pct=41.2,PCE_pct=2.8)

def prepare(home):
    for sub in ('def','absorption'): (home/sub).mkdir(parents=True,exist_ok=True)
    raw=spec.BASE.read_text()
    # Remove HTL and its interface; native back contact now touches absorber.
    start=raw.index('\nlayer\n')
    end=raw.index('\nlayer\n',start+1)
    raw=raw[:start]+raw[end:]
    raw=raw.replace('name : CdS\n','name : CdSe\n').replace('CdS-base.abs',TAG+'_CdSe.abs')
    for layer,t,values in [
        ('Sb2Se3',400,{'Na(y)':4.6e22,'Eg':1.2,'chi':4.13}),
        ('CdSe',100,{'Eg':1.7,'chi':4.35,'eps':8.92,'Nc':2.51e25*.13**1.5,'Nv':2.51e25*.44**1.5,'mu_n':.005,'mu_p':.001,'Nd(y)':1e23}),
        ('SnO2',40,{'mu_n':.001,'mu_p':.0001})]:
        raw,n=re.subn(r'(^name : '+layer+r'\nd : )[^\n]+',lambda m:m[1]+f'{t*1e-9:.8e} [m]',raw,flags=re.M)
        assert n==1
        for k,v in values.items(): raw=spec.change_layer(raw,layer,k,v)
    # Replace inherited D20 absorber trap with provisional neutral SRH level.
    a=raw.index('name : Sb2Se3\n'); b=raw.index('\ninterface properties\n',a)
    block=raw[a:b]
    block=block.replace('3.23000000e+21','1.00000000e+22').replace('Et : 0.183','Et : 0.390').replace('8.75000000e-21','1.00000000e-19')
    raw=raw[:a]+block+raw[b:]
    raw=raw.replace(opt.BASE,TAG+'_Sb2Se3.abs')
    raw=re.sub(r'(^internal Tfront :\s*)[^\n]+',lambda m:m[1]+'1.0000e+00',raw,flags=re.M)
    # Published Salem optical law transferred as an explicit proxy.
    def alpha(E):
        A,Eg,Eu=2.967e5,1.2,.020
        return 100*A*(math.sqrt(E-Eg) if E>=Eg+Eu else math.sqrt(Eu)*math.exp((E-Eg-Eu)/Eu))
    (home/'absorption'/(TAG+'_Sb2Se3.abs')).write_text('/ Salem optical proxy; m^-1\n'+''.join(f'{w} {alpha(1239.976/w):.8e}\n' for w in range(250,1201)))
    with (ROOT/'data/torabi2025_approx_curves.csv').open() as f:
        knots=sorted((float(r['x']),float(r['y'])/100) for r in csv.DictReader(f) if r['series']=='CdSe_T')
    assert len(knots)>40
    # Median smoothing prevents individual raster artefacts; no extrapolated
    # sub-gap absorption beyond the data range.
    knots=[(x,sorted(y for _,y in knots[max(0,i-2):i+3])[len(knots[max(0,i-2):i+3])//2]) for i,(x,_) in enumerate(knots)]
    lines=['/ Effective transmission-derived attenuation; not intrinsic alpha']
    for w in range(250,1201):
        T=spec.interp(w,knots) if w<=knots[-1][0] else .73
        lines.append(f'{w} {-math.log(min(1,max(.001,T/.73)))/1e-7:.8e}')
    (home/'absorption'/(TAG+'_CdSe.abs')).write_text('\n'.join(lines)+'\n')
    # Transparent SnO2 approximation as thickness/optics not independently known.
    raw=raw.replace('SnOx-base.abs',TAG+'_SnO2.abs')
    (home/'absorption'/(TAG+'_SnO2.abs')).write_text('/ transparent approximation\n250 0\n1200 0\n')
    assert raw.count('\nlayer\n')==3 and raw.count('\ninterface properties\n')==2
    (home/'def'/(TAG+'.def')).write_bytes(raw.replace('\n','\r\n').encode('ascii'))
    return TAG

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--prepare-only',type=Path)
    p.add_argument('--stop-voltage',type=float,default=1.5,help='Light J-V upper voltage; must bracket Voc')
    args=p.parse_args()
    if args.prepare_only: print(prepare(args.prepare_only)); return
    if not math.isfinite(args.stop_voltage) or args.stop_voltage <= 0:
        p.error('--stop-voltage must be positive and finite')
    import anyio
    from scaps_mcp.config import load_settings
    from scaps_mcp.runner import Runner
    s=load_settings(); tag=prepare(s.home)
    dest=ROOT/'runs'/('torabi_'+datetime.now().strftime('%Y%m%d_%H%M%S'))
    dest.mkdir(parents=True)
    shutil.copyfile(s.home/'def'/(tag+'.def'),dest/(tag+'.def'))
    for f in (s.home/'absorption').glob(tag+'_*.abs'): shutil.copyfile(f,dest/f.name)
    for mode in ('light','dark','qe'):
        q=tag+'_'+mode; ext='qe' if mode=='qe' else 'iv'
        actions=['action qe.startlambda 300','action qe.stoplambda 1100','action qe.increment 10','action qe.doqe'] if mode=='qe' else ['action iv.startV 0',f'action iv.stopV {args.stop_voltage if mode=="light" else 0.65:g}','action iv.increment 0.005','action iv.doiv']
        script='\n'.join(['set quitscript.quitSCAPS','set errorhandling.overwritefile','clear all',f'load definitionfile {tag}.def','set contactright.opticalfilter.on','set contactright.opticalfilter.transmission','set contactright.opticalfilter.value 0.73','load spectrumfile AM1_5G 1 sun.spe','clear actions','action '+('dark' if mode=='dark' else 'light'),'action workingpoint.temperature 298.15',*actions,'calculate singleshot',f'save results.{ext} {q}.{ext}'])+'\n'
        (dest/(q+'.script')).write_text(script)
        out=anyio.run(Runner(s).run,script,[q+'.'+ext])
        for name,path in out.files.items(): shutil.copyfile(path,dest/name)
        print(mode,'errors:',out.errors,'timeout:',out.timed_out,flush=True)
        if out.errors or out.timed_out:
            print('Invalid run: inspect script errors before interpreting metrics.')
            break
        if mode=='light' and (dest/(q+'.iv')).exists():
            file=dest/(q+'.iv'); rows=[]
            for line in file.read_text(errors='replace').splitlines():
                if len(line.split())!=11: continue
                try: v,j,*_=map(float,line.split())
                except ValueError: continue
                if 0<=v<=args.stop_voltage+1e-6: rows.append(j)
            m=opt.metrics(file)
            if out.errors or out.timed_out or not rows or not min(rows)<=0<=max(rows):
                for k in ('Voc_V','FF_pct','PCE_pct'): m.pop(k,None)
                print('Voc not bracketed; increase --stop-voltage if the sweep completed successfully.',flush=True)
            print('Diagnostic metrics:',m,'Experimental:',TARGET,flush=True)
            with (dest/'comparison.csv').open('w',newline='') as f:
                w=csv.writer(f);w.writerow(['metric','simulation','experimental'])
                for k,t in TARGET.items(): w.writerow([k,m.get(k,''),t])
    print('RESULTS:',dest)
if __name__=='__main__': main()
