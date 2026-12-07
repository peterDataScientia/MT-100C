"""Torabi T400 reconstruction: bounded mechanism diagnostics, NOT a calibrated device.
Thesis sections 5.2, 7.2, 7.3.2; Table 7.1 and Fig 7.3.
Glass/FTO/TO/CdSe(100 nm)/Sb2Se3(400 nm)/Au(30 nm).
TO thickness and device area unverified. Compare explicit TO proxy against
a reduced model with FTO/TO lumped into the front boundary.
All trap densities, cross sections and work functions are hypotheses.
No T1200 performance data used; no JV-derived resistance applied.
"""
import argparse,csv,math,re,shutil
from datetime import datetime
from pathlib import Path
from scripts import torabi_filterfix as prior
ROOT=Path(__file__).resolve().parents[1]
# (collapse TO, interface density cm^-2, absorber trap energy above EV)
CASES={'reference':(False,0,.39),'lumped_TO':(True,0,.39),
       'junction_1e12':(True,1e12,.39),'junction_1e13':(True,1e13,.39),
       'bulk_midgap':(True,0,.60)}
TARGET={'Voc_V':.279,'Jsc_mA_cm2':24.3,'FF_pct':41.2,'PCE_pct':2.8}

def prepare(home,case):
    lumped,nt,et=CASES[case]
    base=prior.prepare(home)
    tag='Torabi_recon_'+case
    raw=(home/'def'/(base+'.def')).read_text()
    if lumped:
        pos=list(re.finditer(r'(?m)^interface properties\n',raw))
        assert len(pos)==2
        end=raw.index('\nfront contact\n',pos[1].start())
        raw=raw[:pos[1].start()]+raw[end:]
    a=raw.index('name : Sb2Se3\n')
    b=raw.index('\ninterface properties\n',a)
    block,n=re.subn(r'(?m)^Et : [^\n]+',f'Et : {et:.3f} [eV]',raw[a:b])
    assert n==1
    raw=raw[:a]+block+raw[b:]
    if nt:
        pos=raw.index('\ninterface properties\n')
        end=raw.index('\nlayer\n',pos)
        trap=(
            'interface recombination\n\n'
            'type : neutral\n'
            'sigma_nleft : 1.000e-19 [m^2]\n'
            'sigma_nright : 1.000e-19 [m^2]\n'
            'sigma_pleft : 1.000e-19 [m^2]\n'
            'sigma_pright : 1.000e-19 [m^2]\n'
            'Tunneling to trap: 0 (0: no tunneling, 1: with tunneling)\n'
            'Relative electron mass :  1.00e+00\n'
            'Relative hole mass :  1.00e+00\n'
            'energy distribution : single\n'
            'Reference for defect energy :  3 ; 3 = above highest EV\n'
            'Et :  0.600 [eV]\n'
            'Ekar :  0.10 [eV]\n'
            f'N : {nt*1e4:.8e} [/m^2]\n\n')
        raw=raw[:end].rstrip()+'\n\n'+trap+raw[end:]
    assert raw.count('\nlayer\n')==(2 if lumped else 3)
    assert raw.count('\ninterface properties\n')==(1 if lumped else 2)
    assert raw.count('interface recombination')==bool(nt)
    (home/'def'/(tag+'.def')).write_bytes(raw.replace('\n','\r\n').encode('ascii'))
    return tag,base

def numeric(path,n):
    rows=[]
    for line in path.read_text(errors='replace').splitlines():
        if len(line.split())!=n: continue
        try: row=tuple(map(float,line.split()))
        except ValueError: continue
        if all(map(math.isfinite,row)): rows.append(row)
    return rows

def interp(x,points):
    for (a,y),(b,z) in zip(points,points[1:]):
        if a<=x<=b and b>a: return y+(z-y)*(x-a)/(b-a)
    return None

def targets():
    with (ROOT/'data'/'torabi2025_approx_curves.csv').open() as f:
        rows=[r for r in csv.DictReader(f) if r['figure']=='Fig 7.3']
    jv=sorted((float(r['x'])/1000,float(r['y'])) for r in rows if r['series']=='T400_JV')
    eqe=sorted((float(r['x']),float(r['y'])) for r in rows if r['series']=='T400_EQE')
    return jv,eqe

def assess(path,exp):
    rows=sorted(r for r in numeric(path,11) if 0<=r[0]<=.650001)
    if not rows or abs(rows[0][0])>1e-8: raise ValueError('Missing zero-bias row')
    jsc=-rows[0][1]
    out=dict(Jsc_mA_cm2=jsc,Jrec_mA_cm2=rows[0][2],Jgen_mA_cm2=rows[0][3],
             Jbulk_mA_cm2=rows[0][4],Jinterface_mA_cm2=rows[0][5],
             Jminor_left_mA_cm2=rows[0][6],Jminor_right_mA_cm2=rows[0][7])
    points=[(r[0],r[1]) for r in rows]
    out['J_at_exp_Voc']=interp(.279,points)
    diffs=[(interp(v,points)-j)**2 for v,j in exp if 0<=v<=.279 and interp(v,points) is not None]
    if diffs: out['JV_RMSE_mA_cm2']=math.sqrt(sum(diffs)/len(diffs))
    for (a,y),(b,z) in zip(points,points[1:]):
        if y<0<=z and jsc>0:
            voc=a-y*(b-a)/(z-y)
            pmax=max(-v*j for v,j in points if 0<=v<=voc)
            out.update(Voc_V=voc,FF_pct=100*pmax/(voc*jsc),PCE_pct=pmax)
            break
    return out

def eqe_shape(path,exp):
    sim=sorted((r[0],r[1]) for r in numeric(path,3) if 300<=r[0]<=1100 and 0<=r[1]<=100)
    pairs=[(interp(w,sim),y) for w,y in exp if interp(w,sim) is not None and y>=0]
    if len(pairs)<10: raise ValueError('Insufficient EQE overlap')
    a=max(x for x,y in pairs); b=max(y for x,y in pairs)
    if min(a,b)<=0: raise ValueError('Invalid EQE normalization')
    return math.sqrt(sum((x/a-y/b)**2 for x,y in pairs)/len(pairs))

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--prepare-only',type=Path)
    p.add_argument('--case',choices=CASES,action='append')
    args=p.parse_args(); cases=args.case or list(CASES)
    if args.prepare_only:
        for case in cases: print(prepare(args.prepare_only,case)[0])
        return
    import anyio
    from scaps_mcp.config import load_settings
    from scaps_mcp.runner import Runner
    s=load_settings(); exp,eqexp=targets()
    dest=ROOT/'runs'/('torabi_recon_'+datetime.now().strftime('%Y%m%d_%H%M%S'))
    dest.mkdir(parents=True)
    fields=['case','mode','status','Voc_V','Jsc_mA_cm2','FF_pct','PCE_pct','J_at_exp_Voc','JV_RMSE_mA_cm2','EQE_shape_RMSE','Jgen_mA_cm2','Jrec_mA_cm2','Jbulk_mA_cm2','Jinterface_mA_cm2','Jminor_left_mA_cm2','Jminor_right_mA_cm2','errors']
    with (dest/'summary.csv').open('w',newline='') as f:
        writer=csv.DictWriter(f,fields);writer.writeheader()
        for case in cases:
            tag,base=prepare(s.home,case)
            shutil.copyfile(s.home/'def'/(tag+'.def'),dest/(tag+'.def'))
            for path in (s.home/'absorption').glob(base+'_*.abs'): shutil.copyfile(path,dest/path.name)
            for mode in ('light','dark','qe'):
                q=tag+'_'+mode; ext='qe' if mode=='qe' else 'iv'
                actions=['action qe.startlambda 300','action qe.stoplambda 1100','action qe.increment 10','action qe.doqe'] if mode=='qe' else ['action iv.startV 0','action iv.stopV 0.65','action iv.increment 0.005','action iv.doiv']
                script='\n'.join(['set quitscript.quitSCAPS','set errorhandling.overwritefile','clear all',f'load definitionfile {tag}.def','set contactright.opticalfilter.on','set contactright.opticalfilter.transmission','set contactright.opticalfilter.value 0.73',f'save settings.definitionfile {q}_applied.def','load spectrumfile AM1_5G 1 sun.spe','clear actions','action '+('dark' if mode=='dark' else 'light'),'action workingpoint.temperature 298.15',*actions,'calculate singleshot',f'save results.{ext} {q}.{ext}'])+'\n'
                (dest/(q+'.script')).write_text(script)
                row=dict(case=case,mode=mode,status='failed')
                try:
                    out=anyio.run(Runner(s).run,script,[q+'.'+ext])
                    for name,path in out.files.items(): shutil.copyfile(path,dest/name)
                    applied=s.home/'def'/(q+'_applied.def')
                    if applied.exists(): shutil.copyfile(applied,dest/applied.name)
                    if out.errors or out.timed_out: row['errors']=str(out.errors)+f' timeout={out.timed_out}'
                    else:
                        path=dest/(q+'.'+ext)
                        if not path.exists(): raise ValueError('Missing output')
                        if mode=='light':
                            row.update(assess(path,exp))
                            row['status']='bracketed' if 'Voc_V' in row else 'no_crossing'
                        elif mode=='qe':
                            row.update(EQE_shape_RMSE=eqe_shape(path,eqexp),status='ok')
                        else:
                            if not numeric(path,11): raise ValueError('No dark JV rows')
                            row['status']='ok'
                except Exception as exc: row['errors']=repr(exc)
                writer.writerow(row);f.flush();print(row,flush=True)
    print('RESULTS:',dest)
    print('EXPERIMENTAL:',TARGET)

if __name__=='__main__': main()
