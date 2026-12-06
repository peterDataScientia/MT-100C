"""Audit the successful provisional Salem benchmark without rerunning SCAPS."""
import csv, re, hashlib, shutil
from pathlib import Path
from scaps_mcp.config import load_settings
ROOT=Path(__file__).resolve().parents[1]
TAG='Salem2023_published_optics'
def rows(path,n):
    result=[]
    for line in path.read_text(errors='replace').splitlines():
        p=line.split()
        if len(p)!=n: continue
        try: result.append(tuple(map(float,p)))
        except ValueError: continue
    return result
def main():
    dirs=sorted(p.parent for p in (ROOT/'runs').glob('salem_*/'+TAG+'_light.iv'))
    if not dirs: raise SystemExit('No Salem optical run found')
    d=dirs[-1]
    print('RUN:',d)
    for mode,n,ext in [('light',11,'iv'),('dark',11,'iv'),('qe',3,'qe')]:
        p=d/(TAG+'_'+mode+'.'+ext)
        a=rows(p,n)
        if not a: raise ValueError('No data in '+str(p))
        print(mode,'points:',len(a),'first:',a[0][:2],'last:',a[-1][:2])
        if mode=='qe':
            print('EQE min/max (%):',min(x[1] for x in a),max(x[1] for x in a))
            print('EQE outside 0..100%:',sum(not 0<=x[1]<=100 for x in a))
            for wl in [350,400,500,600,700,800,900,1000,1050,1100]:
                x=min(a,key=lambda x:abs(x[0]-wl))
                print('EQE:',x[0],x[1])
        if mode=='light':
            print('Current zero crossing:',any(x[1]<=0 for x in a) and any(x[1]>=0 for x in a))
    home=load_settings().home
    for p in [home/'absorption'/(TAG+'.abs'),home/'spectrum'/'AM1_5G 1 sun.spe']:
        q=d/p.name
        if not q.exists(): shutil.copyfile(p,q)
        print('Archived current input (verify unchanged):',q.name,hashlib.sha256(q.read_bytes()).hexdigest())
    q=d/'AM1_5G 1 sun.spe'
    print('Spectrum header and first lines:')
    print('\n'.join(q.read_text(errors='replace').splitlines()[:18]))
if __name__=='__main__': main()
