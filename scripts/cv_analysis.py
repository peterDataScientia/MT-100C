"""Analyze dark C-V diagnostics using fixed reverse-bias fit windows.
Apparent Mott-Schottky intercept and equivalent capacitance width are not
direct measurements of absorber electrostatic potential or depletion width.
"""
import csv
import math
import argparse
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
EPS0=8.8541878128e-14 # F/cm
Q=1.602176634e-19

def read_cv(path):
    rows=[]
    active=False
    for line in path.read_text(errors="replace").splitlines():
        if "C(nF/cm2)" in line and "v(V)" in line:
            active=True
            continue
        if not active: continue
        try: a=list(map(float,line.split()))
        except ValueError:
            if rows: break
            continue
        if len(a)==12 and math.isfinite(a[1]) and a[1]>0:
            rows.append((a[0],a[1]*1e-9,a[3],a[10]))
    return rows

def fit(rows,lo,hi):
    p=[(v,1/c**2) for v,c,*_ in rows if lo-1e-8<=v<=hi+1e-8]
    if len(p)<5: raise ValueError("Insufficient reverse-bias samples")
    x=sum(a for a,b in p)/len(p); y=sum(b for a,b in p)/len(p)
    m=sum((a-x)*(b-y) for a,b in p)/sum((a-x)**2 for a,b in p)
    b=y-m*x
    ss=sum((z-y)**2 for _,z in p)
    r2=1-sum((z-m*a-b)**2 for a,z in p)/ss if ss else float("nan")
    if m>=0: raise ValueError("Nonnegative Mott-Schottky slope")
    return -b/m, r2, -2/(Q*18*EPS0*m)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--directory",type=Path,default=ROOT/"runs/electrostatic_20261205_182907")
    args=p.parse_args()
    output=[]
    for path in sorted(args.directory.glob("*.cv")):
        rows=read_cv(path)
        zero=next((r for r in rows if abs(r[0])<1e-8),None)
        if zero is None:
            print("Missing zero-bias capacitance:",path.name)
            continue
        _,c,w,eps=zero
        for lo,hi in [(-0.5,-0.1),(-0.3,0)]:
            try: vbi,r2,napp=fit(rows,lo,hi)
            except ValueError as e:
                print(path.name,e); continue
            output.append(dict(case=path.stem,fit_lo=lo,fit_hi=hi,C0_nF_cm2=c*1e9,W_SCAPS_nm=w*1000,eps_SCAPS=eps,W_equiv_eps18_nm=18*EPS0/c*1e7,V_intercept=vbi,R2=r2,Napp_eps18_cm3=napp))
    if not output: raise SystemExit("No analyzable C-V curves")
    out=args.directory/"cv_analysis.csv"
    with out.open("w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(output[0]))
        w.writeheader(); w.writerows(output)
    print("Target reported: Vbi=0.656 V; W=225 nm (check experimental permittivity and frequency)")
    for r in output:
        print(f"{r['case']:24} {r['fit_lo']:5.2f}..{r['fit_hi']:5.2f} V | Vint={r['V_intercept']:.4f} | R2={r['R2']:.5f} | W18={r['W_equiv_eps18_nm']:.1f} nm | C0={r['C0_nF_cm2']:.2f} nF/cm2 | Napp={r['Napp_eps18_cm3']:.3e}")
    print("RESULTS:",out)
if __name__=="__main__":
    main()
