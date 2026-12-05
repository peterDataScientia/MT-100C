"""Incremental external Rs/Rsh sensitivity on a converged SCAPS IV curve.
Not a new drift-diffusion simulation; assumes no pre-existing external corrections.
SCAPS consumer convention: negative current delivers power.
"""
import argparse
import csv
import math
from pathlib import Path
from itertools import product
from bisect import bisect_left

ROOT = Path(__file__).resolve().parents[1]

def read_iv(path):
    rows = []
    active = False
    for line in path.read_text(errors="replace").splitlines():
        if "jtot(mA/cm2)" in line and "v(V)" in line:
            active = True
            continue
        if not active:
            continue
        try:
            values = [float(x) for x in line.split()]
        except ValueError:
            if rows:
                break
            continue
        if len(values) == 11 and all(math.isfinite(x) for x in values):
            rows.append(tuple(values[:2]))
        elif rows:
            break
    if len(rows) < 2 or any(b[0] <= a[0] for a,b in zip(rows,rows[1:])):
        raise ValueError("Missing or non-monotonic SCAPS IV data")
    return rows

def interp(x, xs, ys):
    if not xs[0] <= x <= xs[-1]:
        raise ValueError("Interpolation outside converged range")
    k = bisect_left(xs,x)
    if k == 0 or xs[k] == x:
        return ys[k]
    return ys[k-1] + (ys[k]-ys[k-1])*(x-xs[k-1])/(xs[k]-xs[k-1])

def evaluate(rows, rs, rsh, exp):
    j = [j0 + 1000*v/rsh for v,j0 in rows]
    t = [v + rs*i/1000 for (v,_),i in zip(rows,j)]
    if any(b<=a for a,b in zip(t,t[1:])):
        raise ValueError("Non-monotonic terminal voltage")
    crossings = [t[k] if j[k]==0 else t[k]-j[k]*(t[k+1]-t[k])/(j[k+1]-j[k])
                 for k in range(len(j)-1) if j[k]<=0<j[k+1]]
    if len(crossings)!=1:
        raise ValueError("No unique generating-to-consuming crossing")
    voc = crossings[0]
    jsc = -interp(0,t,j)
    if voc<=0 or jsc<=0:
        raise ValueError("Nonpositive Voc or Jsc")
    pce = max(-v*interp(v,t,j) for v in (voc*k/2000 for k in range(2001)))
    rmse = math.sqrt(sum((-interp(v,t,j)-y)**2 for v,y in exp)/len(exp))
    return dict(Rs=rs,Rsh=rsh,Voc=voc,Jsc=jsc,FF=100*pce/(voc*jsc),PCE=pce,JV_RMSE=rmse,status="ok")

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--input",type=Path,default=ROOT/"runs/interface_20261205_112341/D20_if_contact_500.iv")
    args=p.parse_args()
    rows=read_iv(args.input)
    with (ROOT/"data/D20_fig5_approx_digitized.csv").open() as f:
        exp=[(float(r["x"]),float(r["y"])) for r in csv.DictReader(f) if r["curve"]=="JV"]
    results=[]
    for rs,rsh in product([0,1,2,3,5],[15.494478844974848,50,100,500,1000,10000,math.inf]):
        try:
            results.append(evaluate(rows,rs,rsh,exp))
        except ValueError as e:
            results.append(dict(Rs=rs,Rsh=rsh,status=str(e)))
    results.sort(key=lambda r:r.get("JV_RMSE",math.inf))
    fields=["Rs","Rsh","Voc","Jsc","FF","PCE","JV_RMSE","status"]
    out=args.input.parent/"resistance_sweep.csv"
    with out.open("w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=fields)
        w.writeheader()
        w.writerows(results)
    print("Rs/Rsh in ohm cm2; Jsc and JV_RMSE in mA/cm2; FF/PCE in percent")
    print("Diagnostic only: incremental external circuit, 100 mW/cm2 illumination")
    print("Ranked by RMSE against approximately digitized experimental JV")
    print("Rs       Rsh        Voc        Jsc        FF        PCE      JV_RMSE")
    for r in results:
        if r["status"]=="ok":
            print(" ".join(f"{r[k]:9.4f}" for k in fields[:-1]))
        else:
            print(r["Rs"],r["Rsh"],r["status"])
    print("RESULTS:",out)

if __name__=="__main__":
    main()
