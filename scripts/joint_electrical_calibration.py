"""Rank existing converged SCAPS curves with incremental external resistance.
Calibration against approximate digitization, not independent validation.
"""
import csv
import math
from itertools import product
from scripts.resistance_sensitivity import ROOT, read_iv, evaluate

def main():
    with (ROOT/"data/D20_fig5_approx_digitized.csv").open() as f:
        exp=[(float(r["x"]),float(r["y"])) for r in csv.DictReader(f) if r["curve"]=="JV"]
    results=[]
    for summary in sorted((ROOT/"runs").glob("interface_*/summary.csv")):
        with summary.open() as f:
            cases=list(csv.DictReader(f))
        for case in cases:
            if case["status"]!="ok":
                continue
            path=summary.parent/("D20_if_"+case["case"]+".iv")
            if not path.is_file():
                continue
            try:
                rows=read_iv(path)
            except ValueError as e:
                print("Skipped",path,e)
                continue
            best=None
            for rs,rsh in product([x/4 for x in range(33)], [15.5,20,30,40,50,75,100,150,200,300,500,1000,10000,math.inf]):
                try:
                    r=evaluate(rows,rs,rsh,exp)
                except ValueError:
                    continue
                if best is None or r["JV_RMSE"]<best["JV_RMSE"]:
                    best=r
            if best:
                best.update(case=case["case"],source=str(path.relative_to(ROOT)))
                results.append(best)
    if not results:
        raise SystemExit("No eligible curves found")
    results.sort(key=lambda r:r["JV_RMSE"])
    out=ROOT/"runs"/"joint_electrical_calibration.csv"
    fields=["case","source","Rs","Rsh","Voc","Jsc","FF","PCE","JV_RMSE","status"]
    with out.open("w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=fields)
        w.writeheader()
        w.writerows(results)
    print("Ranked best external-circuit case per converged SCAPS curve")
    print(f"{'Case':30} {'Rs':>6} {'Rsh':>8} {'Voc':>8} {'Jsc':>8} {'FF':>8} {'PCE':>8} {'RMSE':>8}")
    for r in results[:15]:
        print(f"{r['case']:30} "+ " ".join(f"{r[k]:8.3f}" for k in fields[2:-1]))
    print("RESULTS:",out)

if __name__=="__main__":
    main()
