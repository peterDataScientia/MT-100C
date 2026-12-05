"""Audit existing native D20 simulations against explicit provisional acceptance criteria.
No fitting. Missing EQE or current crossing cannot pass. Thresholds are study
design choices, not experimental uncertainty or universal standards.
"""
import csv,math
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
TARGET={"Voc_V":.420,"Jsc_mA_cm2":30.71,"FF_pct":59.10,"PCE_pct":7.62}
TOL={"Voc_V":.025,"Jsc_mA_cm2":1.5,"FF_pct":5.0,"PCE_pct":1.0}
EQE_LIMIT=10.0

def main():
    rows=[]
    for path in sorted((ROOT/"runs").glob("*/summary.csv")):
        with path.open(newline="",encoding="utf-8-sig") as f:
            for r in csv.DictReader(f):
                if r.get("status")!="ok": continue
                try: vals={k:float(r[k]) for k in TARGET}
                except (KeyError,ValueError,TypeError): continue
                if not all(math.isfinite(v) for v in vals.values()): continue
                errors={k:abs(vals[k]-TARGET[k]) for k in TARGET}
                try: qe=float(r.get("EQE_RMSE_pp",""))
                except (ValueError,TypeError): qe=float("nan")
                electrical=all(errors[k]<=TOL[k] for k in TARGET)
                eqe_ok=math.isfinite(qe) and qe<=EQE_LIMIT
                rows.append(dict(source=str(path.relative_to(ROOT)),case=r.get("case",r.get("factor","")),**vals,EQE_RMSE_pp=qe,
                    electrical_score=math.sqrt(sum((errors[k]/TOL[k])**2 for k in TARGET)/len(TARGET)),
                    electrical_pass=electrical,EQE_pass=eqe_ok,joint_pass=electrical and eqe_ok))
    if not rows: raise SystemExit("No eligible native summary rows found")
    rows.sort(key=lambda r:(not r["joint_pass"],r["electrical_score"]))
    out=ROOT/"runs"/"calibration_gate.csv"
    with out.open("w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    print("Provisional tolerances:",TOL,"EQE RMSE limit (percentage points):",EQE_LIMIT)
    print("Eligible:",len(rows),"Electrical pass:",sum(r["electrical_pass"] for r in rows),"Joint pass:",sum(r["joint_pass"] for r in rows))
    for r in rows[:12]: print(r)
    print("RESULTS:",out)
if __name__=="__main__": main()
