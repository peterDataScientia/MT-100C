"""Compare existing D20 definitions at four dark C-V frequencies.
Diagnostic only; experimental frequency and permittivity remain unconfirmed.
"""
import csv
import shutil
from datetime import datetime
from pathlib import Path
from scripts.cv_analysis import read_cv, fit, EPS0

ROOT = Path(__file__).resolve().parents[1]
MODELS = ("D20_if_cv_prior", "D20_if_cv_neff")
FREQUENCIES = (50000, 100000, 200000, 1000000)

def main():
    import anyio
    from scaps_mcp.config import load_settings
    from scaps_mcp.runner import Runner
    s = load_settings()
    for model in MODELS:
        if not (s.home / "def" / (model + ".def")).is_file():
            raise SystemExit("Missing definition: " + model)
    dest = ROOT / "runs" / ("cv_frequency_" + datetime.now().strftime("%Y%m%d_%H%M%S"))
    dest.mkdir(parents=True)
    fields = ["model","frequency_Hz","status","run_id","errors","C0_nF_cm2","W_equiv_eps18_nm","Vint_reverse","R2_reverse","Vint_near_zero","R2_near_zero"]
    with (dest / "summary.csv").open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fields)
        writer.writeheader()
        for model in MODELS:
            shutil.copyfile(s.home / "def" / (model+".def"), dest / (model+".def"))
            optical = s.home / "absorption" / (model+".abs")
            if optical.is_file():
                shutil.copyfile(optical, dest / optical.name)
            for hz in FREQUENCIES:
                tag = f"{model}_{hz}Hz"
                name = tag + ".cv"
                script = "\n".join(["set quitscript.quitSCAPS","set errorhandling.overwritefile","clear all",f"load definitionfile {model}.def","clear actions","action dark","action workingpoint.temperature 298.15",f"action workingpoint.frequency {hz}","action cv.startV -0.5","action cv.stopV 0.25","action cv.increment 0.025","action cv.docv","calculate singleshot",f"save results.cv {name}"]) + "\n"
                (dest / (tag+".script")).write_text(script)
                row = dict(model=model,frequency_Hz=hz,status="failed")
                print("Running",tag,flush=True)
                try:
                    out = anyio.run(Runner(s).run, script, [name])
                    row.update(run_id=out.run_id,errors=str(out.errors))
                    for fn,path in out.files.items():
                        shutil.copyfile(path,dest/fn)
                    if out.errors or out.timed_out or not (dest/name).is_file():
                        raise ValueError("SCAPS run incomplete")
                    rows=read_cv(dest/name)
                    zero=next(r for r in rows if abs(r[0])<1e-8)
                    c=zero[1]
                    row.update(C0_nF_cm2=c*1e9,W_equiv_eps18_nm=18*EPS0/c*1e7)
                    row["status"]="ok"
                    for lo,hi,key in [(-0.5,-0.1,"reverse"),(-0.3,0,"near_zero")]:
                        try:
                            v,r2,_=fit(rows,lo,hi)
                            row["Vint_"+key]=v
                            row["R2_"+key]=r2
                        except ValueError as exc:
                            row["errors"] += "; "+str(exc)
                            row["status"]="partial"
                except Exception as exc:
                    row["errors"]=str(row.get("errors",""))+"; "+repr(exc)
                writer.writerow(row)
                f.flush()
                print(row,flush=True)
    print("RESULTS:",dest)

if __name__ == "__main__":
    main()
