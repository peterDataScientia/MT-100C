"""Export dark equilibrium profiles without changing existing D20 definitions."""
import csv
import shutil
from datetime import datetime
from pathlib import Path

ROOT=Path(__file__).resolve().parents[1]
MODELS=("D20_if_cv_prior","D20_if_cv_neff")

def main():
    import anyio
    from scaps_mcp.config import load_settings
    from scaps_mcp.runner import Runner
    s=load_settings()
    for model in MODELS:
        if not (s.home/"def"/(model+".def")).is_file():
            raise SystemExit("Missing definition: "+model)
    dest=ROOT/"runs"/("equilibrium_"+datetime.now().strftime("%Y%m%d_%H%M%S"))
    dest.mkdir(parents=True)
    with (dest/"summary.csv").open("w",newline="") as f:
        writer=csv.DictWriter(f,fieldnames=["model","status","run_id","errors"])
        writer.writeheader()
        for model in MODELS:
            shutil.copyfile(s.home/"def"/(model+".def"),dest/(model+".def"))
            tag=model+"_dark0"
            name=tag+".eb"
            script="\n".join(["set quitscript.quitSCAPS","set errorhandling.overwritefile","clear all",f"load definitionfile {model}.def","clear actions","action dark","action workingpoint.temperature 298.15","action workingpoint.voltage 0","calculate singleshot",f"save results.eb {name}"])+"\n"
            (dest/(tag+".script")).write_text(script)
            row=dict(model=model,status="failed")
            try:
                out=anyio.run(Runner(s).run,script,[name])
                row.update(run_id=out.run_id,errors=str(out.errors))
                for fn,path in out.files.items():
                    shutil.copyfile(path,dest/fn)
                if not out.errors and not out.timed_out and (dest/name).is_file():
                    row["status"]="ok"
                    print("\n".join((dest/name).read_text(errors="replace").splitlines()[:38]))
            except Exception as exc:
                row["errors"]=repr(exc)
            writer.writerow(row)
            f.flush()
            print(row,flush=True)
    print("RESULTS:",dest)

if __name__=="__main__":
    main()
