"""D20 electrostatics diagnostic: measured trap inputs, provisional doping.
C-V at 1 MHz in dark is a provisional protocol: match experimental frequency
and bias conditions before treating extracted values as calibration constraints.
"""
import csv
import math
import re
import shutil
from datetime import datetime
from pathlib import Path
from scripts import interface_sensitivity as interface
from scripts import contact_sensitivity as contact

ROOT=Path(__file__).resolve().parents[1]
Q=1.602176634e-19
EPS0=8.8541878128e-12
# One-sided abrupt junction estimate, NOT measured shallow doping.
NEFF=2*18*EPS0*0.656/(Q*(225e-9)**2)/1e6
CASES={"cv_prior":1e13,"cv_1e15":1e15,"cv_1e16":1e16,"cv_neff":NEFF}

def prepare(home,label):
    tag=contact.prepare(home,label)
    path=home/"def"/(tag+".def")
    raw=path.read_bytes()
    start=raw.index(b"name : Sb2Se3")
    end=raw.index(b"interface properties",start)
    block=raw[start:end]
    n=f"{CASES[label]*1e6:.8e}"
    block,count=re.subn(rb"(?m)^Na\(y\) :[^\r\n]+",f"Na(y) : {n} {n} {n} 1.000000e+00 1.000000e+00 {n} {n} 00 [/m^3]".encode(),block)
    assert count==1
    # No midgap substitution: preserve Cao D20 trap inputs from pilot.
    path.write_bytes(raw[:start]+block+raw[end:])
    return tag

def main():
    import anyio
    from scaps_mcp.config import load_settings
    from scaps_mcp.runner import Runner
    s=load_settings()
    contact.CASES={label:5.0 for label in CASES}
    interface.PROFILES={label:[(1,1e13,0.6),(2,1e13,0.6)] for label in CASES}
    dest=ROOT/"runs"/("electrostatic_"+datetime.now().strftime("%Y%m%d_%H%M%S"))
    dest.mkdir(parents=True)
    print(f"One-sided depletion estimate: {NEFF:.4e} cm^-3 (diagnostic only)")
    with (dest/"summary.csv").open("w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=["case","Na_cm-3","status","run_id","errors"])
        w.writeheader()
        for label,na in CASES.items():
            tag=prepare(s.home,label)
            for sub,ext in [("def",".def"),("absorption",".abs")]:
                shutil.copyfile(s.home/sub/(tag+ext),dest/(tag+ext))
            script="\n".join(["set quitscript.quitSCAPS","set errorhandling.overwritefile","clear all",f"load definitionfile {tag}.def","clear actions","action dark","action workingpoint.temperature 298.15","action workingpoint.frequency 1000000","action cv.startV -0.5","action cv.stopV 0.25","action cv.increment 0.025","action cv.docv","calculate singleshot",f"save results.cv {tag}.cv"])+"\n"
            (dest/(tag+".script")).write_text(script)
            row=dict(case=label,**{"Na_cm-3":na},status="failed")
            print("Running",tag,flush=True)
            try:
                out=anyio.run(Runner(s).run,script,[tag+".cv"])
                for name,path in out.files.items():
                    shutil.copyfile(path,dest/name)
                row.update(run_id=out.run_id,errors=str(out.errors))
                if not out.errors and not out.timed_out and (dest/(tag+".cv")).exists():
                    row["status"]="ok"
                    print("\n".join((dest/(tag+".cv")).read_text(errors="replace").splitlines()[:45]))
            except Exception as e:
                row["errors"]=repr(e)
            w.writerow(row)
            f.flush()
            print(row,flush=True)
    print("RESULTS:",dest)

if __name__=="__main__":
    main()
