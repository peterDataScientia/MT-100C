"""Compare two published/derived alignment conventions for D20.
Keep all other baseline inputs fixed. No parameter fitting.
"""
import csv
import shutil
from pathlib import Path
from datetime import datetime
import numpy as np
from scripts.spectral_calibration import change_layer
from scripts.interface_voltage import read_interfaces
from scripts.equilibrium_analysis import read_bulk
ROOT=Path(__file__).resolve().parents[1]
BASE="D20_if_cv_prior"
# Figure 5 versus UPS arithmetic (including CdS with Eg=2.4 eV).
CASES={"figure5":(4.26,3.92),"ups":(4.157,3.85)}

def main():
    import anyio
    from scaps_mcp.config import load_settings
    from scaps_mcp.runner import Runner
    s=load_settings()
    dest=ROOT/"runs"/("alignment_audit_"+datetime.now().strftime("%Y%m%d_%H%M%S"))
    dest.mkdir(parents=True)
    raw=(s.home/"def"/(BASE+".def")).read_bytes().decode("ascii")
    fields=["case","chi_abs_eV","chi_CdS_eV","bias_V","status","run_id","errors","J_mA_cm2","rear_js_mA_cm2","front_js_mA_cm2"]
    with (dest/"summary.csv").open("w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=fields); w.writeheader()
        for case,(chi,cds) in CASES.items():
            tag="D20_alignment_"+case
            # Native layer fields use tab-delimited grading records.
            model=change_layer(raw,"Sb2Se3","chi",chi)
            model=change_layer(model,"CdS","chi",cds)
            path=s.home/"def"/(tag+".def")
            path.write_bytes(model.encode("ascii"))
            shutil.copyfile(path,dest/path.name)
            for mv in (0,420,500):
                name=f"{tag}_{mv}mV.eb"
                script="\n".join(["set quitscript.quitSCAPS","set errorhandling.overwritefile","clear all",f"load definitionfile {tag}.def","load spectrumfile AM1_5G 1 sun.spe","clear actions","action light","action workingpoint.temperature 298.15",f"action workingpoint.voltage {mv/1000}","calculate singleshot",f"save results.eb {name}"])+"\n"
                (dest/(name+".script")).write_text(script)
                row=dict(case=case,chi_abs_eV=chi,chi_CdS_eV=cds,bias_V=mv/1000,status="failed")
                try:
                    out=anyio.run(Runner(s).run,script,[name])
                    row.update(run_id=out.run_id,errors=str(out.errors))
                    for fn,p in out.files.items(): shutil.copyfile(p,dest/fn)
                    if out.errors or out.timed_out or not (dest/name).is_file(): raise ValueError("Run incomplete")
                    a=read_bulk(dest/name); js=read_interfaces(dest/name)
                    row.update(status="ok",J_mA_cm2=float(np.median(a[:,17])),rear_js_mA_cm2=js[0][10],front_js_mA_cm2=js[1][10])
                except Exception as e: row["errors"]=str(row.get("errors",""))+"; "+repr(e)
                w.writerow(row); f.flush(); print(row,flush=True)
    print("RESULTS:",dest)
if __name__=="__main__": main()
