"""Contact boundary sensitivity: suppress minority carrier exchange only; diagnostic assumptions."""
import csv
import re
import shutil
from pathlib import Path
from datetime import datetime
import numpy as np
from scripts.interface_voltage import read_interfaces
from scripts.equilibrium_analysis import read_bulk
ROOT=Path(__file__).resolve().parents[1]
BASE="D20_if_cv_prior"
# Minority carrier surface velocities in m/s, not experimental measurements.
CASES={"reference":(1e5,1e5),"rear_selective":(10,1e5),"front_selective":(1e5,10),"both_selective":(10,10)}

def set_contact(raw,side,field,value):
    start=raw.index(side+" contact")
    end=raw.index("layer",start) if side=="back" else raw.index("illuminated from",start)
    block,n=re.subn(r"(?m)^"+field+r"\s*:[^\r\n]+",f"{field} : {value:.8e} [m/s]",raw[start:end])
    if n!=1: raise ValueError(f"Unexpected contact field {side} {field}: {n}")
    return raw[:start]+block+raw[end:]

def main():
    import anyio
    from scaps_mcp.config import load_settings
    from scaps_mcp.runner import Runner
    s=load_settings()
    dest=ROOT/"runs"/("contact_selectivity_"+datetime.now().strftime("%Y%m%d_%H%M%S"))
    dest.mkdir(parents=True)
    raw=(s.home/"def"/(BASE+".def")).read_bytes().decode("ascii")
    fields=["case","rear_Sn_m_s","front_Sp_m_s","bias_V","status","run_id","errors","J_mA_cm2","rear_js_mA_cm2","front_js_mA_cm2"]
    with (dest/"summary.csv").open("w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=fields); w.writeheader()
        for case,(sn,sp) in CASES.items():
            tag="D20_selectivity_"+case
            model=set_contact(raw,"back","Sn",sn)
            model=set_contact(model,"front","Sp",sp)
            path=s.home/"def"/(tag+".def")
            path.write_bytes(model.encode("ascii"))
            shutil.copyfile(path,dest/path.name)
            for mv in (0,420):
                name=f"{tag}_{mv}mV.eb"
                script="\n".join(["set quitscript.quitSCAPS","set errorhandling.overwritefile","clear all",f"load definitionfile {tag}.def","load spectrumfile AM1_5G 1 sun.spe","clear actions","action light","action workingpoint.temperature 298.15",f"action workingpoint.voltage {mv/1000}","calculate singleshot",f"save results.eb {name}"])+"\n"
                (dest/(name+".script")).write_text(script)
                row=dict(case=case,rear_Sn_m_s=sn,front_Sp_m_s=sp,bias_V=mv/1000,status="failed")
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
