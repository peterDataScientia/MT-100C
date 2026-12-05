"""Rear-interface capture sensitivity at short circuit and experimental Voc.
Diagnostic, not measured capture cross sections. Keep front interface fixed.
"""
import csv,re,shutil
from pathlib import Path
from datetime import datetime
import numpy as np
from scripts.interface_voltage import read_interfaces
from scripts.equilibrium_analysis import read_bulk
ROOT=Path(__file__).resolve().parents[1]
BASE="D20_if_cv_prior"
# Cross sections in cm^2; native definition stores m^2.
CASES={"reference":(1e-15,1e-15),"electron10":(1e-14,1e-15),
       "electron100":(1e-13,1e-15),"hole10":(1e-15,1e-14),
       "hole100":(1e-15,1e-13),"both10":(1e-14,1e-14)}

def prepare(home,case):
    raw=(home/"def"/(BASE+".def")).read_bytes()
    if case=="reference": return BASE
    start=raw.index(b"interface properties")
    end=raw.index(b"layer",start)
    block=raw[start:end]
    for carrier,sigma in zip(("n","p"),CASES[case]):
        for side in ("left","right"):
            pat=rb"(?m)^sigma_"+carrier.encode()+side.encode()+rb"\s*:[^\r\n]+"
            replacement=f"sigma_{carrier}{side} : {sigma*1e-4:.8e} [m^2]".encode()
            block,n=re.subn(pat,replacement,block)
            if n!=1: raise ValueError(f"Unexpected rear interface field {carrier}{side}: {n}")
    tag="D20_rear_capture_"+case
    (home/"def"/(tag+".def")).write_bytes(raw[:start]+block+raw[end:])
    return tag

def main():
    import anyio
    from scaps_mcp.config import load_settings
    from scaps_mcp.runner import Runner
    s=load_settings()
    dest=ROOT/"runs"/("rear_capture_"+datetime.now().strftime("%Y%m%d_%H%M%S"))
    dest.mkdir(parents=True)
    fields=["case","sigma_n_cm2","sigma_p_cm2","bias_V","status","run_id","errors","J_mA_cm2","rear_js_mA_cm2","front_js_mA_cm2"]
    with (dest/"summary.csv").open("w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=fields); w.writeheader()
        for case,(sn,sp) in CASES.items():
            model=prepare(s.home,case)
            shutil.copyfile(s.home/"def"/(model+".def"),dest/(model+".def"))
            for mv in (0,420):
                name=f"{model}_{mv}mV.eb"
                script="\n".join(["set quitscript.quitSCAPS","set errorhandling.overwritefile","clear all",f"load definitionfile {model}.def","load spectrumfile AM1_5G 1 sun.spe","clear actions","action light","action workingpoint.temperature 298.15",f"action workingpoint.voltage {mv/1000}","calculate singleshot",f"save results.eb {name}"])+"\n"
                (dest/(name+".script")).write_text(script)
                row=dict(case=case,sigma_n_cm2=sn,sigma_p_cm2=sp,bias_V=mv/1000,status="failed")
                try:
                    out=anyio.run(Runner(s).run,script,[name])
                    row.update(run_id=out.run_id,errors=str(out.errors))
                    for fn,path in out.files.items(): shutil.copyfile(path,dest/fn)
                    if out.errors or out.timed_out or not (dest/name).is_file(): raise ValueError("Run incomplete")
                    a=read_bulk(dest/name); js=read_interfaces(dest/name)
                    row.update(status="ok",J_mA_cm2=float(np.median(a[:,17])),rear_js_mA_cm2=js[0][10],front_js_mA_cm2=js[1][10])
                except Exception as e: row["errors"]=str(row.get("errors",""))+"; "+repr(e)
                w.writerow(row); f.flush(); print(row,flush=True)
    print("RESULTS:",dest)
if __name__=="__main__": main()
