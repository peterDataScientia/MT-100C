"""Compare illuminated D20 operating points, without changing definitions."""
import csv
import shutil
from datetime import datetime
from pathlib import Path
from scripts.equilibrium_analysis import read_bulk
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
MODELS=("prior","neff")

def main():
    import anyio
    from scaps_mcp.config import load_settings
    from scaps_mcp.runner import Runner
    s=load_settings()
    dest=ROOT/"runs"/("operating_points_"+datetime.now().strftime("%Y%m%d_%H%M%S"))
    dest.mkdir(parents=True)
    fields=["model","bias_V","status","run_id","errors","J_mA_cm2","J_spread_mA_cm2","QFLS_abs_median_eV","E_abs_min_V_cm","E_abs_max_V_cm","bulk_recomb_abs_mA_cm2"]
    with (dest/"summary.csv").open("w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=fields); w.writeheader()
        for model in MODELS:
            definition=f"D20_if_cv_{model}"
            shutil.copyfile(s.home/"def"/(definition+".def"),dest/(definition+".def"))
            for bias in (0,0.42):
                tag=f"{definition}_light_{int(bias*1000)}mV"
                name=tag+".eb"
                script="\n".join(["set quitscript.quitSCAPS","set errorhandling.overwritefile","clear all",f"load definitionfile {definition}.def","load spectrumfile AM1_5G 1 sun.spe","clear actions","action light","action workingpoint.temperature 298.15",f"action workingpoint.voltage {bias}","calculate singleshot",f"save results.eb {name}"])+"\n"
                (dest/(tag+".script")).write_text(script)
                row=dict(model=model,bias_V=bias,status="failed")
                try:
                    out=anyio.run(Runner(s).run,script,[name])
                    row.update(run_id=out.run_id,errors=str(out.errors))
                    for fn,path in out.files.items():
                        shutil.copyfile(path,dest/fn)
                    if out.errors or out.timed_out or not (dest/name).is_file():
                        raise ValueError("SCAPS run incomplete")
                    a=read_bulk(dest/name)
                    b=a[np.isclose(a[:,3]-a[:,6],1.203,atol=.01)]
                    if len(b)<2: raise ValueError("Absorber nodes not found")
                    x=b[:,1]
                    rate=b[:,19]
                    rec=np.sum((rate[:-1]+rate[1:])*0.5*np.diff(x)*1e-4)*1.602176634e-16
                    row.update(status="ok",J_mA_cm2=float(np.median(a[:,17])),J_spread_mA_cm2=float(np.ptp(a[:,17])),QFLS_abs_median_eV=float(np.median(b[:,4]-b[:,5])),E_abs_min_V_cm=float(b[:,12].min()),E_abs_max_V_cm=float(b[:,12].max()),bulk_recomb_abs_mA_cm2=float(rec))
                except Exception as exc:
                    row["errors"]=str(row.get("errors",""))+"; "+repr(exc)
                w.writerow(row); f.flush()
                print(row,flush=True)
    print("RESULTS:",dest)

if __name__=="__main__":
    main()
