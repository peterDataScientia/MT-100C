"""Voltage-resolved interface recombination for the unchanged D20 prior model."""
import csv
import shutil
from datetime import datetime
from pathlib import Path
import numpy as np
from scripts.equilibrium_analysis import read_bulk
ROOT=Path(__file__).resolve().parents[1]
MODEL="D20_if_cv_prior"
BIAS_MV=(0,100,200,300,350,400,420,450,480,500)

def read_interfaces(path):
    active=False
    rows=[]
    for line in path.read_text(errors="replace").splitlines():
        if line.strip().lower()=="interface":
            active=True
            continue
        if not active: continue
        try: a=list(map(float,line.split()))
        except ValueError:
            if rows: break
            continue
        if len(a)==13:
            rows.append(a)
        elif rows: break
    if len(rows)!=3 or [int(a[0]) for a in rows]!=[0,1,2]:
        raise ValueError("Expected three interface rows")
    return rows

def main():
    import anyio
    from scaps_mcp.config import load_settings
    from scaps_mcp.runner import Runner
    s=load_settings()
    dest=ROOT/"runs"/("interface_voltage_"+datetime.now().strftime("%Y%m%d_%H%M%S"))
    dest.mkdir(parents=True)
    shutil.copyfile(s.home/"def"/(MODEL+".def"),dest/(MODEL+".def"))
    fields=["bias_V","status","run_id","errors","J_mA_cm2","G_mA_cm2","Rbulk_mA_cm2","rear_js_mA_cm2","front_js_mA_cm2","window_js_mA_cm2","balance_residual_mA_cm2"]
    with (dest/"summary.csv").open("w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=fields); w.writeheader()
        for mv in BIAS_MV:
            bias=mv/1000
            tag=f"{MODEL}_light_{mv}mV"
            name=tag+".eb"
            script="\n".join(["set quitscript.quitSCAPS","set errorhandling.overwritefile","clear all",f"load definitionfile {MODEL}.def","load spectrumfile AM1_5G 1 sun.spe","clear actions","action light","action workingpoint.temperature 298.15",f"action workingpoint.voltage {bias}","calculate singleshot",f"save results.eb {name}"])+"\n"
            (dest/(tag+".script")).write_text(script)
            row=dict(bias_V=bias,status="failed")
            try:
                out=anyio.run(Runner(s).run,script,[name])
                row.update(run_id=out.run_id,errors=str(out.errors))
                for fn,path in out.files.items(): shutil.copyfile(path,dest/fn)
                if out.errors or out.timed_out or not (dest/name).is_file():
                    raise ValueError("Incomplete SCAPS run")
                a=read_bulk(dest/name)
                interfaces=read_interfaces(dest/name)
                js=[r[10] for r in interfaces]
                dx=np.diff(a[:,1])*1e-4
                integ=lambda col: float(np.sum((a[:-1,col]+a[1:,col])*0.5*dx)*1.602176634e-16)
                g,r=integ(18),integ(19)
                j=float(np.median(a[:,17]))
                row.update(status="ok",J_mA_cm2=j,G_mA_cm2=g,Rbulk_mA_cm2=r,rear_js_mA_cm2=js[0],front_js_mA_cm2=js[1],window_js_mA_cm2=js[2],balance_residual_mA_cm2=g-r+j-sum(js))
            except Exception as exc:
                row["errors"]=str(row.get("errors",""))+"; "+repr(exc)
            w.writerow(row); f.flush(); print(row,flush=True)
    print("RESULTS:",dest)

if __name__=="__main__":
    main()
