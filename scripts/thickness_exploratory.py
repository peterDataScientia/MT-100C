"""Exploratory paired thickness study; D20 baseline did not pass calibration.
A: fixed electronic properties; B: measured-associated Eg/affinity;
C: B plus provisional mapping of admittance trap parameters to one SRH level.
Optical proxy, other layers and contacts held fixed. No validation claim.
"""
import csv,re,shutil
from pathlib import Path
from datetime import datetime
import numpy as np
from scripts.spectral_calibration import change_layer
ROOT=Path(__file__).resolve().parents[1]
BASE="D20_if_cv_prior"
DEVICES={"D10":(235,1.234,4.14,2.98e15,.195,3.21e-16),
         "D20":(550,1.203,4.26,3.23e15,.183,8.75e-17),
         "D30":(730,1.182,4.37,2.93e15,.214,1.21e-15)}
ARMS=("fixed","electronic","electronic_trap")

def replace_one(raw,pattern,value):
    raw,n=re.subn(pattern,lambda m:value,raw,flags=re.M)
    if n!=1: raise ValueError(f"Expected one field: {pattern}, found {n}")
    return raw

def prepare(raw,device,arm):
    d,eg,chi,nt,et,sp=DEVICES[device]
    if arm=="fixed": _,eg,chi,nt,et,sp=DEVICES["D20"]
    raw=change_layer(raw,"Sb2Se3","Eg",eg)
    raw=change_layer(raw,"Sb2Se3","chi",chi)
    start=raw.index("name : Sb2Se3")
    end=raw.index("interface properties",start)
    b=raw[start:end]
    b=replace_one(b,r"^d :[^\r\n]+",f"d : {d*1e-9:.8e} [m]")
    if arm=="electronic_trap":
        def nt_record(m):
            fields=m.group(1).split("\t")
            for i in (0,1,2,5,6): fields[i]=f"{nt*1e6:.8e}"
            return "Nt(x) :\t"+"\t".join(fields)
        b,n=re.subn(r"(?m)^Nt\(x\) :\t([^\r\n]+)",nt_record,b)
        if n!=1: raise ValueError("Unexpected Nt record")
        for field in ("Nleft","Nright"):
            b=replace_one(b,rf"^{field} :[^\r\n]+",f"{field} : {nt*1e6:.8e} [/m^3]")
        b=replace_one(b,r"^sigma_p :[^\r\n]+",f"sigma_p : {sp*1e-4:.8e} [m^2]")
        b=replace_one(b,r"^Et :[^\r\n]+",f"Et : {et:.8e} [eV]")
    return raw[:start]+b+raw[end:]

def metrics(path):
    rows=[]
    for line in path.read_text(errors="replace").splitlines():
        try: a=list(map(float,line.split()))
        except ValueError: continue
        if len(a)==11 and 0<=a[0]<=.701: rows.append(a[:2])
    if len(rows)<2: raise ValueError("No IV data")
    a=np.array(rows); v,j=a.T
    if abs(v[0])>1e-6 or np.any(np.diff(v)<=0): raise ValueError("Invalid IV grid")
    out={"Jsc_mA_cm2":-j[0],"max_converged_V":v[-1]}
    crossings=np.where((j[:-1]<0)&(j[1:]>=0))[0]
    if not len(crossings): return out
    k=crossings[0]; voc=v[k]-j[k]*(v[k+1]-v[k])/(j[k+1]-j[k])
    p=float(np.max(-v[:k+1]*j[:k+1]))
    out.update(Voc_V=voc,PCE_pct=p,FF_pct=100*p/(voc*(-j[0])))
    return out

def main():
    import anyio
    from scaps_mcp.config import load_settings
    from scaps_mcp.runner import Runner
    s=load_settings()
    raw=(s.home/"def"/(BASE+".def")).read_bytes().decode("ascii")
    dest=ROOT/"runs"/("thickness_exploratory_"+datetime.now().strftime("%Y%m%d_%H%M%S"))
    dest.mkdir(parents=True)
    fields=["device","arm","thickness_nm","status","Voc_V","Jsc_mA_cm2","FF_pct","PCE_pct","max_converged_V","run_id","errors"]
    with (dest/"summary.csv").open("w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=fields); w.writeheader()
        for device in DEVICES:
            for arm in ARMS:
                tag=f"MT_{device}_{arm}"
                model=prepare(raw,device,arm)
                (s.home/"def"/(tag+".def")).write_bytes(model.encode("ascii"))
                (dest/(tag+".def")).write_bytes(model.encode("ascii"))
                script="\n".join(["set quitscript.quitSCAPS","set errorhandling.overwritefile","clear all",f"load definitionfile {tag}.def","load spectrumfile AM1_5G 1 sun.spe","clear actions","action light","action workingpoint.temperature 298.15","action iv.startV 0","action iv.stopV 0.7","action iv.increment 0.005","action iv.doiv","calculate singleshot",f"save results.iv {tag}.iv"])+"\n"
                (dest/(tag+".script")).write_text(script)
                row=dict(device=device,arm=arm,thickness_nm=DEVICES[device][0],status="failed")
                try:
                    out=anyio.run(Runner(s).run,script,[tag+".iv"])
                    row.update(run_id=out.run_id,errors=str(out.errors))
                    for fn,path in out.files.items(): shutil.copyfile(path,dest/fn)
                    if (dest/(tag+".iv")).is_file():
                        row.update(metrics(dest/(tag+".iv")))
                        if "Voc_V" in row and not out.timed_out:
                            row["status"]="ok" if not out.errors else "crossing_with_warning"
                        else: row["status"]="incomplete"
                except Exception as e: row["errors"]=str(row.get("errors",""))+"; "+repr(e)
                w.writerow(row);f.flush();print(row,flush=True)
    print("RESULTS:",dest)
if __name__=="__main__": main()
