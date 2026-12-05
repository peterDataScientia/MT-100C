"""Integrate generation and bulk recombination per layer from existing EB files.
Residual G-Rbulk-|J| is a diagnostic, not a direct interface recombination measurement.
"""
import csv
from pathlib import Path
import numpy as np
from scripts.equilibrium_analysis import read_bulk
ROOT=Path(__file__).resolve().parents[1]
Q_MA=1.602176634e-16

def integral(a, col):
    return float(np.sum((a[:-1,col]+a[1:,col])*0.5*np.diff(a[:,1])*1e-4)*Q_MA)

def main():
    import argparse
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--directory",type=Path)
    args=p.parse_args()
    dirs=sorted((ROOT/"runs").glob("operating_points_*"))
    dest=args.directory or (dirs[-1] if dirs else None)
    if dest is None: raise SystemExit("No operating point runs")
    rows=[]; totals=[]
    for path in sorted(dest.glob("*.eb")):
        a=read_bulk(path)
        gap=a[:,3]-a[:,6]
        cuts=np.r_[0,np.where(np.abs(np.diff(gap))>0.05)[0]+1,len(a)]
        case=path.stem
        if len(cuts)!=5: raise ValueError(f"Expected four layers in {path}")
        gtot=rtot=0.
        for layer,lo,hi in zip(("Spiro","Sb2Se3","CdS","window"),cuts[:-1],cuts[1:]):
            b=a[lo:hi]
            g,r=integral(b,18),integral(b,19)
            gtot+=g; rtot+=r
            row=dict(case=case,layer=layer,G_mA_cm2=g,Rbulk_mA_cm2=r,x_start_um=b[0,1],x_end_um=b[-1,1])
            rows.append(row); print(row)
        j=float(np.median(a[:,17]))
        total=dict(case=case,G_mA_cm2=gtot,Rbulk_mA_cm2=rtot,J_signed_mA_cm2=j,residual_mA_cm2=gtot-rtot+j)
        totals.append(total); print("TOTAL",total)
        # Retain non-bulk text (including any interface output) verbatim for inspection.
        lines=path.read_text(errors="replace").splitlines()
        tail=[]; started=False
        for line in lines:
            if line.strip().lower()=="bulk": started=True; continue
            if not started: continue
            try: nums=list(map(float,line.split()))
            except ValueError: nums=[]
            if len(nums)!=23 and line.strip(): tail.append(line)
        (dest/(case+"_nonbulk.txt")).write_text("\n".join(tail),encoding="utf-8")
    if not rows: raise SystemExit("No EB profiles found")
    for name,data in [("layer_recombination.csv",rows),("recombination_balance.csv",totals)]:
        with (dest/name).open("w",newline="") as f:
            w=csv.DictWriter(f,fieldnames=list(data[0])); w.writeheader(); w.writerows(data)
    print("RESULTS:",dest)
if __name__=="__main__":
    main()
