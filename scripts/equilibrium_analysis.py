"""Summarize SCAPS equilibrium bulk profiles and export comparative figures.
Layer boundaries are inferred from band-gap discontinuities; inspect raw data
if adjacent layers share a gap. Electric potential drop is integrated from E.
"""
import argparse
import csv
from pathlib import Path
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
MODELS=("prior","neff")

def read_bulk(path):
    rows=[]
    active=False
    for line in path.read_text(errors="replace").splitlines():
        if line.strip().lower()=="bulk":
            active=True
            continue
        if not active:
            continue
        try:
            a=list(map(float,line.split()))
        except ValueError:
            if rows: break
            continue
        if len(a)==23:
            rows.append(a)
        elif rows:
            break
    if len(rows)<2:
        raise ValueError(f"No bulk profile in {path}")
    a=np.array(rows)
    if not np.isfinite(a).all() or np.any(np.diff(a[:,1])<0):
        raise ValueError(f"Invalid bulk grid in {path}")
    return a

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--directory",type=Path)
    args=p.parse_args()
    dirs=sorted((ROOT/"runs").glob("equilibrium_*"))
    dest=args.directory or (dirs[-1] if dirs else None)
    if dest is None: raise SystemExit("No equilibrium runs")
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig,axs=plt.subplots(3,2,figsize=(11,10),layout="constrained")
    summary=[]
    for model in MODELS:
        a=read_bulk(dest/f"D20_if_cv_{model}_dark0.eb")
        x=a[:,1]; gap=a[:,3]-a[:,6]; E=a[:,12]
        potential=np.r_[0,-np.cumsum((E[1:]+E[:-1])*0.5*np.diff(x)*1e-4)]
        np.savetxt(dest/f"{model}_profiles.csv",np.column_stack([x,a[:,3:13],potential]),delimiter=",",header="x_um,Ec_eV,Fn_eV,Fp_eV,Ev_eV,n_cm3,p_cm3,rho_defect_cm3,net_doping_cm3,rho_cm3,E_V_cm,relative_potential_V",comments="")
        cuts=np.r_[0,np.where(np.abs(np.diff(gap))>0.05)[0]+1,len(a)]
        for k,(lo,hi) in enumerate(zip(cuts[:-1],cuts[1:]),1):
            b=a[lo:hi]; xx=x[lo:hi]; ee=E[lo:hi]
            row=dict(model=model,region=k,x_start_um=xx[0],x_end_um=xx[-1],Eg_eV=np.median(gap[lo:hi]),net_doping_cm3=np.median(b[:,10]),E_min_V_cm=ee.min(),E_max_V_cm=ee.max(),potential_drop_V=potential[hi-1]-potential[lo],n_median_cm3=np.median(b[:,7]),p_median_cm3=np.median(b[:,8]),rho_median_cm3=np.median(b[:,11]),max_Fn_minus_Fp_eV=np.max(np.abs(b[:,4]-b[:,5])))
            summary.append(row)
            print(row)
        for j,label in [(3,"Ec"),(6,"Ev"),(4,"Fn")]:
            axs[0,0].plot(x,a[:,j],label=f"{model} {label}")
        axs[0,1].plot(x,E,label=model)
        for j,label in [(7,"n"),(8,"p")]:
            axs[1,0].semilogy(x,np.maximum(a[:,j],1e-300),label=f"{model} {label}")
        axs[1,1].plot(x,a[:,11],label=model)
        axs[2,0].plot(x,potential,label=model)
        axs[2,1].plot(x,a[:,9],label=model)
    for ax,y in zip(axs.flat,["Energy (eV)","Electric field (V/cm)","Carrier density (cm⁻³)","Net space charge / q (cm⁻³)","Relative potential (V)","Defect charge / q (cm⁻³)"]):
        ax.set(xlabel="Position (µm)",ylabel=y)
        ax.legend(fontsize=8)
        ax.grid(alpha=.2)
    fig.savefig(dest/"equilibrium_comparison.png",dpi=300)
    plt.close(fig)
    with (dest/"region_summary.csv").open("w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(summary[0]))
        w.writeheader(); w.writerows(summary)
    print("RESULTS:",dest)

if __name__=="__main__":
    main()
