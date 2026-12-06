"""Check EQE-derived Jsc using SCAPS bin-integrated spectrum (not W/m2/nm)."""
import math
from scripts.salem_audit import ROOT,TAG,rows
from pathlib import Path
import csv
def main():
    d=sorted(p.parent for p in (ROOT/'runs').glob('salem_*/'+TAG+'_light.iv'))[-1]
    qe=sorted(rows(d/(TAG+'_qe.qe'),3))
    iv=rows(d/(TAG+'_light.iv'),11)
    sp=sorted(rows(d/'AM1_5G 1 sun.spe',2))
    assert len(qe)==81 and len(iv)==121 and len(sp)>10
    assert all(0<=x[1]<=100 for x in qe)
    assert all(w>0 and p>=0 for w,p in sp)
    power=sum(p for w,p in sp)
    assert 990<power<1010, power
    import bisect
    wl=[x[0] for x in qe]
    q,h,c=1.602176634e-19,6.62607015e-34,299792458
    def eqe(w):
        if not wl[0]<=w<=wl[-1]: return None
        i=bisect.bisect_left(wl,w)
        if i==0 or wl[i]==w:return qe[i][1]/100
        a,b=qe[i-1],qe[i]
        return (a[1]+(b[1]-a[1])*(w-a[0])/(b[0]-a[0]))/100
    j=0.; omitted=0.; ideal=0.
    for w,p in sp:
        # W/m2 per bin -> photons/m2/s -> A/m2 -> mA/cm2.
        current=q*p*w*1e-9/(h*c)*.1
        e=eqe(w)
        if e is None: omitted+=current
        else:
            j+=current*e
            ideal+=current
    jsc=abs(min(iv,key=lambda x:abs(x[0]))[1])
    diff=100*(j-jsc)/jsc
    result=dict(power_W_m2=power,Jsc_IV_mA_cm2=jsc,Jsc_EQE_in_range_mA_cm2=j,
                relative_difference_pct=diff,ideal_current_in_range_mA_cm2=ideal,
                omitted_photon_current_upper_bound_mA_cm2=omitted)
    for k,v in result.items(): print(k,round(v,6))
    print('Diagnostic agreement (within 3%):',abs(diff)<=3)
    print('Note: EQE outside measured interval is unknown; omitted upper bound assumes 100% EQE there.')
    print('Agreement is internal consistency, not independent experimental validation.')
    with (d/'eqe_current_check.csv').open('w',newline='') as f:
        wr=csv.DictWriter(f,fieldnames=result);wr.writeheader();wr.writerow(result)
if __name__=='__main__':main()
