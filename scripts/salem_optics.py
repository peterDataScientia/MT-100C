"""Salem published A/B optical law, with an explicitly provisional Urbach tail.
No fitting to Jsc; compare optics only, keeping electrical settings unchanged.
DOI 10.1088/2515-7655/acf688; SCAPS optical absorption application note.
"""
import math, shutil
from scripts import salem_benchmark as bench

_original=bench.prepare
def prepare(home):
    old=_original(home)
    tag='Salem2023_published_optics'
    raw=(home/'def'/(old+'.def')).read_bytes()
    raw=raw.replace((old+'.abs').encode(),(tag+'.abs').encode())
    (home/'def'/(tag+'.def')).write_bytes(raw)
    # A in cm^-1 eV^-1/2, B in cm^-1 eV^1/2. Output m^-1.
    # Continuity at Eg+Eu is an explicit approximation, not exact SCAPS tail law.
    A,B,Eg,Eu=2.967e5,1.095e-12,1.2,.020
    pivot=Eg+Eu
    def alpha(E):
        if E>=pivot: return (A+B/E)*math.sqrt(E-Eg)
        return (A+B/pivot)*math.sqrt(Eu)*math.exp((E-pivot)/Eu)
    lines=['/ Salem A/B law; approximate continuous 20 meV tail','/ wavelength nm alpha m^-1']
    for wl in range(250,1201):
        lines.append(f'{wl} {100*alpha(1239.976/wl):.9e}')
    (home/'absorption'/(tag+'.abs')).write_text('\n'.join(lines)+'\n',encoding='ascii')
    return tag

if __name__=='__main__':
    bench.prepare=prepare
    bench.main()
