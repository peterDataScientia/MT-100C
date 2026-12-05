"""Test absorber SRH recombination with fixed dual interfaces and 5 eV back contact.
All altered defect parameters are sensitivity assumptions, not measurements.
"""
import re
from scripts import interface_sensitivity as interface
from scripts import contact_sensitivity as contact

CASES = {
    "srh_reference": None,
    "srh_midgap": (3.23e15, 1e-15),
    "srh_midgap_N16": (1e16, 1e-15),
    "srh_midgap_N17": (1e17, 1e-15),
    "srh_midgap_N18": (1e18, 1e-15),
    "srh_midgap_sigma14": (3.23e15, 1e-14),
}

def prepare(home, label):
    tag = contact.prepare(home, label)
    case = CASES[label]
    if case is None:
        return tag
    nt, sigma = case
    path = home / "def" / (tag + ".def")
    raw = path.read_bytes()
    start = raw.index(b"name : Sb2Se3")
    end = raw.index(b"interface properties", start)
    block = raw[start:end]
    def change(pattern, replacement):
        nonlocal block
        block, count = re.subn(pattern, replacement, block, flags=re.M)
        if count != 1:
            raise ValueError(f"Unexpected absorber definition: {pattern!r}")
    # Native SI units: density cm^-3 -> m^-3; cross section cm^2 -> m^2.
    density = f"{nt*1e6:.8e}"
    change(rb"^Nt\(x\) :[^\r\n]+", f"Nt(x) : {density} {density} {density} 1.000000e+00 1.000000e+00 {density} {density} 01 [/m^3]".encode())
    for key in (b"Nleft", b"Nright"):
        change(rb"^"+key+rb" :[^\r\n]+", key+b" : "+density.encode()+b" [/m^3]")
    for key in (b"sigma_n", b"sigma_p"):
        change(rb"^"+key+rb" :[^\r\n]+", key+f" : {sigma*1e-4:.8e} [m^2]".encode())
    change(rb"^Et :[^\r\n]+", b"Et : 0.6015 [eV]")
    path.write_bytes(raw[:start]+block+raw[end:])
    return tag

if __name__ == "__main__":
    contact.CASES = {label: 5.00 for label in CASES}
    interface.PROFILES = {label: [(1,1e13,0.6),(2,1e13,0.6)] for label in CASES}
    interface.prepare = prepare
    interface.main()
