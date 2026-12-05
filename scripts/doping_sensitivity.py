"""Absorber acceptor-density diagnostic with fixed N16 SRH and interfaces.
Density values are sensitivity assumptions; do not treat as measured quantities.
"""
import re
from scripts import interface_sensitivity as interface
from scripts import contact_sensitivity as contact
from scripts import recombination_sensitivity as srh

CASES = {"doping_12": 1e12, "doping_13": 1e13,
         "doping_14": 1e14, "doping_15": 1e15, "doping_16": 1e16}

def prepare(home, label):
    tag = srh.prepare(home, label)
    path = home / "def" / (tag + ".def")
    raw = path.read_bytes()
    start = raw.index(b"name : Sb2Se3")
    end = raw.index(b"interface properties", start)
    block = raw[start:end]
    n = f"{CASES[label]*1e6:.8e}"
    replacement = f"Na(y) : {n} {n} {n} 1.000000e+00 1.000000e+00 {n} {n} 00 [/m^3]".encode()
    block, count = re.subn(rb"(?m)^Na\(y\) :[^\r\n]+", replacement, block)
    if count != 1:
        raise ValueError("Expected exactly one absorber acceptor density")
    path.write_bytes(raw[:start] + block + raw[end:])
    return tag

if __name__ == "__main__":
    srh.CASES = {label: (1e16, 1e-15) for label in CASES}
    contact.CASES = {label: 5.00 for label in CASES}
    interface.PROFILES = {label: [(1,1e13,0.6),(2,1e13,0.6)] for label in CASES}
    interface.prepare = prepare
    interface.main()
