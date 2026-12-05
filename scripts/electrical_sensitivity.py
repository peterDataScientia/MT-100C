"""Stage 1 electrical diagnostic: bulk SRH sensitivity at fixed measured Nt.
Assumed electron capture cross-sections and alternative trap energies are
sensitivity hypotheses, NOT measured values or fitted final parameters.
"""
from pathlib import Path
import re
from scripts import spectral_calibration as spec

# sigma_n in cm^2, trap energy above Ev in eV.
CASES = {
    'bulk_reference': (1e-15, 0.183),
    'bulk_sigma_1e14': (1e-14, 0.183),
    'bulk_sigma_1e13': (1e-13, 0.183),
    'bulk_sigma_1e12': (1e-12, 0.183),
    'bulk_midgap': (1e-15, 0.6015),
    'bulk_midgap_sigma_1e13': (1e-13, 0.6015),
}
original_prepare = spec.prepare

def prepare(home, label):
    # Build the combined spectral model unchanged.
    previous = spec.PROFILES
    spec.PROFILES = {'combined': (0.5,4.0)}
    try:
        tag = original_prepare(home,'combined')
    finally:
        spec.PROFILES = previous
    new = 'D20_elec_'+label
    raw = (home/'def'/(tag+'.def')).read_bytes()
    sigma, energy = CASES[label]
    start = raw.index(b'name : Sb2Se3')
    end = raw.index(b'interface properties',start)
    block = raw[start:end]
    block,n = re.subn(rb'(?m)^sigma_n : [^\r\n]+',f'sigma_n : {sigma*1e-4:.8e} [m^2]'.encode(),block)
    assert n==1
    block,n = re.subn(rb'(?m)^Et : [^\r\n]+',f'Et : {energy:g} [eV]'.encode(),block)
    assert n==1
    raw = raw[:start]+block+raw[end:]
    raw = raw.replace((tag+'.abs').encode(),(new+'.abs').encode())
    (home/'def'/(new+'.def')).write_bytes(raw)
    (home/'absorption'/(new+'.abs')).write_bytes((home/'absorption'/(tag+'.abs')).read_bytes())
    return new

if __name__=='__main__':
    spec.PROFILES = CASES
    spec.prepare = prepare
    spec.main()
