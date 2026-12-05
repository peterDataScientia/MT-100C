"""Effective back-contact work function sensitivity; not measured work functions."""
import re
from scripts import interface_sensitivity as interface

CASES={'contact_460':4.60,'contact_470':4.70,'contact_480':4.80,
       'contact_490':4.90,'contact_500':5.00,'contact_510':5.10}
original_prepare=interface.prepare

def prepare(home,label):
    tag=original_prepare(home,label)
    path=home/'def'/(tag+'.def')
    raw=path.read_bytes()
    start=raw.index(b'back contact')
    end=raw.index(b'layer',start)
    block=raw[start:end]
    block,n=re.subn(rb'(?m)^Fi_m : [^\r\n]+',f'Fi_m : {CASES[label]:.2f} [eV]'.encode(),block)
    assert n==1
    path.write_bytes(raw[:start]+block+raw[end:])
    return tag

if __name__=='__main__':
    interface.PROFILES={label:[(1,1e13,0.6),(2,1e13,0.6)] for label in CASES}
    interface.prepare=prepare
    interface.main()
