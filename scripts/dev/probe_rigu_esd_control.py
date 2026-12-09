"""Check first-cycle esd calculation without RIGU for the same structures."""
from pathlib import Path
import re
import numpy as np
import probe_dfix_weights as p
import probe_restraint_weight_rule as survey
from takanawa.dev import shelxl

root=Path('out/rigu/precision')
for i in (0,4,9,13,19):
    old=root/f'case{i:02}'
    text=(old/'t.ins').read_text(encoding='latin-1')
    hkl=(old/'t.hkl').read_text(encoding='latin-1')
    text=shelxl.edited(text,drop={'RIGU'},ls_cycles=1)
    name=f'control{i:02}'
    survey.survey.run_one(root,name,text,hkl)
    r,eq=p.state(text,hkl,float(re.search(r'^FVAR\s+(\S+)',text,re.M)[1])**2)
    _,inverse=p.restrained(eq,[],eq['Q']/eq['n'])
    printed=p.base.printed_shifts((root/name/'t.lst').read_text(encoding='latin-1'))
    errors=p.su_errors(r,inverse,eq['Q']/(eq['nf']-eq['p']),printed)
    differences={k:abs((v-1)*printed[k.upper()][1]) for k,v in errors['ratios'].items()}
    print(name,'max_abs',max(differences.values()),'outside',sum(v>.000005 for v in differences.values()),flush=True)
