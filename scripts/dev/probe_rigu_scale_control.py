"""Remove initial-scale error from RIGU first-cycle uncertainty comparisons."""
from pathlib import Path
import re
import numpy as np
import probe_dfix_weights as p
import probe_restraint_weight_rule as survey
from takanawa.dev import shelxl

root=Path('out/rigu/precision')
for i in (0,4,9,13,19):
    old=root/f'case{i:02}';text=(old/'t.ins').read_text();hkl=(old/'t.hkl').read_text()
    text=shelxl.edited(text,ls_cycles=1)
    for _ in range(8):
        osf=float(re.search(r'^FVAR\s+(\S+)',text,re.M)[1])
        _,eq=p.state(text,hkl,osf**2)
        text=re.sub(r'^FVAR\s+\S+',f'FVAR {np.sqrt(eq["k"]):.9f}',text,flags=re.M)
    name=f'scale{i:02}'
    survey.survey.run_one(root,name,text,hkl)
    print(name,'k0,k',osf**2,eq['k'],flush=True)
