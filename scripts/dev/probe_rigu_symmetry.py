"""Observe RIGU with EQIV and an inversion-centre atom."""
from pathlib import Path
import re
import numpy as np
import probe_restraint_weight_rule as p
from takanawa.dev import shelxl

out=Path('out/rigu/symmetry')
cases=[]
sites=p.SITES.copy();sites[0]=(.7,.75,.8);sites[1]=(-2.1,-.75,-.8)
text,hkl=p.micro_inputs(sites,None,1)
cases.append(('eqiv_explicit',text,hkl,['EQIV $1 -x,-y,-z','RIGU C1 C2_$1']))
cases.append(('eqiv_global',text,hkl,['RIGU']))
sites=p.SITES.copy();sites[0]=(0,0,0);sites[1]=(1.45,0,0)
text=p.micro_text(sites).replace('0.000000000 0.000000000 0.000000000 11','0.000000000 0.000000000 0.000000000 10.5',1)
hkl,scale=p.make_data(text,1);text=re.sub(r'^FVAR .*$',f'FVAR {np.sqrt(scale):.6f}',text,flags=re.M)
cases.append(('special',text,hkl,['RIGU C1 C2']))
for name,text,hkl,commands in cases:
    p.survey.run_one(out,name,shelxl.edited(text,ls_cycles=0,add=['MORE 3',*commands]),hkl)
    lst=(out/name/'t.lst').read_text(encoding='latin-1')
    for line in lst.splitlines():
        if re.search(r'\bRIGU\s+(?:zz|xz|yz)\b',line): print(name,line.strip(),flush=True)
