"""Observe transverse frame close to the fitted reference direction."""
from pathlib import Path
import re
import numpy as np
import probe_restraint_weight_rule as p
from takanawa.dev import shelxl

out = Path('out/rigu/parallel')
v=np.array([1.,1.60869208,1.78260373]); v/=np.linalg.norm(v)
axis=np.cross(v,[1.,0.,0.]); axis/=np.linalg.norm(axis)
other=np.cross(v,axis)
for i,(angle,offset) in enumerate([(0,axis),(.00001,axis),(-.00001,axis),
                                    (.001,axis),(.001,other),(.001,-other),
                                    (.0176,axis),(.0176,-axis),(.0176,other),(.0176,-other)]):
    z=v*np.cos(angle)+offset*np.sin(angle)
    sites=p.SITES.copy();sites[1]=sites[0]+1.45*z
    text,hkl=p.micro_inputs(sites,{0:(1.1,1.3,1.5,.3,.35,.4),1:(.3,.3,.3,0,0,0)},1)
    name=f'case{i}'
    p.survey.run_one(out,name,shelxl.edited(text,ls_cycles=0,add=['MORE 3','RIGU C1 C2']),hkl,reuse=True)
    lst=(out/name/'t.lst').read_text(encoding='latin-1')
    print(name,'angle',angle,'offset',offset.tolist(),flush=True)
    for line in lst.splitlines():
        if re.search(r'\bRIGU\s+(?:zz|xz|yz)\b',line): print(line.strip(),flush=True)
