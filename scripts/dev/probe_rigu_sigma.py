"""Measure RIGU sigma against bond length, Ueq, and the input floor."""
from pathlib import Path
import re
import numpy as np
import probe_restraint_weight_rule as p
from takanawa.dev import shelxl

out = Path('out/rigu/sigma')
cases = [(f'd{d}_u{u}', d, u, '.004 .004')
         for d, u in [(1.2, .02), (1.4, .1), (1.6, .25), (1.8, .5)]]
cases += [(f'floor{s}', 1.45, .12, f'{s} {s}')
          for s in (-.0011, -.0009, 0, .0009, .001, .0011)]
cases += [(f'precise{d}_u{u}', d, u, '.04 .04')
          for d,u in [(1.2,.02),(1.4,.1),(1.6,.25),(1.8,.5),(1.45,1.6)]]
cases += [('iso_high_small',1.45,1.6,'.004 .004')]
cases += [(f'iso_high_s{s}',1.45,1.6,f'{s} {s}') for s in (.001,.002,.003,.005,.006,.01,.02)]
for name, d, total, sigma in cases:
    sites = p.SITES.copy(); sites[1] = sites[0] + (d, 0, 0)
    v = total/2
    text, hkl = p.micro_inputs(sites, {0:(v,v,v,0,0,0), 1:(v,v,v,0,0,0)}, 1)
    p.survey.run_one(out, name, shelxl.edited(text, ls_cycles=0,
                      add=['MORE 3', f'RIGU {sigma} C1 C2']), hkl, reuse=True)
    lst = (out / name / 't.lst').read_text(encoding='latin-1')
    print(name, 'factor', d*np.sqrt(1+total/.16), flush=True)
    for line in lst.splitlines():
        if re.search(r'\bRIGU\s+(?:zz|xz|yz)\b', line):
            print(line.strip(), flush=True)

for sigma in ('.004', '.04'):
    sites=p.SITES.copy();sites[1]=sites[0]+(1.45,0,0)
    a=(1.1,1.3,1.5,.30,.35,.40);b=(.3,.3,.3,0,0,0)
    text,hkl=p.micro_inputs(sites,{0:a,1:b},1)
    name=f'anisotropic_{sigma}'
    p.survey.run_one(out,name,shelxl.edited(text,ls_cycles=0,
                     add=['MORE 3',f'RIGU {sigma} {sigma} C1 C2']),hkl,reuse=True)
    for line in (out/name/'t.lst').read_text(encoding='latin-1').splitlines():
        if re.search(r'\bRIGU\s+(?:zz|xz|yz)\b',line): print(name,line.strip(),flush=True)
