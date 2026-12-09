"""Probe the RIGU residual cap with every component over 100 sigma."""
from pathlib import Path
import re
import numpy as np
import probe_restraint_weight_rule as p
from takanawa.dev import shelxl

out = Path('out/rigu/large_residual')
sites = p.SITES.copy(); sites[1] = sites[0] + (.4, 0, 0)
u = {0:(.4,.4,.4,0,0,.38), 1:(.02,.02,.02,0,0,0)}
text, hkl = p.micro_inputs(sites, u, 20)
for sigma in (.001, .002):
    for cycles in (0, 1):
        name = f's{sigma}_ls{cycles}'
        ins = shelxl.edited(text, ls_cycles=cycles,
                            add=['MORE 3', 'BIND C1 C2', f'RIGU {sigma} {sigma} C1 C2'])
        p.survey.run_one(out, name, ins, hkl)
        lst = (out/name/'t.lst').read_text(encoding='latin-1')
        for line in lst.splitlines():
            if re.search(r'\bRIGU\s+(?:zz|xz|yz)\b', line):
                print(name, line.strip(), flush=True)
a = p.base.printed_shifts((out/'s0.001_ls1/t.lst').read_text(encoding='latin-1'))
b = p.base.printed_shifts((out/'s0.002_ls1/t.lst').read_text(encoding='latin-1'))
print('comparison', p.compare(a, b, ['C1', 'C2']), flush=True)
