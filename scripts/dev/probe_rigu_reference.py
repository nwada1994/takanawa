"""Test whether one Cartesian reference vector explains transverse axes."""
from pathlib import Path
import re
import numpy as np
import probe_restraint_weight_rule as p
from takanawa.dev import shelxl

out = Path('out/rigu/reference')
cases = [([1, 0, 0], (0, 1)), ([0, 1, 0], (0, 1)),
         ([0, 0, 1], (0, 1)), ([1, 1, 1], (0, 1)),
         ([1, 2, 3], (0, 2))]
for k, (direction, cross) in enumerate(cases):
    d = np.array(direction, dtype=float)
    d /= np.linalg.norm(d)
    sites = p.SITES.copy()
    sites[1] = sites[0] + 1.45 * d
    a = [.7, .7, .7, 0., 0., 0.]
    a[{(1, 2): 3, (0, 2): 4, (0, 1): 5}[cross]] = .4
    text, hkl = p.micro_inputs(sites, {0: tuple(a), 1: (.7, .7, .7, 0, 0, 0)}, 1)
    name = f'case{k}'
    p.survey.run_one(out, name, shelxl.edited(text, ls_cycles=0, add=['MORE 3', 'RIGU C1 C2']), hkl)
    for line in (out / name / 't.lst').read_text(encoding='latin-1').splitlines():
        if re.search(r'\bRIGU\s+(?:zz|xz|yz)\b', line):
            print(name, line.strip(), flush=True)
