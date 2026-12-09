"""Observe transverse axes and large-residual weighting above the sigma floor."""
from pathlib import Path
import re
import numpy as np
import probe_restraint_weight_rule as p
from takanawa.dev import shelxl

out = Path('out/rigu/direction')
for axis in range(3):
    sites = p.SITES.copy()
    sites[1] = sites[0] + np.eye(3)[axis] * 1.45
    for cross in range(3):
        if cross == axis:
            continue
        a = [.04, .05, .06, 0., 0., 0.]
        ij = {(1, 2): 3, (0, 2): 4, (0, 1): 5}[tuple(sorted((axis, cross)))]
        a[ij] = .02
        text, hkl = p.micro_inputs(sites, {0: tuple(a), 1: (.08, .07, .09, 0, 0, 0)}, 1)
        tag = f'a{axis}_cross{cross}'
        p.survey.run_one(out, tag, shelxl.edited(text, ls_cycles=0, add=['MORE 3', 'RIGU C1 C2']), hkl)
        for line in (out / tag / 't.lst').read_text(encoding='latin-1').splitlines():
            if re.search(r'\bRIGU\s+(?:zz|xz|yz)\b', line):
                print(tag, line.strip(), flush=True)

u = {0: (.75, .75, .75, .25, .25, .25),
     1: (.10, .10, .10, 0, 0, 0)}
text, hkl = p.micro_inputs(p.SITES, u, 20)
for sigma in (.001, .002):
    tag = f'weight_{sigma}'
    p.run(out, tag, text, hkl, lambda s: f'RIGU {s} {s} C1 C2', sigma, False)
a = p.base.printed_shifts((out / 'weight_0.001/t.lst').read_text(encoding='latin-1'))
b = p.base.printed_shifts((out / 'weight_0.002/t.lst').read_text(encoding='latin-1'))
print('paired esds:', p.compare(a, b, ['C1', 'C2']), flush=True)
