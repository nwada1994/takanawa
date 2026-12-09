"""Measure RIGU's transverse frame with high-contrast tensors."""
from pathlib import Path
import re

import numpy as np
from scipy.optimize import least_squares
import probe_restraint_weight_rule as p
from takanawa.dev import shelxl

out = Path('out/rigu/precision')
rng = np.random.default_rng(247)
reference = np.array([1., 1.60875, 1.78283])
reference /= np.linalg.norm(reference)
perp = np.cross(reference, [1., 0., 0.]); perp /= np.linalg.norm(perp)
directions = list(rng.normal(size=(20, 3)))
directions += [reference * np.cos(a) + perp * np.sin(a) for a in (.1, .01, .001, .0001)]
observations = []
for i, direction in enumerate(directions):
    z = np.array(direction) / np.linalg.norm(direction)
    sites = p.SITES.copy()
    sites[1] = sites[0] + 1.45*z
    # Positive definite ADPs, a large, non-degenerate projected difference.
    a = (1.1, 1.3, 1.5, .30, .35, .40)
    b = (.3, .3, .3, 0, 0, 0)
    text, hkl = p.micro_inputs(sites, {0: a, 1: b}, 1)
    name = f'case{i:02}'
    p.survey.run_one(out, name, shelxl.edited(text, ls_cycles=0, add=['MORE 3', 'RIGU C1 C2']), hkl)
    lst = (out / name / 't.lst').read_text(encoding='latin-1')
    rows = re.findall(r'([-\d.]+)\s+([-\d.]+)\s+RIGU\s+(zz|xz|yz)\s+C1\s+C2', lst)
    print(name, 'direction', z.tolist(), 'rows', rows, flush=True)
    if len(rows) != 3:
        continue
    observations.append((z, np.array([float(row[0]) for row in rows])))

u = np.array([[.8, .4, .35], [.4, 1., .3], [.35, .3, 1.2]])
def predict(z, pars):
    x = np.cross(z, [1., *pars]); x /= np.linalg.norm(x)
    y = np.cross(x, z)
    return np.array([z@u@z, x@u@z, y@u@z])

for n in (20, len(observations)):
    def residual(pars):
        return np.concatenate([predict(z, pars)[1:] - row[1:] for z, row in observations[:n]])
    fit = least_squares(residual, [1.60875, 1.78283], xtol=1e-14, ftol=1e-14, gtol=1e-14)
    print('fit', n, fit.x.tolist(), 'max residual', max(abs(residual(fit.x))), flush=True)
