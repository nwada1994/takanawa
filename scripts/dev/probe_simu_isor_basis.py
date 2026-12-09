"""Compare five SIMU tensor metrics against first-cycle SHELXL esds."""
from pathlib import Path
import json
import re
import numpy as np
from cctbx import adptbx
from cctbx.array_family import flex
import probe_dfix_weights as p

text = p.micro('centric', 2).replace('90 90 90', '90 110 90', 1)
hkl = p.data(text, dmin=1.1)
r, eq = p.state(text, hkl)
text = p.base.scenarios.with_osf(text, np.sqrt(eq['k']))
k0 = float(re.search(r'^FVAR\s+(\S+)', text, re.M)[1]) ** 2
r, eq = p.state(text, hkl, k0)
xs, cell = r.model.xray_structure, r.model.xray_structure.unit_cell()
xsmap, jac = xs.parameter_map(), r.reparametrisation.jacobian_transpose_matching_grad_fc()
current = p.shelxl.edited(text, ls_cycles=1, add=['MORE 3', 'SIMU .0005 .0005 2 C1 C2'])
_, lst = p.observe(type('Args', (), {'output': Path('out/simu-isor/basis'), 'reuse': False})(), 'simu', current, hkl)
printed = p.base.printed_shifts(lst)
transforms = {}
for key, convert in [('cif', adptbx.u_star_as_u_cif), ('cart', adptbx.u_star_as_u_cart)]:
    matrix = np.array([convert(cell, tuple(v)) for v in np.eye(6)]).T
    transforms[key] = matrix
    transforms[key+'_sqrt2'] = np.diag([1, 1, 1, 2**.5, 2**.5, 2**.5]) @ matrix
transforms['star_scaled'] = np.diag(np.array(cell.parameters()[:3])[[0,1,2,0,0,1]] * np.array(cell.parameters()[:3])[[0,1,2,1,2,2]])
for key, mat in transforms.items():
    rows = []
    for coeff in mat:
        full = np.zeros(xsmap.n_parameters)
        for sign, idx in [(1, 0), (-1, 1)]:
            start = xsmap[idx].u_aniso
            full[start:start+6] += sign * coeff
        row = np.r_[0, (jac * flex.double(full)).as_numpy_array()]
        rows.append((row, 0, .0005))
    _, inverse = p.restrained(eq, rows, eq['Q']/eq['n'])
    result = p.su_errors(r, inverse, eq['Q']/(eq['n']-eq['p']), printed)
    names = list(p.base.displayed_step(r, np.zeros(len(inverse))))
    cols = [p.base.displayed_step(r, b) for b in np.eye(len(inverse))]
    mapping = np.array([[c[k] for c in cols] for k in names])
    sigma = np.sqrt(np.maximum(np.einsum('ij,jk,ik->i', mapping, inverse, mapping) * eq['Q']/(eq['n']-eq['p']), 0))
    differences = [abs(s-printed[k.upper()][1]) for k, s in zip(names, sigma) if k.upper() in printed and k != 'OSF']
    result['max_abs'] = max(differences)
    result['outside_rounding'] = sum(bool(x > .0000051) for x in differences)
    print(key, json.dumps({k: result[k] for k in ('n', 'median_ratio', 'max_relative_error', 'max_abs', 'outside_rounding')}), flush=True)
