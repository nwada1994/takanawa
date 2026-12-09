"""Compare five ISOR tensor metrics against first-cycle SHELXL esds."""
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
current = p.shelxl.edited(text, ls_cycles=1, add=['MORE 3', 'ISOR .001 .001 C2'])
_, lst = p.observe(type('Args', (), {'output': Path('out/simu-isor/basis'), 'reuse': False})(), 'isor', current, hkl)
printed = p.base.printed_shifts(lst)
unit = np.eye(6)
cif = np.array([adptbx.u_star_as_u_cif(cell, tuple(v)) for v in unit]).T
cart = np.array([adptbx.u_star_as_u_cart(cell, tuple(v)) for v in unit]).T
ueq = np.array([adptbx.u_star_as_u_iso(cell, tuple(v)) for v in unit])
iso_star = adptbx.u_iso_as_u_star(cell, 1.)
iso_cif = np.array(adptbx.u_star_as_u_cif(cell, iso_star))
iso_cart = np.array([1, 1, 1, 0, 0, 0])
base_cif = cif - np.outer(iso_cif, ueq)
base_cart = cart - np.outer(iso_cart, ueq)
sqrt2 = np.diag([1, 1, 1, 2**.5, 2**.5, 2**.5])
transforms = {'cif': base_cif, 'cart': base_cart, 'cif_sqrt2': sqrt2 @ base_cif,
              'cart_sqrt2': sqrt2 @ base_cart,
              'diagonal_cif': cif - np.outer(iso_cart, ueq)}
for key, mat in transforms.items():
    rows = []
    for coeff in mat:
        full = np.zeros(xsmap.n_parameters)
        start = xsmap[1].u_aniso
        full[start:start+6] = coeff
        row = np.r_[0, (jac * flex.double(full)).as_numpy_array()]
        rows.append((row, 0, .001))
    _, inverse = p.restrained(eq, rows, eq['Q']/eq['n'])
    result = p.su_errors(r, inverse, eq['Q']/(eq['n']-eq['p']), printed)
    names = list(p.base.displayed_step(r, np.zeros(len(inverse))))
    cols = [p.base.displayed_step(r, b) for b in np.eye(len(inverse))]
    mapping = np.array([[c[k] for c in cols] for k in names])
    sigmas = np.sqrt(np.maximum(np.einsum('ij,jk,ik->i', mapping, inverse, mapping) * eq['Q']/(eq['n']-eq['p']), 0))
    differences = [abs(s-printed[k.upper()][1]) for k, s in zip(names, sigmas) if k.upper() in printed and k != 'OSF']
    print(key, json.dumps({'max_abs': max(differences), 'outside_rounding': sum(bool(x > .0000051) for x in differences), 'max_relative_error': result['max_relative_error']}), flush=True)
