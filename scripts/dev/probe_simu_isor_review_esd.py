"""First-cycle esds for two restraint sigmas in skew and mixed cells."""
from pathlib import Path
import re
import numpy as np
from cctbx import adptbx
from cctbx.array_family import flex
import probe_dfix_weights as p

out = Path('out/simu-isor/review-esd')
for angles, mixed in [('75 105 80', False), ('75 105 80', True), ('90 110 90', True)]:
    text = p.micro().replace('90 90 90', angles, 1)
    if mixed:
        lines = text.splitlines()
        i = next(i for i, line in enumerate(lines) if line.startswith('C2 1 '))
        lines[i] = ' '.join(lines[i].split()[:6] + ['.035'])
        del lines[i + 1]
        text = '\n'.join(lines) + '\n'
    hkl = p.data(text, dmin=1.1)
    _, eq = p.state(text, hkl)
    text = p.base.scenarios.with_osf(text, np.sqrt(eq['k']))
    k0 = float(re.search(r'^FVAR\s+(\S+)', text, re.M)[1]) ** 2
    r, eq = p.state(text, hkl, k0)
    xs = r.model.xray_structure
    cell, pm = xs.unit_cell(), xs.parameter_map()
    jac = r.reparametrisation.jacobian_transpose_matching_grad_fc()
    tag = ('tri' if angles.startswith('75') else 'mono') + ('_mixed' if mixed else '_aniso')
    for sigma in (.001, .002):
        command = f'SIMU {sigma} {sigma} 2 C1 C2'
        isor = 'ISOR .005 .01 C1'
        _, lst = p.observe(type('Args', (), {'output': out, 'reuse': False})(), f'{tag}_{sigma}', p.shelxl.edited(text, ls_cycles=1, add=['MORE 3', command, isor]), hkl)
        printed = p.base.printed_shifts(lst)
        for kind, convert in [('cif', adptbx.u_star_as_u_cif), ('cart', adptbx.u_star_as_u_cart)]:
            mat = np.array([convert(cell, tuple(v)) for v in np.eye(6)]).T
            iso = np.array(convert(cell, adptbx.u_iso_as_u_star(cell, 1.)))
            rows = []
            for coeff, iso_coeff in zip(mat, iso):
                full = np.zeros(pm.n_parameters)
                full[pm[0].u_aniso:pm[0].u_aniso+6] = coeff
                if mixed:
                    full[pm[1].u_iso] = -iso_coeff
                else:
                    full[pm[1].u_aniso:pm[1].u_aniso+6] = -coeff
                rows.append((np.r_[0, (jac * flex.double(full)).as_numpy_array()], 0, sigma))
            ueq = np.array([adptbx.u_star_as_u_iso(cell, tuple(v)) for v in np.eye(6)])
            cif = np.array([adptbx.u_star_as_u_cif(cell, tuple(v)) for v in np.eye(6)]).T
            iso_cif = np.array(adptbx.u_star_as_u_cif(cell, adptbx.u_iso_as_u_star(cell, 1.)))
            for coeff in cif - np.outer(iso_cif, ueq):
                full = np.zeros(pm.n_parameters)
                full[pm[0].u_aniso:pm[0].u_aniso+6] = coeff
                rows.append((np.r_[0, (jac * flex.double(full)).as_numpy_array()], 0, .01))
            _, inv = p.restrained(eq, rows, eq['Q']/eq['n'])
            names = list(p.base.displayed_step(r, np.zeros(len(inv))))
            cols = [p.base.displayed_step(r, b) for b in np.eye(len(inv))]
            mapping = np.array([[c[k] for c in cols] for k in names])
            predicted = np.sqrt(np.maximum(np.einsum('ij,jk,ik->i', mapping, inv, mapping) * eq['Q']/(eq['n']-eq['p']), 0))
            diff = [abs(s-printed[k.upper()][1]) for k, s in zip(names, predicted) if k.upper() in printed and k != 'OSF']
            print(tag, sigma, kind, 'n', len(diff), 'outside', sum(d > .0000051 for d in diff), 'max', max(diff), flush=True)
