"""Compare the fitted frame to first-cycle esds for 20 directions."""
from pathlib import Path
import re
import sys
import numpy as np
import probe_dfix_weights as p
import probe_restraint_weight_rule as survey
from cctbx.array_family import flex
from takanawa import restraints
from takanawa.dev import shelxl
from takanawa.shelx import insfile, restraints as source

root = Path('out/rigu/precision')
v = np.array([1., 1.6086921633589801, 1.782603744632028])
indices = (0,4,9,13,19) if '--scale' in sys.argv else range(20)
for i in indices:
    old = root / (f'scale{i:02}' if '--scale' in sys.argv else f'case{i:02}')
    text = (old / 't.ins').read_text(encoding='latin-1')
    hkl = (old / 't.hkl').read_text(encoding='latin-1')
    tag = f'{"scale_esd" if "--scale" in sys.argv else "esd"}{i:02}'
    survey.survey.run_one(root, tag, shelxl.edited(text, ls_cycles=1), hkl, reuse=True)
    text = (root / tag / 't.ins').read_text(encoding='latin-1')
    r, eq = p.state(text, hkl, float(re.search(r'^FVAR\s+(\S+)', text, re.M)[1]) ** 2)
    xs = r.model.xray_structure
    ins = insfile.read(text)
    refs = source.Resolver(ins).resolve(next(i for i in source.read_instructions(ins) if i.keyword == 'RIGU'))[0].atoms
    sites = np.array(xs.sites_cart()); delta = sites[1] - sites[0]
    d = np.linalg.norm(delta); z = delta/d
    x = np.cross(z,v); x /= np.linalg.norm(x); y = np.cross(x,z)
    jac = r.reparametrisation.jacobian_transpose_matching_grad_fc()
    rows = []
    for axis in (z, x, y):
        coeff = (restraints.adp_u_star_coefficients(xs.unit_cell(), axis+z)
                 - restraints.adp_u_star_coefficients(xs.unit_cell(), axis-z))/4
        value, full = restraints.adp_pair_value_and_gradient(xs, refs, coeff)
        rows.append((np.r_[0., (jac * flex.double(full)).as_numpy_array()], -value))
    factor = d*np.sqrt(1+1.6/.16)
    sigmas = .004*factor**np.arange(1,4)
    _, inverse = p.restrained(eq, [(row, delta, sigma) for (row,delta),sigma in zip(rows,sigmas)], eq['Q']/eq['n'])
    printed = p.base.printed_shifts((root/tag/'t.lst').read_text(encoding='latin-1'))
    errors = p.su_errors(r, inverse, eq['Q']/(eq['nf']-eq['p']), printed)
    differences = {k:abs((v-1)*printed[k.upper()][1]) for k,v in errors['ratios'].items()}
    print(tag, {k:errors[k] for k in ('n','median_ratio','max_relative_error')},
          'max_abs', max(differences.values()),
          'outside_rounding', sum(v > .000005 for v in differences.values()),
          'largest', sorted(differences.items(), key=lambda item: -item[1])[:3], flush=True)
