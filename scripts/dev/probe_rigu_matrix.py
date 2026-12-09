"""Compare candidate RIGU normal-matrix weights with first-cycle esds."""
from pathlib import Path
import re
import numpy as np
import probe_dfix_weights as p
from takanawa import restraints
from takanawa.shelx import insfile, restraints as source
from cctbx.array_family import flex

directory = Path('out/rigu/initial/default_1')
text = (directory / 't.ins').read_text(encoding='latin-1')
hkl = (directory / 't.hkl').read_text(encoding='latin-1')
k0 = float(re.search(r'^FVAR\s+(\S+)', text, re.M)[1]) ** 2
r, eq = p.state(text, hkl, k0)
xs = r.model.xray_structure
ins = insfile.read(text)
refs = source.Resolver(ins).resolve(next(i for i in source.read_instructions(ins) if i.keyword == 'RIGU'))[0].atoms
z = np.array([1., 0., 0.])
v = np.array([1., (.3489/.1957)*(.268/.297), .3489/.1957])
x = np.cross(z, v); x /= np.linalg.norm(x)
y = np.cross(x, z)
jac = r.reparametrisation.jacobian_transpose_matching_grad_fc()
def coeff(a, b):
    return (restraints.adp_u_star_coefficients(xs.unit_cell(), a+b)
            - restraints.adp_u_star_coefficients(xs.unit_cell(), a-b)) / 4
rows = []
for a in (z, x, y):
    value, full = restraints.adp_pair_value_and_gradient(xs, refs, coeff(a, z))
    rows.append((np.r_[0., (jac * flex.double(full)).as_numpy_array()], -value))
lst = (directory / 't.lst').read_text(encoding='latin-1')
printed = p.base.printed_shifts(lst)
factor = 1.45 * np.sqrt(1 + (.24+.22)/.16)
sigmas = .004 * factor ** np.arange(1, 4)
for name, values in [('successive', sigmas), ('same_first', np.repeat(sigmas[0], 3)),
                     ('same_second', np.repeat(sigmas[1], 3)), ('same_third', np.repeat(sigmas[2], 3)),
                     ('input', np.repeat(.004, 3))]:
    inputs = [(row, delta, sigma) for (row, delta), sigma in zip(rows, values)]
    _, inverse = p.restrained(eq, inputs, eq['Q']/eq['n'])
    R = sum((delta/sigma)**2 for (_, delta), sigma in zip(rows, values))
    for scale_name, scale in [('restrained', (eq['Q'] + eq['Q']/eq['n']*R)/(eq['nf']+3-eq['p'])),
                              ('data', eq['Q']/(eq['nf']-eq['p']))]:
        result = p.su_errors(r, inverse, scale, printed)
        print(name, scale_name, {k: result[k] for k in ('n', 'median_ratio', 'max_relative_error')}, flush=True)
