"""Compare actual smtbx design columns with atom and EXTI finite differences."""
import json
from pathlib import Path
import numpy as np
import probe_blas3_design as probe
import probe_blas3_features as features
from cctbx import xray
from cctbx.array_family import flex
from scitbx import sparse
from smtbx.structure_factors import direct

r = probe.load(Path('tests/data/cod/2243994.cif'))
r.reparametrisation.linearise()
r.reparametrisation.store()
fo = r.fo_sq.select(flex.size_t(range(32)))
j = r.reparametrisation.jacobian_transpose_matching_grad_fc()
scatterers = r.model.xray_structure.scatterers()
atom = scatterers[0]
cell, wavelength = r.model.xray_structure.unit_cell(), r.model.wavelength
exti = xray.shelx_extinction_correction(cell, wavelength, .1)
exti.grad = True
exti.grad_index = j.n_rows
jt = sparse.matrix(j.n_rows + 1, j.n_cols)
dense = probe.np_array(j.as_dense_matrix())
for row, col in zip(*np.nonzero(dense)):
    jt[int(row), int(col)] = float(dense[row, col])
actual, corrected = features.build(r, fo.as_xray_observations(), jt, exti)
raw, intensities = features.build(r, fo.as_xray_observations())
factors = np.array([(lambda m: (m+m**3)/2)(exti.compute(h, i, False)[0]) for h, i in zip(fo.indices(), intensities)])

def values():
    linear = direct.f_calc_modulus_squared(r.model.xray_structure)
    result = []
    for h in fo.indices():
        linear.linearise(h)
        intensity = linear.observable
        result.append(intensity * exti.compute(h, intensity, False)[0])
    return np.array(result)

def finite(attribute, step):
    original = getattr(atom, attribute)
    if attribute in ('site', 'u_star'):
        modified = list(original); modified[0] += step; setattr(atom, attribute, modified); scatterers[0] = atom
        plus = values()
        modified[0] -= 2*step; setattr(atom, attribute, modified); scatterers[0] = atom
        minus = values()
    else:
        setattr(atom, attribute, original + step); scatterers[0] = atom; plus = values()
        setattr(atom, attribute, original - step); scatterers[0] = atom; minus = values()
    setattr(atom, attribute, original); scatterers[0] = atom
    return (plus-minus)/(2*step)

results = {}
for attribute, step in [('site', 1e-6), ('u_star', 1e-8)]:
    numeric = finite(attribute, step)
    predicted = raw * factors[:, None]
    errors = np.linalg.norm(predicted-numeric[:, None], axis=0) / np.linalg.norm(numeric)
    column = int(np.argmin(errors))
    results[attribute] = dict(column=column, relative_l2=float(errors[column]), finite_first=float(numeric[0]), predicted_first=float(predicted[0,column]))
    assert errors[column] < 1e-6
exti.value = .1 + 1e-6; plus = values()
exti.value = .1 - 1e-6; minus = values()
exti.value = .1
numeric = (plus-minus)/2e-6
results['exti'] = dict(relative_l2=float(np.linalg.norm(actual[:,-1]-numeric)/np.linalg.norm(numeric)), finite_first=float(numeric[0]), predicted_first=float(actual[0,-1]))
results['smtbx_atomic_vs_raw_max'] = float(np.max(np.abs(actual[:,:-1]-raw)))
assert results['exti']['relative_l2'] < 1e-6
print(json.dumps(results, indent=2))
