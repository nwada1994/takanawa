"""Inspect classical fit candidates with EXTI, SWAT, and a two-domain twin."""
from pathlib import Path
import sys
import numpy as np
from cctbx import miller
from cctbx.array_family import flex
from takanawa import job, swat
from takanawa.absolute_structure import classical_fit

path = Path(sys.argv[1])
r = job.refine_files(path, experimental_twin='twin' in str(path) or 'a_eq_b' in str(path))
t = r.refinement
ls = t.ls
fo = ls.observations.fo_sq
xs = t.model.xray_structure
indices = [tuple(int(v) for v in h) for h in fo.indices()]

def calc(indices):
    return np.asarray(miller.set(xs.crystal_symmetry(), flex.miller_index(indices), anomalous_flag=True).structure_factors_from_scatterers(xs, algorithm='direct').f_calc().norm().data())

opp = [tuple(-v for v in h) for h in indices]
raw = calc(indices)
inv = calc(opp)
f = np.asarray(ls.fc_sq.data())
if t.extinction is not None:
    st = np.asarray([xs.unit_cell().sin_two_theta(h, t.model.wavelength) for h in indices])
    q = t.extinction.value * t.model.wavelength**3/(1000*st)
    candidates = {'endpoint': inv/np.sqrt(1+q*inv), 'tangent': f+(inv-raw)/(1+q*raw)**1.5}
elif t.swat is not None:
    s2 = swat.s_squared(xs.unit_cell(), fo.indices(), clamp=True)
    m = swat.multipliers(s2, *t.swat.values)[0]**2
    candidates = {'both_corrected': inv*m}
elif t.twin_components:
    component = t.twin_components[0]
    mat = np.asarray(component.twin_law.num()).reshape(3,3)
    transformed = [tuple(int(v) for v in np.asarray(h) @ mat) for h in opp]
    fraction = component.value
    candidates = {'all_domains_inverted': (1-fraction)*inv+fraction*calc(transformed)}
else:
    raise ValueError('expected correction or twin')
for name, g in candidates.items():
    ans = classical_fit(fo.data(), f, g, ls.weights, ls.scale_factor(),
                        fo.size()-fo.n_bijvoet_pairs(), t.n_parameters)
    print(name, ans)
if t.swat is not None and t.k_res is not None:
    w = swat.weights(fo.data(), fo.sigmas(), f, t.k_res, t.a, t.b)
    onepass = np.sum(w*np.asarray(fo.data())*f)/np.sum(w*f*f)
    for name, scale in [('input_osf', t.k_res), ('onepass', onepass)]:
        print(name, classical_fit(fo.data(), f, candidates['both_corrected'], w, scale,
                                  fo.size()-fo.n_bijvoet_pairs(), t.n_parameters))
