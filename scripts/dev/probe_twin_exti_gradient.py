from pathlib import Path
import sys
import numpy as np
from cctbx.array_family import flex
from takanawa import job
from takanawa.normal_eqns import extinction_gradient

p = Path(sys.argv[1] if len(sys.argv) > 1 else 'out/twin/exti-experiment/adjusted/shelxl/cmp.ins')
r = job.refine_files(p, n_cycles=1, experimental_twin=True).refinement
rp = r.reparametrisation
rp.linearise()
rp.store()
jac = rp.jacobian_transpose_matching_grad_fc()
lin = r.ls.one_h_linearisation
components = r.twin_components
maximum = 0.0
for h in list(r.fo_sq.indices())[:5]:
    lin.linearise(h)
    identity = lin.observable
    raw = (1 - sum(c.value for c in components)) * identity
    gradient = (1 - sum(c.value for c in components)) * (jac * lin.grad_observable)
    for c in components:
        law = c.twin_law.num()
        mate = tuple(sum(h[i] * law[3*i+j] for i in range(3)) for j in range(3))
        lin.linearise(mate)
        raw += c.value * lin.observable
        gradient += c.value * (jac * lin.grad_observable)
        gradient[c.grad_index] += lin.observable - identity
    analytic = extinction_gradient(r.extinction, h, raw, gradient).as_numpy_array().copy()
    def value():
        rp.linearise()
        rp.store()
        lin.linearise(h)
        mixed = (1 - sum(c.value for c in components)) * lin.observable
        for c in components:
            law = c.twin_law.num()
            lin.linearise(tuple(sum(h[i] * law[3*i+j] for i in range(3)) for j in range(3)))
            mixed += c.value * lin.observable
        return mixed * r.extinction.compute(h, mixed, False)[0]
    for k in range(rp.n_independents):
        step = np.zeros(rp.n_independents)
        step[k] = 1e-7
        vals = []
        for multiplier in (1, -2, 1):
            rp.apply_shifts(flex.double(step * multiplier))
            vals.append(value())
        numeric = (vals[0] - vals[1]) / 2e-7
        maximum = max(maximum, abs(numeric - analytic[k]) / max(1, abs(numeric), abs(analytic[k])))
print('maximum scaled derivative error', maximum)
