"""Evaluate post-refinement fits without TWIN, EXTI, or SWAT corrections."""
from pathlib import Path
import sys
import numpy as np
from cctbx import miller
from cctbx.array_family import flex
from takanawa import job
from takanawa.shelx import insfile

p = Path(sys.argv[1] if len(sys.argv) > 1 else 'out/absolute/noncentric/x.ins')
parsed = insfile.read(p.read_text(encoding="latin-1"))
after = {id(record) for record in parsed.after_hklf}
if any(record.keyword in {"EXTI", "SWAT", "TWIN"} and id(record) not in after
       for record in parsed.records):
    raise SystemExit("probe requires an input without EXTI, SWAT, or TWIN")
r = job.refine_files(p)
ls = r.refinement.ls
fo = ls.observations.fo_sq
xs = r.refinement.model.xray_structure
inv = flex.miller_index([tuple(-v for v in h) for h in fo.indices()])
fc_inv = miller.set(xs.crystal_symmetry(), inv, anomalous_flag=True).structure_factors_from_scatterers(xs, algorithm='direct').f_calc().norm().data()
y = np.asarray(fo.data()); sigma = np.asarray(fo.sigmas())
f = np.asarray(ls.fc_sq.data()); g = np.asarray(fc_inv); k = ls.scale_factor()
d = k * (g - f); residual = y - k * f
nf = len(y) - fo.n_bijvoet_pairs() if fo.anomalous_flag() else len(y)
pcount = r.refinement.n_parameters
print('scale, n, n_f, p', k, len(y), nf, pcount)
for label, w in [('shelx', np.asarray(ls.weights)), ('sigma', 1 / sigma**2), ('uniform', np.ones(len(y)))]:
    x = np.sum(w*d*residual)/np.sum(w*d*d)
    su = np.sqrt(1/np.sum(w*d*d))
    print(label, x, su, 'su_scaled', su * np.sqrt(np.sum(w*(residual-x*d)**2)/(len(y)-1)))
w = np.asarray(ls.weights)
x = np.sum(w*d*residual)/np.sum(w*d*d)
print('classical residual su n_f-p', np.sqrt(np.sum(w*(residual-x*d)**2) / (nf-pcount) / np.sum(w*d*d)))
print('classical unshifted su n_f-p', np.sqrt(np.sum(w*residual**2) / (nf-pcount) / np.sum(w*d*d)))
