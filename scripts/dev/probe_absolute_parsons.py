"""Compare quotient weighting hypotheses with saved synthetic outputs."""
from pathlib import Path
import sys
import numpy as np
from takanawa import job

p = Path(sys.argv[1])
r = job.refine_files(p)
ls = r.refinement.ls
fo = ls.observations.fo_sq
_, matches = fo.match_bijvoet_mates()
i, j = np.asarray(matches.pairs(), dtype=int).T
y, sig = np.asarray(fo.data()), np.asarray(fo.sigmas())
f = np.asarray(ls.fc_sq.data()) * ls.scale_factor()
a, b = y[i], y[j]
s, t = sig[i], sig[j]
q = (a-b)/(a+b)
model = (f[i]-f[j])/(f[i]+f[j])
observed_var = 4*(b*b*s*s+a*a*t*t)/(a+b)**4
model_var = 4*(f[j]**2*s*s+f[i]**2*t*t)/(f[i]+f[j])**4
mask = (a > 3*s) & (b > 3*t)
print('pairs, 3sigma', len(i), np.count_nonzero(mask))
for name, var in [('observed', observed_var), ('model', model_var)]:
    w = 1/var[mask]; u=q[mask]; v=model[mask]
    slope = np.sum(w*u*v)/np.sum(w*v*v)
    su = .5/np.sqrt(np.sum(w*v*v))
    residual = (u-slope*v)*np.sqrt(w)
    print(name, 'x', (1-slope)/2, 'su', su, 'scaled', su*np.sqrt(np.sum(residual**2)/(len(u)-1)))
w = 1/observed_var
slope = np.sum(w[mask]*q[mask]*model[mask])/np.sum(w[mask]*model[mask]**2)
selected = mask & (abs(q-slope*model) < 3*np.sqrt(observed_var))
print('3sigma quotient residual selected', int(np.count_nonzero(selected)))
