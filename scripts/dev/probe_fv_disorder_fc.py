"""Test the SHELXL final Fc against signed and zero-clipped occupancies."""
from pathlib import Path
import re
import numpy as np
import probe_i28_scale as base
from takanawa.dev import fcf_check
root=Path(str(Path.home()) + '/claude/takanawa/.claude/worktrees/sump/out/sump/candidates/shelxl/2023204_control')
res=(root/'t.res').read_text(encoding='latin-1')
res=re.sub(r'^(FVAR\s+\S+)\s+\S+',r'\1 .8',res,count=1,flags=re.M)
r=base.refinement(res,(root/'t.hkl').read_text(encoding='latin-1'))
xs=r.model.xray_structure
sc=xs.scatterers()
labels=[s.label.upper() for s in sc]
a,b=labels.index('C6'),labels.index('ZQ1')
sc[a].occupancy=1.04826
rows=fcf_check.read((root/'t.fcf').read_text(encoding='latin-1')).rows
fcalc={row.hkl:row.values['fc'] for row in rows}
for occ in (0.,1.-1.04826):
    sc[a].occupancy=1.04826
    sc[b].occupancy=occ
    vals=r.fo_sq.structure_factors_from_scatterers(xs,algorithm='direct').f_calc().as_intensity_array().data().as_numpy_array()
    indices=r.fo_sq.indices()
    pairs=[(np.sqrt(v),fcalc[h]) for h,v in zip(indices,vals) if h in fcalc]
    x,y=np.array(pairs).T
    scale=float(x@y/(x@x))
    print(occ, 'n',len(x),'scale',scale,'rms',float(np.sqrt(np.mean((scale*x-y)**2))), 'max',float(np.max(abs(scale*x-y))),flush=True)
# Differentiate the clipped final Fc with two candidate Jacobian columns.
sc[a].occupancy=1.04826
sc[b].occupancy=0.
def intensity(oa,ob):
    sc[a].occupancy=oa
    sc[b].occupancy=ob
    return r.fo_sq.structure_factors_from_scatterers(xs,algorithm='direct').f_calc().as_intensity_array().data().as_numpy_array().copy()
y=intensity(1.04826,0.)
o=r.fo_sq.data().as_numpy_array()
sig=r.fo_sq.sigmas().as_numpy_array()
k=float(re.search(r'^FVAR\s+(\S+)', (root/'t.res').read_text(encoding='latin-1'),re.M)[1])**2
for _ in range(20):
    pp=(np.maximum(o,0)+2*k*y)/3
    w=1/(sig**2+(r.a*pp)**2+r.b*k*pp)
    k=float(np.sum(w*o*y)/np.sum(w*y*y))
eps=1e-5
for name,sgn in [('active_complement',-1),('clipped_derivative',0)]:
    d=(intensity(1.04826+eps,sgn*eps)-intensity(1.04826-eps,-sgn*eps))/(2*eps)
    grad=float(np.sum(w*(o-k*y)*k*d))
    curvature=float(np.sum(w*(k*d)**2))
    print(name,'gradient',grad,'diagonal_step',grad/curvature,flush=True)
