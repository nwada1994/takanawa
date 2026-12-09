import sys
sys.path.insert(0, 'scripts/dev')
from probe_twin_synth import case
import probe_i28_scale as base
from cctbx import xray,sgtbx
from cctbx.array_family import flex
from smtbx.refinement import constraints,least_squares
ins,hkl=case(79,.3)
r=base.refinement(ins.replace('TWIN\nBASF 0.2\n',''),hkl)
c=xray.twin_component(sgtbx.rot_mx((-1,0,0,0,-1,0,0,0,-1)),.2,True)
rp=constraints.reparametrisation(r.model.xray_structure,r.constraints,r.connectivity,twin_fractions=(c,))
obs=r.fo_sq.as_xray_observations(twin_components=(c,))
ls=least_squares.crystallographic_ls_class()(obs,rp,may_parallelise=False)
ls.build_up(objective_only=True)
print('reflections',r.fo_sq.size(),'anomalous',r.fo_sq.anomalous_flag(),'parameters',ls.n_parameters,'fraction_index',c.grad_index)
j=rp.jacobian_transpose_matching_grad_fc(); lin=ls.one_h_linearisation
for index in range(3):
 h=r.fo_sq.indices()[index]; lin.linearise(h); v=lin.observable; g=j*lin.grad_observable
 lin.linearise(tuple(-x for x in h)); v2=lin.observable; g2=j*lin.grad_observable
 print(h, float(ls.fc_sq.data()[index]),(1-c.value)*v+c.value*v2,'basf gradient',v2-v)

# Check every independent column against a central difference of the mixed intensity.
import numpy as np
h = r.fo_sq.indices()[0]
def mixed():
    rp.linearise()
    rp.store()
    lin.linearise(h)
    v = lin.observable
    lin.linearise(tuple(-x for x in h))
    return (1-c.value)*v+c.value*lin.observable
rp.linearise()
rp.store()
lin.linearise(h)
v=lin.observable
g=(j*lin.grad_observable).as_numpy_array().copy()
lin.linearise(tuple(-x for x in h))
v2=lin.observable
g2=(j*lin.grad_observable).as_numpy_array().copy()
g=(1-c.value)*g+c.value*g2
g[c.grad_index]+=v2-v
errors=[]
for k in range(len(g)):
    shift=np.zeros(len(g)); shift[k]=1e-7
    vals=[]
    for multiplier in (1,-2,1):
        rp.apply_shifts(flex.double(multiplier*shift))
        vals.append(mixed())
    numerical=(vals[0]-vals[1])/2e-7
    errors.append(abs(numerical-g[k])/max(1,abs(numerical),abs(g[k])))
print('maximum relative/absolute scaled gradient error',max(errors))

# Compare the BLAS-3 rows with smtbx's native full normal equations.
from takanawa.normal_eqns import data_normal_equations
for _ in range(30):
    ls.build_up(objective_only=True)
ls.build_up(objective_only=False)
print('native scale',ls.scale_factor(), 'sum',ls.sum_w_yo_sq())
normal_native = np.asarray(ls.normal_matrix_packed_u()).copy()
rhs_native = np.asarray(ls.opposite_of_gradient()).copy()
ls.build_up(objective_only=True)
print('objective scale',ls.scale_factor(), 'sum',ls.sum_w_yo_sq())
normal, rhs = data_normal_equations(ls)
print('normal max absolute difference', np.max(np.abs(np.asarray(normal)-normal_native)))
print('rhs max absolute difference', np.max(np.abs(np.asarray(rhs)-rhs_native)))
print('normal max native', np.max(np.abs(normal_native)), 'rhs max native', np.max(np.abs(rhs_native)))
print('max index', np.argmax(np.abs(np.asarray(normal)-normal_native)))
