"""Exercise the internal inversion twin refinement before enabling input."""
from probe_twin_synth import case
import probe_i28_scale as base
from cctbx import sgtbx, xray
from takanawa.refine import Refinement

ins, hkl = case(79, .3)
plain = base.refinement(ins.replace('TWIN\nBASF 0.2\n', ''), hkl)
component = xray.twin_component(sgtbx.rot_mx((-1,0,0,0,-1,0,0,0,-1)), .2, True)
r = Refinement(plain.model, plain.fo_sq, may_parallelise=False, twin_components=(component,))
r.evaluate()
r.run(40)
r.evaluate()
print('fraction', component.value, 'cycles', len(r.cycles))
r.ls.build_up()

print('su', r.ls.covariance_matrix().matrix_packed_u_diagonal()[component.grad_index] ** .5 * r.su_scale())
print('stats', r.evaluate())
