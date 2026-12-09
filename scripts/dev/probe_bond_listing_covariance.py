"""Inspect cctbx geometry uncertainties for a refinement."""
from pathlib import Path
import math
from cctbx import covariance, geometry, sgtbx
from cctbx.array_family import flex
from takanawa import job

p = Path('out/bond-listing/refined/t.ins')
r = job.refine_files(p, n_cycles=8)
ref = r.refinement
xs = ref.model.xray_structure
ref.build_covariance()
jac = ref.reparametrisation.jacobian_transpose_matching_grad_fc()
cov = ref.ls.covariance_matrix(jacobian_transpose=jac) * ref.su_scale()**2
pm = xs.parameter_map()
uc = xs.unit_cell()
cart = covariance.orthogonalize_covariance_matrix(cov, uc, pm)
cell = flex.double(flex.grid(6, 6), 0)
for i, su in enumerate(ref.model.ins.cell_su or (0,)*6):
    cell[i, i] = su**2
cell = cell.matrix_symmetric_as_packed_u()
for i,j in ((0,1),(1,2)):
    xyz = [xs.sites_cart()[i], xs.sites_cart()[j]]
    obj = geometry.distance(xyz)
    sub = covariance.extract_covariance_matrix_for_sites(flex.size_t([i,j]), cart, pm)
    print(i,j,obj.distance_model, math.sqrt(obj.variance(sub, cell, uc, sgtbx.rt_mx())))
