"""Compare rigid-bond derivatives and weights with a SHELXL first cycle."""
from pathlib import Path
import json
from pathlib import Path
import re
import numpy as np
import probe_dfix_weights as p
from cctbx.array_family import flex
from cctbx import adptbx

text = p.micro().replace("11 0.031000 0.039000 =\n 0.041000 0.004000 0.001000 0.001000", "11 0.110000 0.015000 =\n 0.080000 0.012000 0.005000 0.018000")
text = text.replace('90 90 90', '90 110 90', 1)
hkl = p.data(text, dmin=1.1)
r, eq = p.state(text, hkl)
text = p.base.scenarios.with_osf(text, np.sqrt(eq['k']))
k0 = float(re.search(r'^FVAR\s+(\S+)', text, re.M)[1]) ** 2
r, eq = p.state(text, hkl, k0)
xs = r.model.xray_structure
pm = xs.parameter_map()
cell = xs.unit_cell()
orth = np.array(cell.orthogonalization_matrix()).reshape(3, 3)
sc = xs.scatterers()
indices = (1, 2)
pos = np.array([sc[i].site for i in indices])
u = [np.array(sc[i].u_star) for i in indices]
def val(x, us):
    v = orth @ (x[0] - x[1]); e = v / np.linalg.norm(v)
    mats = []
    for value in us:
        a,b,c,d,e1,f = adptbx.u_star_as_u_cart(cell, tuple(value))
        mats.append(np.array([[a,d,e1],[d,b,f],[e1,f,c]]))
    return float(e @ (mats[0]-mats[1]) @ e)
full = np.zeros(pm.n_parameters)
h = 1e-7
for i in range(2):
    for j in range(3):
        x1 = pos.copy(); x2 = pos.copy(); x1[i,j] += h; x2[i,j] -= h
        full[pm[indices[i]].site+j] = (val(x1,u)-val(x2,u))/(2*h)
    for j in range(6):
        u1 = [a.copy() for a in u]; u2 = [a.copy() for a in u]
        u1[i][j] += h; u2[i][j] -= h
        full[pm[indices[i]].u_aniso+j] = (val(pos,u1)-val(pos,u2))/(2*h)
jac = r.reparametrisation.jacobian_transpose_matching_grad_fc()
row = np.r_[0, (jac * flex.double(full)).as_numpy_array()]
no_pos = full.copy()
for i in range(2): no_pos[pm[indices[i]].site:pm[indices[i]].site+3] = 0
row_no_pos = np.r_[0, (jac * flex.double(no_pos)).as_numpy_array()]
value = val(pos,u)
M0 = orth @ np.diag(cell.reciprocal().parameters()[:3])
t = np.sqrt(1 / np.mean(np.array(cell.parameters()[:3]) * np.array(cell.reciprocal().parameters()[:3])))
L = M0.T @ np.diag([t,t,1])
e = orth @ (pos[0]-pos[1]); e /= np.linalg.norm(e)
M = orth @ np.diag(cell.reciprocal().parameters()[:3])
ratio = np.dot(L @ e, L @ e) / np.dot(M.T @ e, M.T @ e)
def measured_value(us):
    w = L @ e
    matrices = []
    for value in us:
        a,b,c,d,f,g = adptbx.u_star_as_u_cif(cell, tuple(value))
        matrices.append(np.array([[a,d,f],[d,b,g],[f,g,c]]))
    return float(w @ (matrices[0] - matrices[1]) @ w)
full_measured = np.zeros(pm.n_parameters)
for i in range(2):
    for j in range(6):
        u1 = [a.copy() for a in u]; u2 = [a.copy() for a in u]
        u1[i][j] += h; u2[i][j] -= h
        full_measured[pm[indices[i]].u_aniso+j] = (measured_value(u1)-measured_value(u2))/(2*h)
row_measured = np.r_[0, (jac * flex.double(full_measured)).as_numpy_array()]
for i in range(2):
    for j in range(3):
        x1 = pos.copy(); x2 = pos.copy(); x1[i,j] += h; x2[i,j] -= h
        def at(x):
            v = orth @ (x[0]-x[1]); v /= np.linalg.norm(v); w = L @ v
            mats = []
            for z in u:
                a,b,c,d,f,g = adptbx.u_star_as_u_cif(cell, tuple(z)); mats.append(np.array([[a,d,f],[d,b,g],[f,g,c]]))
            return float(w @ (mats[0]-mats[1]) @ w)
        full_measured[pm[indices[i]].site+j] = (at(x1)-at(x2))/(2*h)
row_measured_full = np.r_[0, (jac * flex.double(full_measured)).as_numpy_array()]
current = p.shelxl.edited(text, ls_cycles=1, add=['MORE 3', 'DAMP .7 1000000', 'DELU .001 C2 C3'])
summary,lst = p.observe(type('Args', (), {'output':Path('out/delu/mono-weights'), 'reuse':False})(), 'centric', current, hkl)
printed = p.base.printed_shifts(lst)
initial = p.base.initial_values(r,np.sqrt(k0))
results = {}
for name, design, factor in [('full',row,eq['Q']/eq['n']),('no_position',row_no_pos,eq['Q']/eq['n']),('unit',row_no_pos,1.),('scaled',row_no_pos*ratio,eq['Q']/eq['n']),('measured',row_measured,eq['Q']/eq['n']),('measured_full',row_measured_full,eq['Q']/eq['n'])]:
    step,_ = p.restrained(eq,[(design,-(measured_value(u) if name.startswith('measured') else value * (ratio if name == 'scaled' else 1)),.001)],factor)
    results[name] = p.value_errors(r,.75*step,printed,initial)
print(json.dumps({'measured_value':measured_value(u), 'ratio':ratio, 'value':value, 'Q':eq['Q'], 'n':eq['n'], 'summary':summary, 'results':results}, indent=2))
