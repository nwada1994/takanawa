"""A prototype of the rule found for EXYZ without EADP (step 29, R31), NOT part of takanawa.

    MODE=none|simple|joint PYTHONPATH=src env/bin/python scripts/dev/proto_exyz_frozen_u.py SRC NAME...

SRC holds one directory per case with takanawa/t.ins, takanawa/t.hkl and the shelxl output of the same
input in shelxl/t.{ins,hkl,lst,res} (out/exyz29/ or out/silent-input-audit-3/).  For each NAME the
section 2 comparison (takanawa.dev.compare) of the prototype against that stored shelxl output is
printed (number of rows outside the criteria and the first ones); shelxl is not run.  Results go to
out/exyz29/cmp_<MODE>/.

MODE none:   takanawa as it is (the U of the later atom of an EXYZ group is refined).
MODE simple: the shift of the U of every atom after the first one of an EXYZ group (that is not in
             the EADP group of the first atom) is set to 0 before it is applied; the scale is solved
             apart as always.  A few lines; section 2 fails on the statistics and the su.
MODE joint:  the same, with the overall scale K as a parameter of the least-squares step like
             shelxl's OSF (a dense (theta, K) Gauss-Newton step from the sums of the data normal
             equations, with the restraint rows of the build added), K carried from cycle to cycle
             instead of solved apart; statistics as at L.S. 0 with the osf of the input
             (Refinement.statistics_at_osf), su from the inverse of that joint matrix of the last cycle.
Both prototypes monkeypatch takanawa.refine and takanawa.dev.compare in this process only.
docs/findings/exyz-without-eadp.md has the results.
"""
import sys, os, io, shutil, re, json, math
from pathlib import Path
import numpy as np
from cctbx.array_family import flex
from takanawa import job, refine, normal_eqns
from takanawa.shelx import insfile
from takanawa.dev import compare

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts/dev")); sys.path.insert(0, str(ROOT / "tests/shelxl"))
import probe_silent_input_3 as p3

DEBUG = bool(os.environ.get("DEBUG"))

BLOCK = 2048

def sums(ls):
    jac = ls.reparametrisation.jacobian_transpose_matching_grad_fc()
    indices = ls.observations.fo_sq.indices()
    fo = ls.observations.fo_sq.data().as_numpy_array()
    fc = ls.fc_sq.data().as_numpy_array()
    w = ls.weights.as_numpy_array()
    n = jac.n_rows
    normal = np.zeros((n, n))
    yo_grad = flex.double(n, 0); yc_grad = flex.double(n, 0)
    yc2 = yoyc = 0.0
    lin = ls.one_h_linearisation
    for start in range(0, len(indices), BLOCK):
        end = min(start + BLOCK, len(indices))
        design = np.empty((end - start, n))
        for row, index in enumerate(range(start, end)):
            lin.linearise(indices[index])
            grad = jac * lin.grad_observable
            design[row] = grad.as_numpy_array()
            ww, o, c = float(w[index]), float(fo[index]), float(fc[index])
            yo_grad += grad * (ww * o); yc_grad += grad * (ww * c)
            yc2 += ww * c * c; yoyc += ww * o * c
        sw = np.sqrt(w[start:end]); design *= sw[:, None]
        normal += design.T @ design
    return normal, yo_grad.as_numpy_array(), yc_grad.as_numpy_array(), yc2, yoyc

def frozen_indices(self):
    ins = self.model.ins
    frozen = set(); eadp_of = {}
    for g in ins.shared_u:
        for i in g: eadp_of[i] = g[0]
    for g in ins.shared_sites:
        for i in g[1:]:
            if eadp_of.get(i, i) != eadp_of.get(g[0], g[0]): frozen.add(i)
    if not frozen: return []
    owner, dense = self._independent_jacobian()
    out = []
    for k in range(dense.shape[0]):
        cols = np.flatnonzero(dense[k])
        if len(cols) and all(owner[int(c)][0] in frozen and owner[int(c)][1].startswith("u") for c in cols):
            out.append(k)
    return out

orig_setup = refine.Refinement._setup
def has_frozen(self):
    ins = self.model.ins
    if ins is None: return False
    eadp_of = {}
    for g in ins.shared_u:
        for i in g: eadp_of[i] = g[0]
    return any(eadp_of.get(i, i) != eadp_of.get(g[0], g[0]) for g in ins.shared_sites for i in g[1:])

def p_setup(self):
    if not hasattr(self, "_k_state") and self.model.ins is not None and has_frozen(self):
        self._k_state = float(self.model.ins.fvar[0]) ** 2
        self.scale = self._k_state
    r = orig_setup(self)
    ob = self.ls.build_up
    def bu(objective_only=False):
        res = ob(objective_only)
        if not objective_only:
            self._N_saved = np.array(self.ls.normal_matrix_packed_u().matrix_packed_u_as_symmetric().as_numpy_array())
            self._rhs_saved = np.array(self.ls.opposite_of_gradient().as_numpy_array())
        return res
    self.ls.build_up = bu
    return r

orig_damp = refine.Refinement._damp_oscillation
def p_damp(self, step, what):
    if not hasattr(self, "_k_state"):
        return orig_damp(self, step, what)
    frozen = frozen_indices(self)
    ls = self.ls
    n = len(step)
    packed_d, rhs_d = normal_eqns.data_normal_equations(ls)        # what build_up added (K_opt)
    damp = self.damping / 1000
    N_exist = self._N_saved
    rhs_exist = self._rhs_saved
    N_data = np.asarray(packed_d.matrix_packed_u_as_symmetric().as_numpy_array())
    R_N = N_exist - N_data
    R_rhs = rhs_exist - np.asarray(rhs_d.as_numpy_array())
    normal, yo_grad, yc_grad, yc2, yoyc = sums(ls)
    K = self._k_state
    norm = ls.sum_w_yo_sq()
    Nth = K * K * normal
    NtK = K * yc_grad
    NKK = yc2
    rth = K * (yo_grad - K * yc_grad)
    rK = yoyc - K * yc2
    N = np.zeros((n + 1, n + 1)); r = np.zeros(n + 1)
    N[:n, :n] = Nth / norm + R_N
    N[:n, n] = N[n, :n] = NtK / norm
    N[n, n] = NKK / norm
    r[:n] = rth / norm + R_rhs
    r[n] = rK / norm
    N[np.diag_indices(n + 1)] *= (1 + damp)
    s = np.linalg.solve(N, r)
    Q = norm - 2 * K * yoyc + K * K * yc2
    self._last_joint = dict(N=N.copy() / (1 + damp) , norm=norm, Q=Q, K=K, n=n)
    if DEBUG:
        print("K_state %.6f  dK %.6g  max|s_theta| %.3g" % (K, s[n], np.abs(s[:n]).max()))
    s_theta = s[:n].copy()
    for k in frozen: s_theta[k] = 0.0
    for k in range(n): step[k] = s_theta[k]
    self._k_state = K + s[n]
    return orig_damp(self, step, what)   # keeps the oscillation history bookkeeping (path detail)

orig_cycle = refine.Refinement.cycle
def p_cycle(self):
    r = orig_cycle(self)
    if hasattr(self, "_k_state"):
        self.scale = self._k_state
    return r

orig_fvar = refine.Refinement.fvar
def p_fvar(self):
    v = orig_fvar(self)
    if hasattr(self, "_k_state"):
        v[0] = self._k_state ** 0.5
    return v

def frozen_indices_safe(self):
    try:
        return frozen_indices(self)
    except Exception:
        return []

def install():
    refine.Refinement._setup = p_setup
    refine.Refinement._damp_oscillation = p_damp
    refine.Refinement.cycle = p_cycle
    refine.Refinement.fvar = p_fvar


MODE = os.environ.get("MODE", "joint")
orig_eval = refine.Refinement.evaluate
def p_eval(self, *a, **k):
    stats = orig_eval(self, *a, **k)
    if hasattr(self, "_k_state"):
        return self.statistics_at_osf(self._k_state)
    return stats

def joint_su(r):
    lj = r._last_joint
    n = lj["n"]
    inv = np.linalg.inv(lj["N"] * lj["norm"])
    fo_sq = r.fo_sq
    nF = fo_sq.size() - (fo_sq.n_bijvoet_pairs() if fo_sq.anomalous_flag() else 0)
    V = inv[:n, :n] * lj["Q"] / (nF - r.n_parameters)
    owner, dense = r._independent_jacobian()
    full = np.einsum("kj,kl,lj->j", dense, V, dense)
    xs = r.model.xray_structure
    rp = xs.unit_cell().reciprocal_parameters()[:3]
    pm = xs.parameter_map()
    out = {}
    for i, sc in enumerate(xs.scatterers()):
        e = pm[i]; su = {}
        if e.site >= 0:
            for k, c in enumerate("xyz"): su[c] = math.sqrt(max(full[e.site + k], 0.0))
        if e.u_iso >= 0: su["U"] = math.sqrt(max(full[e.u_iso], 0.0))
        if e.u_aniso >= 0:
            for k, (cif, a_, b_) in enumerate(compare._USTAR_TO_CIF):
                su[cif] = math.sqrt(max(full[e.u_aniso + k], 0.0)) / (rp[a_] * rp[b_])
        if e.occupancy >= 0: su["occ"] = math.sqrt(max(full[e.occupancy], 0.0))
        out[i] = su
    return out

orig_su = compare.takanawa_su
def p_su(r):
    if hasattr(r, "_last_joint"):
        return joint_su(r)
    return orig_su(r)

if MODE == "joint":
    install()
    refine.Refinement.evaluate = p_eval
    compare.takanawa_su = p_su
elif MODE == "simple":
    # the first prototype: only the shifts of the later atoms' U set to 0 (scale solved apart)
    orig_damp = refine.Refinement._damp_oscillation
    def simple(self, step, what):
        for k in frozen_indices_safe(self): step[k] = 0.0
        return orig_damp(self, step, what)
    refine.Refinement._damp_oscillation = simple

WT = Path("out/exyz29/cmp_" + MODE); WT.mkdir(parents=True, exist_ok=True)
p3.OUT = WT
SRC = Path(sys.argv[1])
total = 0
for name in sys.argv[2:]:
    d = WT / name
    (d / "takanawa").mkdir(parents=True, exist_ok=True); (d / "shelxl").mkdir(parents=True, exist_ok=True)
    for f in ("t.ins", "t.hkl"):
        shutil.copy(SRC / name / "takanawa" / f, d / "takanawa" / f)
    for f in ("t.lst", "t.res", "t.hkl", "t.ins"):
        shutil.copy(SRC / name / "shelxl" / f, d / "shelxl" / f)
    try:
        c = p3.compare_stored(name)
    except Exception as e:
        print("%-18s %s: %s" % (name, type(e).__name__, e)); continue
    bad = c.failures
    print("%-18s rows=%d fail=%d  %s" % (name, len(c.rows), len(bad), "; ".join("%s(%s/%s)" % (r.item, r.shelxl, r.takanawa if not isinstance(r.takanawa, float) else round(r.takanawa, 5)) for r in bad[:8])))
