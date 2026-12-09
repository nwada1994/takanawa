"""Step R-2: the normal matrix of 2333601 (ACTA dropped) at a converged structure, with and without
the origin-fixing row (docs/findings/su-2333601.md).

    PYTHONPATH=src env/bin/python scripts/dev/probe_r2_cov.py dump STATE RES [HKL]

RES and HKL are files in out/r2 (SHELXL's converged .res and the reflections).  The state is written to
out/r2/STATE: N0.npy (normal matrix of the data and the restraints, no origin-fixing row, no damping),
rrow.npy (the origin-fixing row takanawa adds, weight 1), names.txt (the parameter of each column), the
constants (damping, the factor k2 with su^2 = k2 * diag of the inverse of the damped matrix), and
su_takanawa.npy (takanawa's own su of the independent parameters).  Only takanawa runs here.
"""
from __future__ import annotations

import json
import os
import sys
import time
from pathlib import Path

for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(key, "4")

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[1] / "tests" / "shelxl"))

import probe_i28_scale as base                                    # noqa: E402
from takanawa import refine                                       # noqa: E402

OUT = HERE.parents[1] / "out" / "r2"


def load(res="s_t.res", hkl="t.hkl", origin=True):
    """A Refinement of RES/HKL (files in out/r2, or paths) with its normal equations built, scale from
    FVAR 1."""
    text = (OUT / res).read_text(encoding="latin-1")
    data = (OUT / hkl).read_text(encoding="latin-1")
    r = base.refinement(text, data)
    r.scale = r.model.free_variables[0] ** 2
    saved = refine.Refinement.origin_rows_in_matrix
    if not origin:
        refine.Refinement.origin_rows_in_matrix = property(lambda self: False)
    try:
        r._setup()
        r._set_weighting()
        r.ls.build_up()
    finally:
        refine.Refinement.origin_rows_in_matrix = saved
    return r


def full(ls):
    return ls.normal_matrix_packed_u().matrix_packed_u_as_symmetric().as_numpy_array().copy()


def origin_rows(r, weights=None):
    """The origin-fixing rows of r (an array [n_directions, n_independents]) for the per-scatterer weights
    `weights` (default: the atomic number squared, smtbx's weights, hydrogens included), built the way
    smtbx/refinement/restraints/origin_fixing.h builds them: the weight times the direction at the
    coordinates of every scatterer, taken to the independent parameters by the Jacobian of the
    reparametrisation."""
    from cctbx import sgtbx
    from cctbx.eltbx import tiny_pse
    xs = r.model.xray_structure
    pm = xs.parameter_map()
    shifts = sgtbx.structure_seminvariants(xs.space_group()).select(discrete=False).vectors_and_moduli()
    jt = r.reparametrisation.jacobian_transpose_matching_grad_fc()
    n_grad = jt.n_cols
    rows = []
    for vm in shifts:
        v = np.array([float(x) for x in vm.v])
        whole = np.zeros(n_grad)
        for i, sc in enumerate(xs.scatterers()):
            if pm[i].site < 0:
                continue
            a = (tiny_pse.table(sc.element_symbol()).atomic_number() ** 2 if weights is None
                 else weights[i])
            whole[pm[i].site:pm[i].site + 3] = a * v
        rows.append(np.asarray((jt * flex_double(whole)).as_numpy_array()))
    return np.array(rows), [np.array([float(x) for x in vm.v]) for vm in shifts]


def flex_double(a):
    from scitbx.array_family import flex
    return flex.double(list(a))


def dump(state, res, hkl="t.hkl"):
    t0 = time.time()
    d = OUT / state
    d.mkdir(parents=True, exist_ok=True)
    r = load(res, hkl, origin=True)
    n_with = full(r.ls)
    r0 = load(res, hkl, origin=False)
    n0 = full(r0.ls)
    names = [" ".join(n) for n in r._parameter_names()]
    rows, dirs = origin_rows(r)
    check = n_with - n0 - rows.T @ rows
    print("origin rows: %d, rebuilt from the definition; largest difference %.3g of %.3g" %
          (len(rows), np.abs(check).max(), np.abs(n_with - n0).max()), flush=True)
    xs = r.model.xray_structure
    pm = xs.parameter_map()
    z = np.array([float(sc.scattering_type == "") or 0 for sc in xs.scatterers()])
    from cctbx.eltbx import tiny_pse
    zs = np.array([tiny_pse.table(sc.element_symbol()).atomic_number() for sc in xs.scatterers()], float)
    occ = np.array([sc.occupancy for sc in xs.scatterers()])
    labels = [sc.label for sc in xs.scatterers()]
    r.build_covariance()
    damped = full(r.ls)
    cov = r.covariance_ls().covariance_matrix(jacobian_transpose=None)
    scale = r.su_scale()
    su2 = np.diag(cov.matrix_packed_u_as_symmetric().as_numpy_array()) * scale ** 2
    k2 = su2 / np.diag(np.linalg.inv(damped))
    try:
        from takanawa.normal_eqns import data_normal_equations
        packed, _ = data_normal_equations(r0.ls)
        n_data = np.asarray(packed.matrix_packed_u_as_symmetric().as_numpy_array()) \
            if hasattr(packed, "matrix_packed_u_as_symmetric") else np.asarray(packed)
        np.save(d / "Ndata.npy", n_data)
    except NotImplementedError:
        pass
    np.save(d / "N0.npy", n0)
    np.save(d / "rows.npy", rows)
    np.save(d / "su_takanawa.npy", np.sqrt(su2))
    np.save(d / "Z.npy", zs)
    np.save(d / "occ.npy", occ)
    jt = r.reparametrisation.jacobian_transpose_matching_grad_fc()
    np.save(d / "Jt.npy", np.asarray(jt.as_dense_matrix().as_numpy_array()))
    np.save(d / "site_offset.npy", np.array([pm[i].site for i in range(len(labels))]))
    (d / "names.txt").write_text("\n".join(names))
    (d / "labels.txt").write_text("\n".join(labels))
    consts = dict(
        k2=float(np.median(k2)), k2_spread=float(k2.max() / k2.min() - 1), damping=r.damping,
        damp_applied=bool(r._restrained), n_restraints=int(r.ls.n_restraints or 0),
        n_origin=int(r.n_origin_fixing), su_scale=float(scale), n_ind=int(r.reparametrisation.n_independents),
        restraint_factor=float(getattr(r.ls, "restraint_factor", 0)), S=float(r.ls.sum_w_yo_sq()),
        data_Q=float(r.ls.data_Q), n_obs=int(r.fo_sq.size()), n_parameters=int(r.n_parameters),
        osf=float(r.model.free_variables[0]), directions=[list(map(float, v)) for v in dirs],
        space_group=str(xs.space_group_info()), rp=list(xs.unit_cell().reciprocal_parameters()[:3]),
        cell=list(xs.unit_cell().parameters()))
    (d / "consts.json").write_text(json.dumps(consts, indent=1))
    print("state %s dumped in %.0fs; k2 %.6g (spread %.1e)" % (state, time.time() - t0, np.median(k2),
                                                             k2.max() / k2.min() - 1), flush=True)


if __name__ == "__main__":
    if sys.argv[1] == "dump":
        dump(sys.argv[2], sys.argv[3], *sys.argv[4:5])
    else:
        raise SystemExit(__doc__)
