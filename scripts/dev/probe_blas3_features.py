"""Check blocking, unconstrained gradients, twinning and extinction APIs.

This is an engine probe, not a SHELXL comparison or product implementation.
"""

from pathlib import Path
import json

import probe_blas3_design as probe

probe.configure(1)

import numpy as np
from cctbx import sgtbx, xray
from cctbx.xray.observations import observations
from cctbx.array_family import flex
from scitbx import sparse
from scitbx.lstbx import normal_eqns
from smtbx.refinement import least_squares
from smtbx.structure_factors import direct


def build(r, fo, jac=None, exti=None):
    if jac is None:
        jac = r.reparametrisation.jacobian_transpose_matching_grad_fc()
    engine = normal_eqns.non_linear_ls_with_separable_scale_factor_BLAS_2(jac.n_rows)
    result = least_squares.build_design_matrix(engine, fo, flex.complex_double(),
        least_squares.mainstream_shelx_weighting(r.a, r.b), 1.3,
        r.ls.one_h_linearisation, jac,
        exti if exti is not None else xray.dummy_extinction_correction(), False, False)
    return probe.np_array(result.design_matrix()), probe.np_array(result.observables())


def main():
    r = probe.load(Path("tests/data/cod/2243994.cif"))
    r.reparametrisation.linearise()
    r.reparametrisation.store()
    fo = r.fo_sq.select(flex.size_t(range(24)))
    a, y = build(r, fo.as_xray_observations())
    pieces = [build(r, fo.select(flex.size_t(range(i, min(i + 7, 24)))).as_xray_observations())[0]
              for i in range(0, 24, 7)]
    j = r.reparametrisation.jacobian_transpose_matching_grad_fc()
    identity = sparse.matrix(j.n_cols, j.n_cols)
    for i in range(j.n_cols):
        identity[i, i] = 1
    full, _ = build(r, fo.as_xray_observations(), identity)
    dense_j = probe.np_array(j.as_dense_matrix())
    rng = np.random.default_rng(20261025)
    # A second linear constraint acting within the existing independent space.
    c = rng.normal(size=(j.n_rows, 8))
    results = dict(block_max_abs=float(np.max(np.abs(np.concatenate(pieces) - a))),
                   full_shape=list(full.shape), independent_shape=list(a.shape),
                   jacobian_max_abs=float(np.max(np.abs(full @ dense_j.T - a))),
                   additional_constraint=probe.error(a @ c, full @ (dense_j.T @ c)))

    # Include a twin-fraction parameter as the last independent column.
    jt = sparse.matrix(j.n_rows + 1, j.n_cols)
    for row, col in zip(*np.nonzero(dense_j)):
        jt[int(row), int(col)] = float(dense_j[row, col])
    alpha = 0.23
    twin = xray.twin_component(sgtbx.rt_mx("-x,-y,-z").r(), alpha, True)
    twin.grad_index = j.n_rows
    twin_obs = observations(fo.indices(), fo.data(), fo.sigmas(), [twin])
    at, yt = build(r, twin_obs, jt)
    fm = direct.f_calc_modulus_squared(r.model.xray_structure)
    ym, am = [], []
    for h in fo.indices():
        fm.linearise(tuple(-v for v in h))
        ym.append(fm.observable)
        am.append(probe.np_array(j * fm.grad_observable))
    ym, am = np.array(ym), np.array(am)
    results["twin"] = dict(observable=probe.error(yt, (1 - alpha) * y + alpha * ym),
        atomic_gradient=probe.error(at[:, :-1], (1 - alpha) * a + alpha * am),
        fraction_gradient=probe.error(at[:, -1], ym - y))

    # A synthetic HKLF 5 overlap group is [-2: transformed h, +1: measured h].
    hi, yo, sig, batch = [], [], [], []
    for h, value, sigma in zip(fo.indices(), fo.data(), fo.sigmas()):
        hi.extend([tuple(-v for v in h), h])
        yo.extend([value, value])
        sig.extend([sigma, sigma])
        batch.extend([-2, 1])
    fraction = xray.twin_fraction(alpha, True)
    fraction.grad_index = j.n_rows
    h5 = observations(flex.miller_index(hi), flex.double(yo), flex.double(sig),
                      flex.int(batch), [fraction])
    a5, y5 = build(r, h5, jt)
    results["hklf5"] = dict(observable=probe.error(y5, yt), gradient=probe.error(a5, at))

    # With fixed EXTI, a scalar intensity change must also pass through its chain rule.
    exti = xray.shelx_extinction_correction(r.model.xray_structure.unit_cell(),
                                           r.model.wavelength, 0.1)
    ae, ye = build(r, fo.as_xray_observations(), exti=exti)
    predicted, numeric = [], []
    for i, h in enumerate(fo.indices()):
        r.ls.one_h_linearisation.linearise(h)
        raw = r.ls.one_h_linearisation.observable
        mult = exti.compute(h, raw, False)[0]
        eps = raw * 1e-5
        num = ((raw + eps) * exti.compute(h, raw + eps, False)[0]
               - (raw - eps) * exti.compute(h, raw - eps, False)[0]) / (2 * eps)
        predicted.append((mult + mult ** 3) / 2)
        numeric.append(num)
    factors = np.array(predicted)
    results["extinction"] = dict(observable_changed_max=float(np.max(np.abs(ye - y))),
        returned_gradient_vs_uncorrected=probe.error(ae, a),
        chain_factor_range=[float(factors.min()), float(factors.max())],
        scalar_chain_finite_difference=probe.error(np.array(numeric), factors),
        returned_gradient_vs_chain_rule=probe.error(ae, a * factors[:, None]))
    exti.grad = True
    exti.grad_index = j.n_rows
    ae, _ = build(r, fo.as_xray_observations(), jt, exti)
    plus = xray.shelx_extinction_correction(r.model.xray_structure.unit_cell(),
                                           r.model.wavelength, 0.1 + 1e-6)
    minus = xray.shelx_extinction_correction(r.model.xray_structure.unit_cell(),
                                            r.model.wavelength, 0.1 - 1e-6)
    dy = np.array([(plus.compute(h, raw, False)[0] - minus.compute(h, raw, False)[0])
                   * raw / 2e-6 for h, raw in zip(fo.indices(), y)])
    results["extinction"]["coefficient_finite_difference"] = probe.error(ae[:, -1], dy)

    # Complex gradients are exposed before the intensity chain rule, so atom corrections
    # can update total F and then recompute *all* intensity-gradient columns.
    h = fo.indices()[0]
    f = r.ls.one_h_linearisation
    f.linearise(h)
    complex_grad = probe.np_array(f.grad_f_calc)
    results["complex_gradient"] = dict(count=len(complex_grad),
        chain_rule_max_abs=float(np.max(np.abs(2 * np.real(np.conj(f.f_calc) * complex_grad)
                                                  - probe.np_array(f.grad_observable)))))

    # The current separable-scale engine includes a residual-dependent rank-one term.
    d = rng.normal(size=(91, 7))
    yc = np.exp(rng.normal(size=91))
    yo = 2.3 * yc + 5 * rng.normal(size=91)
    w = np.exp(rng.normal(size=91))
    nsep, rhs, k = probe.normal_sums([(0, d, None, yc)], yo, w)
    hessian = d.T @ (w[:, None] * d)
    v = d.T @ (w * yc)
    z = d.T @ (w * (yo - k * yc))
    cc, aa = float(yc @ (w * yc)), float(yo @ (w * yo))
    nfull = k * k * (hessian - np.outer(v, v) / cc) / aa
    step_sep, step_full = np.linalg.solve(nsep, rhs), np.linalg.solve(nfull, rhs)
    factor = 1 / (1 + float(z @ np.linalg.solve(nfull * aa, z)) / cc)
    results["separable_vs_explicit_osf"] = dict(
        rank_one_identity=probe.error(nsep, nfull + np.outer(z, z) / (aa * cc)),
        synthetic_shrink_factor=factor,
        shift_identity=probe.error(step_sep, factor * step_full))
    path = Path("out/blas3/features.json")
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(results, indent=2) + "\n")
    print(json.dumps(results, indent=2))


if __name__ == "__main__":
    main()
