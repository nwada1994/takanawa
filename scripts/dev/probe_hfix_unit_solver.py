"""Exercise a proposed unit-covariant solver with an explicit zero oracle.

This is a design diagnostic, not a production rank or symmetry classifier.
The zero set is supplied from an analytic synthetic model or the previously
documented symmetry of COD 2022811. No refinement steps are applied.
"""

from __future__ import annotations

import argparse
from fractions import Fraction
import io
import json
import math
from pathlib import Path
import sys

import numpy as np

from probe_hfix_projection import capture_unprojected, site_tangent_metric
from takanawa import refine, reflections
from takanawa.shelx import build


def gauge_normal(normal, rhs, metric, site_only, zero):
    """Preserve the retained principal block; give known zeros a finite gauge.

    The scalar gauge rate is the largest generalized eigenvalue N v = rate Q v
    on the retained site-only block. Q is the Cartesian site tangent metric.
    The zero block receives eps*n*rate*Qzz, with zero cross terms and RHS.
    This value is a numerical convention, not statistical information.
    """
    size = len(normal)
    zero = list(zero)
    keep = [i for i in range(size) if i not in zero]
    if not zero:
        return normal.copy(), rhs.copy(), None
    if any(not site_only[j] or metric[j, j] <= 0 for j in zero):
        raise ValueError("zero oracle must specify nonzero, site-only tangents")
    qzero = metric[np.ix_(zero, zero)]
    dzero = 1 / np.sqrt(qzero.diagonal())
    try:
        np.linalg.cholesky(qzero * dzero[:, None] * dzero[None, :])
    except np.linalg.LinAlgError as error:
        raise ValueError("zero site metric is not positive definite") from error
    reference = [i for i in keep if site_only[i] and metric[i, i] > 0]
    if not reference:
        raise ValueError("no retained site-only reference columns")
    q = metric[np.ix_(reference, reference)]
    n = normal[np.ix_(reference, reference)]
    # Two-sided normalization avoids an arbitrary unit choice in this
    # diagnostic calculation of the generalized eigenvalues.
    d = 1 / np.sqrt(q.diagonal())
    values, vectors = np.linalg.eigh(q * d[:, None] * d[None, :])
    if np.min(values) <= 0:
        raise ValueError("reference site metric is not positive definite")
    whitening = d[:, None] * (vectors / np.sqrt(values)[None, :])
    rate = float(np.linalg.eigvalsh(whitening.T @ n @ whitening)[-1])
    if not math.isfinite(rate) or rate <= 0:
        raise ValueError("no positive reference gauge rate")
    changed = normal.copy()
    changed[zero, :] = 0
    changed[:, zero] = 0
    changed[np.ix_(zero, zero)] = (
        np.finfo(float).eps * size * rate * metric[np.ix_(zero, zero)])
    right = rhs.copy()
    right[zero] = 0
    return changed, right, rate


def equilibrated_solve(normal, rhs):
    """A diagonal congruence changes units; both outputs return in input units."""
    d = 1 / np.sqrt(normal.diagonal())
    correlation = normal * d[:, None] * d[None, :]
    np.linalg.cholesky(correlation)  # No eigenvalue threshold or pseudoinverse.
    step = d * np.linalg.solve(correlation, d * rhs)
    covariance = d[:, None] * np.linalg.inv(correlation) * d[None, :]
    return step, covariance


def relative_error(actual, expected):
    return float(np.max(abs(actual - expected)) / max(np.max(abs(expected)), 1e-300))


def diagnose_matrix(label, normal, rhs, metric, site_only, zero, damp=0):
    """Compare fixed analytic zero directions under separate parameter units."""
    changed, right, rate = gauge_normal(normal, rhs, metric, site_only, zero)
    changed[np.diag_indices(len(changed))] *= 1 + damp
    try:
        step, covariance = equilibrated_solve(changed, right)
    except np.linalg.LinAlgError:
        return {"label": label, "singular_retained_block": True, "zero": zero}
    keep = [i for i in range(len(normal)) if i not in zero]
    retained = normal[np.ix_(keep, keep)].copy()
    retained[np.diag_indices(len(keep))] *= 1 + damp
    expected_step, expected_cov = equilibrated_solve(retained, rhs[keep])
    cases = []
    for column in range(len(normal)):
        for factor in (math.pi / 180, 1e-8, 1e8, -3):
            d = np.ones(len(normal))
            d[column] = factor
            nz = normal * d[:, None] * d[None, :]
            qz = metric * d[:, None] * d[None, :]
            gz, bz, rz = gauge_normal(nz, d * rhs, qz, site_only, zero)
            gz[np.diag_indices(len(gz))] *= 1 + damp
            sz, cz = equilibrated_solve(gz, bz)
            back_step, back_cov = d * sz, d[:, None] * cz * d[None, :]
            su = np.sqrt(covariance.diagonal())
            back_su = np.sqrt(back_cov.diagonal())
            covariance_scale = su[:, None] * su[None, :]
            cases.append({"column": column, "factor": factor,
                          "step_error": relative_error(back_step, step),
                          "covariance_error": relative_error(back_cov, covariance),
                          "component_covariance_error": float(np.max(
                              abs(back_cov - covariance) / covariance_scale)),
                          "su_error": float(np.max(abs(back_su / su - 1))),
                          "shift_over_su_error": float(np.max(abs(
                              back_step / back_su - step / su))),
                          "rate_error": None if rate is None else abs(rz / rate - 1)})
    return {"label": label, "zero": zero, "n": len(normal),
            "damp": damp, "gauge_rate_per_angstrom_squared": rate,
            "retained_step_error": relative_error(step[keep], expected_step),
            "retained_covariance_error": relative_error(covariance[np.ix_(keep, keep)],
                                                        expected_cov),
            "zero_step_max": float(max(abs(step[zero]), default=0)),
            "step_max": float(np.max(abs(step))),
            "finite_su": bool(np.isfinite(np.sqrt(covariance.diagonal())).all()),
            "max_unit_step_error": max(c["step_error"] for c in cases),
            "max_unit_covariance_error": max(c["covariance_error"] for c in cases),
            "max_unit_component_covariance_error": max(
                c["component_covariance_error"] for c in cases),
            "max_unit_su_error": max(c["su_error"] for c in cases),
            "max_unit_shift_over_su_absolute_error": max(
                c["shift_over_su_error"] for c in cases),
            "max_unit_rate_error": max((c["rate_error"] or 0) for c in cases)}


def synthetic_cases():
    # The second column is tiny but independent. It must remain identifiable.
    d = np.array([[1., 0, 0], [0, 1e-16, 0], [1., 1e-16, 0]])
    normal, rhs = d.T @ d, d.T @ np.array([1., 2., 4.])
    # The last physical tangent is nonzero, but symmetry cancels its scattering.
    metric = np.diag([1., 1e-32, 2.])
    yield diagnose_matrix("tiny-independent-and-analytic-zero", normal, rhs,
                          metric, np.ones(3, bool), [2])
    restrained = normal.copy()
    restrained[2, 2] += 1e-20
    yield diagnose_matrix("scattering-zero-but-restraint-informative", restrained,
                          rhs, metric, np.ones(3, bool), [])
    for delta in (0, 1e-4):
        d = np.array([[1., 1.], [0, delta]])
        yield diagnose_matrix("dependent" if delta == 0 else "nearly-dependent",
                              d.T @ d, d.T @ [1., .1], np.eye(2),
                              np.ones(2, bool), [])
    # Explicitly eliminate an OSF-like column by a Schur complement, then add
    # an origin-restraint row. The original data and restraint remain unchanged.
    scale = np.array([1., 1., 1., 1.])
    directions = np.array([[1 + 1e-4, 0., 0], [1 - 1e-4, 0., 0],
                           [1., 1., 0], [1., -1., 0]])
    residual = np.array([1., -1., .3, -.3])
    nss = scale @ scale
    nxs = directions.T @ scale
    reduced = directions.T @ directions - np.outer(nxs, nxs) / nss
    right = directions.T @ residual - nxs * (scale @ residual) / nss
    origin = np.array([0., 1., 0])
    reduced += np.outer(origin, origin)
    yield diagnose_matrix("strong-OSF-correlation-with-origin-restraint",
                          reduced, right, np.eye(3), np.ones(3, bool), [2])
    # These are domain checks, independent of damping. A diagonal DAMP can
    # otherwise make singular Qzz positive definite and mask a bad gauge.
    invalid_metric = np.array([[1., 0, 0], [0, 1., 1.], [0, 1., 1.]])
    for damp in (0, .0005):
        label = "singular-zero-metric-rejected-before-DAMP"
        try:
            diagnose_matrix(label, np.diag([1., 0, 0]), np.zeros(3),
                            invalid_metric, np.ones(3, bool), [1, 2], damp)
        except ValueError as error:
            assert str(error) == "zero site metric is not positive definite"
            yield {"label": label, "damp": damp, "expected_refusal": str(error)}
        else:
            raise AssertionError("singular zero metric must be rejected before DAMP")
    try:
        gauge_normal(np.zeros((2, 2)), np.zeros(2), np.eye(2), np.ones(2, bool), [0, 1])
    except ValueError as error:
        assert str(error) == "no retained site-only reference columns"
        yield {"label": "empty-reference-rejected", "expected_refusal": str(error)}
    else:
        raise AssertionError("empty reference block must be rejected explicitly")


def mirror_cases():
    sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "tests"))
    import placed_synth
    for origin in (0, Fraction(1, 4), Fraction(1, 6)):
        for m, n in ((16, 0), (16, 2), (9, 0), (9, 2)):
            ins, hkl = placed_synth.mirror_case(m, n, origin)
            model = build.build(ins)
            raw = reflections.read_hklf4(hkl, build.crystal_symmetry(model.ins))
            fo, _ = reflections.prepare(raw, model.wavelength, reflections.options_for(model))
            r = refine.Refinement(model, fo, may_parallelise=False)
            with capture_unprojected() as captured:
                r.evaluate()
                r.ls.build_up()
            normal, rhs = captured[-1]
            jacobian = np.array(r.reparametrisation.jacobian_transpose_matching_grad_fc()
                                .as_dense_matrix().as_numpy_array())
            metric, site_only = site_tangent_metric(model, jacobian)
            # Analytic oracle for this synthetic family only: free H y motion
            # is odd under X,2*origin-Y,Z; the site itself lies on that mirror.
            zero = [i for i, name in enumerate(r._parameter_names())
                    if name[0] == "y" and name[1].startswith("H")]
            for damp in (0, .0005):
                yield diagnose_matrix(f"Pm-{origin}-HFIX{10*m+n}", normal, rhs,
                                      metric, site_only, zero, damp)


def ordinary_case():
    sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "tests" / "unit"))
    from cctbx.array_family import flex
    from test_build import RES
    model = build.build(RES.replace("WGHT 0.05 1.2", "WGHT 0"))
    intensity = model.xray_structure.structure_factors(
        d_min=.8, anomalous_flag=True, algorithm="direct").f_calc().as_intensity_array()
    values = intensity.data() * (5000 / flex.max(intensity.data()))
    observed = intensity.customized_copy(data=values, sigmas=.01 * values + .5)
    text = io.StringIO()
    observed.export_as_shelx_hklf(file_object=text, normalise_if_format_overflow=True)
    raw = reflections.read_hklf4(text.getvalue(), build.crystal_symmetry(model.ins))
    fo, _ = reflections.prepare(raw, model.wavelength, reflections.options_for(model))
    r = refine.Refinement(model, fo, may_parallelise=False)
    with capture_unprojected() as captured:
        r.evaluate()
        r.ls.build_up()
    normal, rhs = captured[-1]
    jacobian = np.array(r.reparametrisation.jacobian_transpose_matching_grad_fc()
                        .as_dense_matrix().as_numpy_array())
    metric, site_only = site_tangent_metric(model, jacobian)
    changed, right, _ = gauge_normal(normal, rhs, metric, site_only, [])
    row = diagnose_matrix("ordinary-P21-nonorthogonal-cell", normal, rhs,
                          metric, site_only, [])
    row["normal_and_rhs_bitwise_unchanged"] = bool(
        np.array_equal(changed, normal) and np.array_equal(right, rhs))
    return row


def saved_cases(directory):
    rows = json.loads((directory / "results.json").read_text())
    initial = np.load(directory / "C2-0.npz")
    names = initial["parameter_names"].tolist()
    torsions = [names.index(["tors", label]) for label in ("H2A", "H3A", "H4A")]
    for row in rows:
        angle, parent = row["angle_degree"], row["parent"]
        data = np.load(directory / f"{parent}-{angle:g}.npz")
        # Only the previously proved initial symmetry is used. Every nonzero
        # diagnostic angle keeps its perturbed torsion, however small Njj is.
        zero = [j for j in torsions if angle == 0 or j != row["column"]]
        yield diagnose_matrix(f"2022811-{parent}-{angle:g}", data["normal"],
                              data["rhs"], data["site_metric"], data["site_only"], zero)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--saved", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    rows = list(synthetic_cases()) + list(mirror_cases()) + [ordinary_case()]
    if args.saved:
        rows += list(saved_cases(args.saved))
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(rows, indent=2) + "\n")
    for row in rows:
        print(json.dumps(row), flush=True)


if __name__ == "__main__":
    main()
