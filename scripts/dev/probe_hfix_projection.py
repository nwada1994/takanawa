"""Diagnose the known HFIX normal-column projection problem without SHELXL.

Use the branch's environment and PYTHONPATH=src. Input may be a local COD CIF
(H stripped by the existing test helper), or a saved INS/HKL pair. No learned
DISP values, input data, or generated crystallographic files are embedded here.
This records sensitivity and symmetry; it does not refine or propose an escape
from a symmetric stationary point. Output files belong in ignored out/.
"""

from __future__ import annotations

import argparse
from contextlib import contextmanager
from itertools import permutations
import json
import math
from pathlib import Path
import sys

import numpy as np
from scitbx.matrix import col

from takanawa import reflections, refine, torsion
from takanawa.shelx import build
from takanawa.shelx.hydrogens import HeavyAtoms


@contextmanager
def capture_unprojected():
    """Keep the normal equations from build_up before the current projection."""
    original = refine._regularize_unidentifiable_columns
    captured = []

    def capture(packed, rhs):
        captured.append((np.array(packed.matrix_packed_u_as_symmetric().as_numpy_array()),
                         np.array(rhs)))
        return ()

    refine._regularize_unidentifiable_columns = capture
    try:
        yield captured
    finally:
        refine._regularize_unidentifiable_columns = original


def unit_diagnostics(normal, rhs, column, retained):
    """Transform N, b, solution and covariance consistently with x = D z."""
    block = normal[np.ix_(retained, retained)]
    local_column = retained.index(column)
    right = rhs[retained]
    # A separate diagonal congruence stabilises the diagnostic linear solve.
    scale = 1 / np.sqrt(block.diagonal())
    correlation = block * scale[:, None] * scale[None, :]
    solution = scale * np.linalg.solve(correlation, scale * right)
    covariance = scale[:, None] * np.linalg.inv(correlation) * scale[None, :]
    units = {}
    for label, factor in (("radian", 1), ("degree", math.pi / 180),
                          ("rescaled_by_1000", 1000)):
        d = np.ones(len(normal))
        d[column] = factor
        transformed = normal * d[:, None] * d[None, :]
        floor = max(transformed.diagonal()) * len(normal) * np.finfo(float).eps
        dz = d[retained]
        block_z = transformed[np.ix_(retained, retained)]
        scale_z = 1 / np.sqrt(block_z.diagonal())
        corr_z = block_z * scale_z[:, None] * scale_z[None, :]
        step_z = scale_z * np.linalg.solve(corr_z, scale_z * dz * right)
        cov_z = scale_z[:, None] * np.linalg.inv(corr_z) * scale_z[None, :]
        back_step, back_cov = dz * step_z, dz[:, None] * cov_z * dz[None, :]
        units[label] = {
            "diagonal": float(transformed[column, column]), "floor": float(floor),
            "removed": bool(transformed[column, column] < floor),
            "step_back_relative_error": float(np.max(abs(back_step - solution)
                / np.maximum(abs(solution), 1))),
            "covariance_back_relative_error": float(np.max(abs(back_cov - covariance))
                / np.max(abs(covariance))),
        }
    return units, float(np.linalg.eigvalsh(correlation)[0]), float(solution[local_column])


def mirror_diagnostics(model, group, tangent):
    """Measure mirror invariance of the sites and oddness of the site tangent.

    Equal H scattering, occupancies and ADPs must be checked separately before
    interpreting an invariant set and an odd tangent as a zero intensity slope.
    No residual threshold here selects a column for production projection.
    """
    xs = model.xray_structure
    uc, scatterers = xs.unit_cell(), xs.scatterers()
    ids = list(group.constraint.constrained_site_indices)
    pm = xs.parameter_map()
    velocities = [tangent[pm[i].site:pm[i].site + 3] for i in ids]

    def length(vector):
        return np.linalg.norm(uc.orthogonalize(tuple(vector)))

    candidates = []
    for op in xs.space_group().all_ops():
        if op.r().type() != -2:
            continue
        rotation = np.array(op.r().as_double()).reshape(3, 3)
        for permutation in permutations(range(len(ids))):
            sites, tangents = [], []
            for a, b in enumerate(permutation):
                delta = np.array(op * scatterers[ids[a]].site) - scatterers[ids[b]].site
                delta -= np.round(delta)
                sites.append(length(delta))
                tangents.append(length(rotation @ velocities[a] + velocities[b]))
            candidates.append((max(sites), max(tangents), op.as_xyz(), permutation))
    if not candidates:
        return None
    site_error, tangent_error, operation, permutation = min(candidates)
    non_site = tangent.copy()
    for i in ids:
        non_site[pm[i].site:pm[i].site + 3] = 0
    return {
        "operation": operation,
        "permuted_labels": [scatterers[ids[i]].label for i in permutation],
        "site_defect_angstrom": float(site_error),
        "odd_tangent_defect_angstrom_per_radian": float(tangent_error),
        "tangent_norm_angstrom_per_radian": float(max(map(length, velocities))),
        "other_parameter_tangent_max": float(max(abs(non_site), default=0)),
        "scattering_types": [scatterers[i].scattering_type for i in ids],
        "occupancies": [scatterers[i].occupancy for i in ids],
        "u_iso": [scatterers[i].u_iso for i in ids],
        "fp": [scatterers[i].fp for i in ids],
        "fdp": [scatterers[i].fdp for i in ids],
    }


def site_tangent_metric(model, jacobian):
    """Cartesian site metric, used as a diagnostic gauge, not a zero test.

    A column with an ADP, occupancy or other non-site component is excluded
    from the site-only block.  The metric has units Angstrom^2 / parameter^2.
    """
    xs = model.xray_structure
    pm, uc = xs.parameter_map(), xs.unit_cell()
    rest = jacobian.copy()
    velocities = []
    for i in range(xs.scatterers().size()):
        index = pm[i].site
        if index < 0:
            continue
        xyz = jacobian[:, index:index + 3]
        velocities.append(np.array([uc.orthogonalize(tuple(v)) for v in xyz]))
        rest[:, index:index + 3] = 0
    tangent = np.concatenate(velocities, axis=1)
    return tangent @ tangent.T, np.all(rest == 0, axis=1)


def diagnose(ins, hkl, parents, angles, output):
    output.mkdir(parents=True, exist_ok=True)
    rows = []
    with capture_unprojected() as captured:
        for parent in parents:
            for angle in angles:
                model = build.build(ins)
                raw = reflections.read_hklf4(hkl, build.crystal_symmetry(model.ins))
                fo, _ = reflections.prepare(raw, model.wavelength,
                                            reflections.options_for(model))
                torsion.place(model, fo)
                heavy, xs = HeavyAtoms(model), model.xray_structure
                uc, sc = xs.unit_cell(), xs.scatterers()
                group = next(g for g in model.torsion_groups
                             if sc[g.constraint.pivot].label == parent)
                centre = heavy.position(group.constraint.pivot)
                axis = (centre - heavy.neighbours(group.constraint.pivot, group.m)[0][1]).normalize()
                for i in group.constraint.constrained_site_indices:
                    sc[i].site = uc.fractionalize(tuple(torsion.turned(
                        col(uc.orthogonalize(sc[i].site)), centre, axis, angle)))
                r = refine.Refinement(model, fo, weighting_b="fo-scale", may_parallelise=False)
                statistics = r.evaluate()
                r.ls.build_up()
                normal, rhs = captured[-1]
                first_h = sc[list(group.constraint.constrained_site_indices)[0]].label
                j = r._parameter_names().index(("tors", first_h))
                jacobian = np.array(r.reparametrisation.jacobian_transpose_matching_grad_fc()
                                    .as_dense_matrix().as_numpy_array())
                site_metric, site_only = site_tangent_metric(model, jacobian)
                gradient, envelope = [], []
                for h in fo.indices():
                    r.ls.one_h_linearisation.linearise(h)
                    terms = jacobian[j] * np.array(r.ls.one_h_linearisation.grad_observable)
                    gradient.append(sum(terms))
                    envelope.append(sum(abs(terms)))
                gradient, envelope = np.array(gradient), np.array(envelope)
                weights = np.array(r.ls.weights)
                norm = math.sqrt(sum(weights * gradient ** 2))
                envelope_norm = math.sqrt(sum(weights * envelope ** 2))
                floor = max(normal.diagonal()) * len(normal) * np.finfo(float).eps
                # Other below-floor directions are excluded only for this diagnostic
                # solve. They are not thereby proved to be mathematically zero.
                retained = [k for k in range(len(normal)) if k == j or normal[k, k] >= floor]
                units, minimum, step = unit_diagnostics(normal, rhs, j, retained)
                row = {
                    "parent": parent, "angle_degree": angle, "column": j, "n": len(normal),
                    "raw_diagonal": float(normal[j, j]), "raw_rhs": float(rhs[j]),
                    "floor": float(floor), "weighted_derivative_norm": norm,
                    "weighted_contraction_envelope_norm": envelope_norm,
                    "cancellation_ratio": norm / envelope_norm if envelope_norm else None,
                    "scaled_correlation_min_eigenvalue": minimum,
                    "diagnostic_unlimited_torsion_step": step,
                    "units": units, "mirror": mirror_diagnostics(model, group, jacobian[j]),
                    "wr2": statistics.wr2,
                }
                rows.append(row)
                np.savez(output / f"{parent}-{angle:g}.npz", normal=normal, rhs=rhs,
                         jacobian=jacobian, gradient=gradient, envelope=envelope, weights=weights,
                         site_metric=site_metric, site_only=site_only,
                         parameter_names=np.array(r._parameter_names()))
                print(json.dumps(row), flush=True)
    (output / "results.json").write_text(json.dumps(rows, indent=2) + "\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--cif", type=Path, help="Local COD CIF, processed by tests/shelxl/hinputs.py")
    source.add_argument("--ins", type=Path, help="Saved input with optional per-input DISP")
    parser.add_argument("--hkl", type=Path, help="Defaults to the INS stem with .hkl")
    parser.add_argument("--parents", nargs="+", default=["C2", "C3", "C4"])
    parser.add_argument("--angles", nargs="+", type=float, default=[0, 1e-6, 1e-4, .01, .1, 1])
    parser.add_argument("--output", type=Path, default=Path("out/hfix-projection-diagnostic"))
    args = parser.parse_args()
    if args.cif:
        if args.hkl:
            parser.error("--hkl is only valid with --ins")
        sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "tests" / "shelxl"))
        import hinputs
        hinputs.COD = args.cif.resolve().parent
        ins, hkl, _ = hinputs.stripped(args.cif.stem, ls_cycles=15)
    else:
        ins = args.ins.read_text()
        hkl = (args.hkl or args.ins.with_suffix(".hkl")).read_text()
    diagnose(ins, hkl, args.parents, args.angles, args.output)


if __name__ == "__main__":
    main()
