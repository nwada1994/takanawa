"""Trace exact phase labels and floating regeneration; never select solver zeros.

The phase ledger describes an ideal construction. It is not an error enclosure
for smtbx or a proof about the current floating sites/Jacobian.
"""

from contextlib import contextmanager
from fractions import Fraction
from itertools import permutations
import argparse
import json
import math
from pathlib import Path
import sys

import numpy as np
from scitbx.matrix import col

from takanawa import refine, reflections, torsion
from takanawa.shelx import build, hydrogens
from probe_hfix_provenance import observe_construction
from probe_hfix_projection import mirror_diagnostics


def grid_phase(ci, fi, period=120):
    return (ci * Fraction(str(torsion.COARSE_STEP))
            - Fraction(str(torsion.COARSE_STEP))
            + fi * Fraction(str(torsion.FINE_STEP))) % period


def angular_envelope():
    """Exhaust the actual finite grid, comparing exact rational numbers.

    After the appropriate cyclic vertex permutation of a three-H ring with
    radius <= 1 A, pi < 4 gives the conservative set-distance bound
    |delta_degrees| / 45 A. This is not a bound for a fixed atom label at a
    120-degree boundary, or for floating Rodrigues evaluation.
    """
    records = []
    for ci, coarse in enumerate(np.arange(0., 120., torsion.COARSE_STEP)):
        fine = np.arange(coarse - torsion.COARSE_STEP,
                         coarse + torsion.COARSE_STEP + 1e-9, torsion.FINE_STEP)
        for fi, actual in enumerate(fine):
            phase = grid_phase(ci, fi)
            error = (Fraction(float(actual) % 120) - phase + 60) % 120 - 60
            records.append((abs(error), ci, fi, error))
    worst, ci, fi, error = max(records)
    selected = [r for r in records if r[1] == 30 and r[2] in (39, 40, 41)]
    fine = np.arange(118. - torsion.COARSE_STEP,
                     118. + torsion.COARSE_STEP + 1e-9, torsion.FINE_STEP)
    actual, ideal = float(fine[80]) % 120, grid_phase(59, 80)
    raw_error = Fraction(actual) - ideal
    lift = int((raw_error + 60) // 120)
    wrapped_error = raw_error - 120 * lift
    assert ideal == 0 and lift == 1
    assert wrapped_error == next(r[3] for r in records if r[1:3] == (59, 80))
    def unit_ring(angle):
        return np.array([(math.cos(math.radians(angle + 120 * k)),
                          math.sin(math.radians(angle + 120 * k))) for k in range(3)])
    observed, reference = unit_ring(actual), unit_ring(float(ideal))
    cycle = [(k + lift) % 3 for k in range(3)]
    boundary = {"indices": [59, 80], "ideal_degree": str(ideal), "actual_degree": actual,
                "same_label_degree_error_exact": str(raw_error),
                "cyclic_permutation": cycle, "wrapped_degree_error_exact": str(wrapped_error),
                "same_label_unit_circle_max_distance_diagnostic": float(
                    np.max(np.linalg.norm(observed - reference, axis=1))),
                "permuted_unit_circle_max_distance_diagnostic": float(
                    np.max(np.linalg.norm(observed - reference[cycle], axis=1)))}
    return {"count": len(records), "max_abs_degree_error_exact": str(worst),
            "worst_indices": [ci, fi], "worst_signed_degree_error_exact": str(error),
            "angle_only_set_distance_bound_radius_1_A_exact": str(worst / 45),
            "period_boundary": boundary,
            "selected": [{"indices": [c, f], "ideal_degree": str(grid_phase(c, f)),
                          "degree_error_exact": str(e),
                          "ideal_mirror_invariant": grid_phase(c, f) % 60 == 0}
                         for _, c, f, e in selected]}


@contextmanager
def observe_phase_ledger(construction, ledger, events):
    """Track which ideal ring vertex is assigned to each atom index."""
    old_dummy = hydrogens._place_dummies
    old_order, old_torder = hydrogens._canonical_order, torsion._canonical_order

    def dummy(model, heavy, constraints):
        for c in constraints:
            ids = tuple(c.constrained_site_indices)
            if len(ids) == 3 and any(g.m == 13 and tuple(g.atoms) == ids
                                     for g in model.afix_groups):
                ledger[c.pivot] = {i: Fraction(120 * k) for k, i in enumerate(ids)}
        return old_dummy(model, heavy, constraints)

    def order(model, heavy, c, m, n, positions, given_h0):
        result = old_order(model, heavy, c, m, n, positions, given_h0)
        if c.pivot in ledger:
            events.append({"kind": "initial_order", "parent_index": c.pivot,
                           "input_slots": list(c.constrained_site_indices),
                           "order": result})
        return result

    def torder(model, heavy, c, m, n, positions, given_h0):
        result = old_torder(model, heavy, c, m, n, positions, given_h0)
        if c.pivot in ledger:
            selected = next(r for r in reversed(construction) if r["kind"] == "angle")
            angle = Fraction(selected["intended_grid_degree"])
            ids = list(c.constrained_site_indices)
            actual_order = result if result is not None else list(range(len(ids)))
            before = ledger[c.pivot]
            ledger[c.pivot] = {i: (before[ids[j]] + angle) % 360
                               for i, j in zip(sorted(ids), actual_order)}
            events.append({"kind": "search_order", "parent_index": c.pivot,
                           "input_slots": ids, "order": actual_order,
                           "selected_grid_indices": [selected["coarse_index"],
                                                     selected["fine_index"]]})
        return result

    hydrogens._place_dummies, hydrogens._canonical_order = dummy, order
    torsion._canonical_order = torder
    try:
        yield
    finally:
        hydrogens._place_dummies, hydrogens._canonical_order = old_dummy, old_order
        torsion._canonical_order = old_torder


def exact_state(model):
    """An illustrative exact snapshot, not a complete production dependency list."""
    xs = model.xray_structure
    def number(v):
        return float(v).hex()
    return {"cell": list(map(number, xs.unit_cell().parameters())),
            "symmetry": [op.as_xyz() for op in xs.space_group().all_ops()],
            "atoms": [(s.label, s.scattering_type, list(map(number, s.site)),
                       number(s.occupancy), number(s.u_iso), list(map(number, s.u_star)),
                       number(s.fp), number(s.fdp)) for s in xs.scatterers()],
            "slots": [list(g.constraint.constrained_site_indices)
                      for g in model.torsion_groups]}


def mirror_permutation(phases):
    out = {}
    for i, angle in phases.items():
        matches = [j for j, other in phases.items() if (other + angle) % 360 == 0]
        if len(matches) != 1:
            return None
        out[i] = matches[0]
    return out


def regenerate(r, ledger):
    """No solve or nonzero parameter shift: rebuild, linearise, and store."""
    for g in r.model.torsion_groups:
        ids = list(g.constraint.constrained_site_indices)
        first_phase = ledger[g.constraint.pivot][ids[0]]
        ledger[g.constraint.pivot] = {i: (first_phase + 120 * k) % 360
                                     for k, i in enumerate(ids)}
    r._names = None
    r._setup()
    r.reparametrisation.linearise()
    r.reparametrisation.store()
    jacobian = np.array(r.reparametrisation.jacobian_transpose_matching_grad_fc()
                        .as_dense_matrix().as_numpy_array())
    names = r._parameter_names()
    xs, out = r.model.xray_structure, []
    sc = xs.scatterers()
    for g in r.model.torsion_groups:
        ids = list(g.constraint.constrained_site_indices)
        j = names.index(("tors", sc[ids[0]].label))
        expected = mirror_permutation(ledger[g.constraint.pivot])
        observed = mirror_diagnostics(r.model, g, jacobian[j])
        expected_labels = None if expected is None else [sc[expected[i]].label for i in ids]
        out.append({"parent": sc[g.constraint.pivot].label,
                    "slots": [sc[i].label for i in ids],
                    "ideal_phase_by_label": {sc[i].label: str(a) for i, a
                                             in ledger[g.constraint.pivot].items()},
                    "ideal_mirror_permutation": expected_labels,
                    "diagnostic_matches_ideal_permutation":
                        (None if expected_labels is None else
                         expected_labels == observed["permuted_labels"]),
                    "mirror": observed})
    return out


def sensitivity(r):
    """Observe a diffraction slope; this is not a certified error estimate."""
    r.ls.build_up(objective_only=True)
    sc = r.model.xray_structure.scatterers()
    first = r.model.torsion_groups[0].constraint.constrained_site_indices[0]
    j = r._parameter_names().index(("tors", sc[first].label))
    jacobian = np.array(r.reparametrisation.jacobian_transpose_matching_grad_fc()
                        .as_dense_matrix().as_numpy_array())[j]
    gradient = []
    for h in r.fo_sq.indices():
        r.ls.one_h_linearisation.linearise(h)
        gradient.append(jacobian @ np.array(r.ls.one_h_linearisation.grad_observable))
    return float(np.linalg.norm(np.sqrt(np.array(r.ls.weights)) * gradient))


def lifecycle(label, ins, hkl, search):
    construction, ledger, events = [], {}, []
    with observe_construction(construction):
        with observe_phase_ledger(construction, ledger, events):
            model = build.build(ins)
            raw = reflections.read_hklf4(hkl, build.crystal_symmetry(model.ins))
            fo, _ = reflections.prepare(raw, model.wavelength, reflections.options_for(model))
            if search:
                torsion.place(model, fo)
    xs, sc = model.xray_structure, model.xray_structure.scatterers()
    saved_sites = [s.site for s in sc]
    saved_slots = [g.constraint.constrained_site_indices for g in model.torsion_groups]
    saved_phases = {p: dict(a) for p, a in ledger.items()}
    r = refine.Refinement(model, fo, may_parallelise=False)
    initial_state = exact_state(model)
    saved_thermal = [(s.u_iso, s.u_star) for s in sc]

    def reset():
        for s, site, (u_iso, u_star) in zip(sc, saved_sites, saved_thermal):
            s.site = site
            s.u_iso, s.u_star = u_iso, u_star
        for g, ids in zip(model.torsion_groups, saved_slots):
            g.constraint.constrained_site_indices = ids
        ledger.clear()
        ledger.update({p: dict(a) for p, a in saved_phases.items()})

    def movement(before):
        return max(np.linalg.norm(xs.unit_cell().orthogonalize(tuple(
            np.array(s.site) - np.array(site)))) for s, site in zip(sc, before))

    repeated = []
    for k in range(8):
        before = exact_state(model)
        sites_before = [s.site for s in sc]
        groups = regenerate(r, ledger)
        repeated.append({"generation": k + 1, "exact_state_changed": before != exact_state(model),
                         "max_change_A": float(movement(sites_before)),
                         "max_from_initial_A": float(movement(saved_sites)), "groups": groups})
    reordered = []
    for permutation in permutations(range(3)):
        reset()
        g = model.torsion_groups[0]
        g.constraint.constrained_site_indices = tuple(saved_slots[0][k] for k in permutation)
        groups = regenerate(r, ledger)
        reordered.append({"permutation": list(permutation), "groups": groups,
                          "max_labelled_change_A": float(movement(saved_sites))})

    reset()
    changed = []
    i = saved_slots[0][0]
    site = sc[i].site
    sc[i].site = (site[0], float(np.nextafter(site[1], math.inf)), site[2])
    changed.append({"kind": "external_one_ulp_site", "exact_snapshot_detects":
                    initial_state != exact_state(model), "displacement_A": float(movement(saved_sites)),
                    "symmetry_proof_may_be_reissued_from_proximity": False})
    reset()
    u = sc[i].u_iso
    sc[i].u_iso = float(np.nextafter(u, math.inf))
    changed.append({"kind": "external_one_ulp_Uiso", "exact_snapshot_detects":
                    initial_state != exact_state(model)})
    sc[i].u_iso = u
    reset()
    assert exact_state(model) == initial_state
    nonzero = None
    if label.startswith("COD"):
        regenerate(r, ledger)
        base_norm = sensitivity(r)
        before = [s.site for s in sc]
        g = model.torsion_groups[0]
        heavy = hydrogens.HeavyAtoms(model)
        centre = heavy.position(g.constraint.pivot)
        axis = (centre - heavy.neighbours(g.constraint.pivot, g.m)[0][1]).normalize()
        requested = 1e-8
        for i in g.constraint.constrained_site_indices:
            sc[i].site = xs.unit_cell().fractionalize(tuple(torsion.turned(
                col(xs.unit_cell().orthogonalize(sc[i].site)), centre, axis, requested)))
        r._names = None
        r._setup()
        nonzero = {"external_degree_exact": str(Fraction(requested)),
                   "displacement_A": float(movement(before)),
                   "baseline_weighted_slope_norm": base_norm,
                   "changed_weighted_slope_norm": sensitivity(r),
                   "prior_ideal_zero_certificate_valid": False,
                   "certified_slope_error_available": False}
        reset()
    assert all(x["exact_snapshot_detects"] for x in changed)
    assert all(g["diagnostic_matches_ideal_permutation"] is not False for row in repeated + reordered
               for g in row["groups"])
    return {"label": label, "construction": construction, "order_events": events,
            "repeated_zero_setup": repeated, "all_slot_permutations": reordered,
            "external_changes": changed, "small_nonzero_control": nonzero,
            "full_generation_error_enclosure_available": False}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    root = Path(__file__).resolve().parents[2]
    sys.path[:0] = [str(root / "tests"), str(root / "tests" / "shelxl")]
    import hinputs
    import placed_synth
    ins, hkl, _ = hinputs.stripped("2022811", ls_cycles=0)
    rows = [lifecycle("COD2022811-after-search", ins, hkl, search=True)]
    # This holdout changes the axis and metric. Its reflection scaffold is used
    # for the normal initial-search path only, not a refinement accuracy claim.
    ins, hkl = placed_synth.mirror_case(16, 0, Fraction(1, 6))
    ins = ins.replace("HFIX 160 C1", "HFIX 137 C1")
    ins = ins.replace("20 20 20 90 90 90", "20 20 20 90 103.7 90")
    ins = ins.replace("C2 1 0.250000000000", "C2 1 0.290000000000")
    rows.append(lifecycle("oblique-Pm-origin-1/6-before-search-control", ins, hkl, search=False))
    rows.append(lifecycle("oblique-Pm-origin-1/6-after-search-holdout", ins, hkl, search=True))
    result = {"angular_grid": angular_envelope(), "cases": rows}
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps({"output": str(args.output), "cases": len(rows),
                      "angular_grid_points": result["angular_grid"]["count"]}))


if __name__ == "__main__":
    main()
