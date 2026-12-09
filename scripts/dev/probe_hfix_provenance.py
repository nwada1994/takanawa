"""Trace generation provenance without treating coordinate proximity as proof."""

from contextlib import contextmanager
from fractions import Fraction
import argparse
import json
from pathlib import Path
import sys

import numpy as np
from scitbx.matrix import col

from takanawa import refine, reflections, torsion
from takanawa.shelx import build, hydrogens
from probe_hfix_projection import mirror_diagnostics


@contextmanager
def observe_construction(records):
    old_dummy, old_angle = hydrogens._place_dummies, torsion.best_angle

    def dummy(model, heavy, constraints):
        sc, uc = model.xray_structure.scatterers(), model.xray_structure.unit_cell()
        for c in constraints:
            centre = col(uc.orthogonalize(sc[c.pivot].site))
            neighbours = heavy.neighbours(c.pivot)
            units = [(v[1] - centre).normalize() for v in neighbours]
            away = -sum(units, col((0., 0., 0.)))
            row = {"kind": "dummy", "parent": sc[c.pivot].label,
                   "neighbours": [sc[v[2]].label for v in neighbours],
                   "anchor_symmetry": {
                       sc[i].label: [op.as_xyz() for op in
                           model.xray_structure.site_symmetry_table().get(i).matrices()]
                       for i in [c.pivot] + [v[2] for v in neighbours]},
                   "fallback": away.length() < .3}
            if not row["fallback"]:
                away = away.normalize()
                row["away"] = list(away)
                row["perpendicular_axis_index"] = min(range(3), key=lambda i: abs(away[i]))
            records.append(row)
        return old_dummy(model, heavy, constraints)

    def angle(h, coefficients, uc, centre, axis, positions, period):
        def total(angles):
            sites = np.array([uc.fractionalize(tuple(torsion.turned(p, centre, axis, a)))
                              for a in angles for p in positions])
            return torsion.density(h, coefficients, sites).reshape(
                len(angles), len(positions)).sum(axis=1)
        coarse = np.arange(0., period, torsion.COARSE_STEP)
        ci = int(np.argmax(total(coarse)))
        fine = np.arange(coarse[ci] - torsion.COARSE_STEP,
                         coarse[ci] + torsion.COARSE_STEP + 1e-9, torsion.FINE_STEP)
        fi = int(np.argmax(total(fine)))
        value = old_angle(h, coefficients, uc, centre, axis, positions, period)
        assert value == float(fine[fi]) % period
        rational = (ci * Fraction(str(torsion.COARSE_STEP))
                    - Fraction(str(torsion.COARSE_STEP))
                    + fi * Fraction(str(torsion.FINE_STEP))) % Fraction(str(period))
        records.append({"kind": "angle", "coarse_index": ci, "fine_index": fi,
                        "intended_grid_degree": str(rational), "actual_degree": value,
                        "exact_float_degree_error": str(Fraction(value) - rational)})
        return value

    hydrogens._place_dummies, torsion.best_angle = dummy, angle
    try:
        yield
    finally:
        hydrogens._place_dummies, torsion.best_angle = old_dummy, old_angle


def inspect_case(label, ins, hkl, search=False):
    construction = []
    with observe_construction(construction):
        model = build.build(ins)
        raw = reflections.read_hklf4(hkl, build.crystal_symmetry(model.ins))
        fo, _ = reflections.prepare(raw, model.wavelength, reflections.options_for(model))
        if search:
            torsion.place(model, fo)
    r = refine.Refinement(model, fo, may_parallelise=False)
    r.evaluate()
    r.ls.build_up()
    jacobian = np.array(r.reparametrisation.jacobian_transpose_matching_grad_fc()
                        .as_dense_matrix().as_numpy_array())
    sc = model.xray_structure.scatterers()
    zeros = [j for j, name in enumerate(r._parameter_names())
             if name[0] == "y" and name[1].startswith("H")]
    origin = r.ls.origin_fixing_restraint
    directions = list(origin.singular_directions)
    contractions = [np.array(jacobian @ np.array(v))[zeros].tolist() for v in directions]
    groups = []
    for group in model.torsion_groups:
        first = sc[group.constraint.constrained_site_indices[0]].label
        j = r._parameter_names().index(("tors", first))
        groups.append({"parent": sc[group.constraint.pivot].label,
                       "mirror_residual_diagnostic": mirror_diagnostics(model, group, jacobian[j])})
    return {"label": label, "construction": construction,
            "retained_constraints": [type(c).__name__ for c in r.constraints],
            "restraints_manager_present": model.restraints_manager is not None,
            "n_origin_rows": len(directions),
            "origin_rows_on_free_H_y": contractions, "groups": groups}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    root = Path(__file__).resolve().parents[2]
    sys.path[:0] = [str(root / "tests"), str(root / "tests" / "shelxl")]
    import placed_synth
    import hinputs
    rows = []
    for origin in (0, Fraction(1, 4), Fraction(1, 6)):
        for m, n in ((16, 0), (16, 2), (9, 0), (9, 2)):
            ins, hkl = placed_synth.mirror_case(m, n, origin)
            rows.append(inspect_case(f"Pm-{origin}-HFIX{10*m+n}", ins, hkl))
    ins, hkl, _ = hinputs.stripped("2022811", ls_cycles=15)
    rows.append(inspect_case("2022811-before-search", ins, hkl))
    rows.append(inspect_case("2022811-after-search", ins, hkl, search=True))
    # Axis-aligned anchors make _perpendicular's shortest-component tie choose
    # Cartesian x. With an axis in z, the first dummy reference is then in y,
    # and the generated three-H ring is not mirror invariant at zero azimuth.
    ins, hkl = placed_synth.mirror_case(16, 0)
    rows.append(inspect_case("axis-aligned-Pm-HFIX137-counterexample",
                             ins.replace("HFIX 160 C1", "HFIX 137 C1"), hkl))
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(rows, indent=2) + "\n")
    print(json.dumps(rows, indent=2))


if __name__ == "__main__":
    main()
