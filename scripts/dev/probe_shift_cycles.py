"""Observe continuous SHELXL cycles and simulate full OSF GN outside the product.

Only public numerical APIs and output text are used. Raw runs live under out/.
The simulation intentionally reports unsupported/missing printed parameters.
"""

from __future__ import annotations

import argparse
import json
import re
from dataclasses import asdict
from pathlib import Path

import probe_i28_scale as base
import numpy as np
from cctbx.array_family import flex
from takanawa.dev import shelxl
from takanawa.dev import compare
from takanawa.normal_eqns import data_normal_equations
from takanawa.shelx import lexer, insfile


def history_step(current, previous):
    """Clipped weighted average, without dividing by a nearly zero shift."""
    average = .75 * current + .25 * previous
    return np.minimum(np.maximum(average, np.minimum(.5 * current, current)),
                      np.maximum(.5 * current, current))


def tables(lst):
    chunks = lst.split("N      value        esd")[1:]
    result = []
    for chunk in chunks:
        rows = base.printed_shifts("N      value        esd" + chunk)
        match = re.search(r"Mean shift/esd =\s*([-\d.]+)\s+Maximum =\s*([-\d.]+)([^\n]*)", chunk)
        if rows and match:
            result.append(dict(rows=rows, mean=float(match[1]), maximum=float(match[2]),
                               maximum_label=match[3].strip()))
    return result


def polar_projection(r, power=2):
    """Z-squared translation gauge and its independent-coordinate projector."""
    from cctbx import sgtbx
    from cctbx.eltbx import tiny_pse
    xs = r.model.xray_structure
    jt = r.reparametrisation.jacobian_transpose_matching_grad_fc().as_dense_matrix().as_numpy_array()
    rows, translations = [], []
    directions = sgtbx.structure_seminvariants(xs.space_group()).select(discrete=False)
    for direction in directions.vectors_and_moduli():
        row, movement = np.zeros(jt.shape[1]), np.zeros(jt.shape[1])
        for atom, entry in zip(r.model.ins.atoms, xs.parameter_map()):
            if entry.site >= 0:
                z = tiny_pse.table(atom.element).atomic_number()
                row[entry.site:entry.site + 3] = z ** power * np.array(direction.v)
                movement[entry.site:entry.site + 3] = direction.v
        translation, *_ = np.linalg.lstsq(jt.T, movement, rcond=None)
        if np.max(abs(jt.T @ translation - movement)) > 1e-9:
            raise RuntimeError("Polar translation is outside the constraint tangent space")
        rows.append(jt @ row)
        translations.append(translation)
    p = np.eye(jt.shape[0])
    if rows:
        g, t = np.array(rows), np.array(translations).T
        p -= t @ np.linalg.solve(g @ t, g)
    return rows, p


def full_equations(r, k0, damp, origin="product", acentric=True, precision="double"):
    """Freeze weights at k0; optimize k once, and add an explicit scale column.

    The difference between product and data-only normalized matrices carries
    its public origin restraint. Ordinary restraints are refused here rather
    than assuming a normalization that has not been validated.
    """
    r.scale = k0
    r._setup()
    r._names = None
    r._iso_parameter = None
    r.ls.build_up()
    if r.ls.n_restraints:
        raise NotImplementedError("ordinary restraints need separate validation")
    ls = r.ls
    jac = r.reparametrisation.jacobian_transpose_matching_grad_fc()
    linear = ls.one_h_linearisation
    design = []
    for h in r.fo_sq.indices():
        linear.linearise(h)
        design.append((jac * linear.grad_observable).as_numpy_array().copy())
    d = np.array(design)
    y = ls.fc_sq.data().as_numpy_array().copy()
    w = ls.weights.as_numpy_array().copy()
    o = r.fo_sq.data().as_numpy_array()
    k = float(w @ (o * y) / (w @ (y * y)))
    a = np.column_stack((y, k * d))
    if precision == "extended":
        aa, ww = a.astype(np.longdouble), w.astype(np.longdouble)
        residual = (o - k * y).astype(np.longdouble)
        n = np.asarray(aa.T @ (ww[:, None] * aa), dtype=float)
        rhs = np.asarray(aa.T @ (ww * residual), dtype=float)
    else:
        n, rhs = a.T @ (w[:, None] * a), a.T @ (w * (o - k * y))
    packed_data, _ = data_normal_equations(ls)
    extra = (ls.normal_matrix_packed_u().matrix_packed_u_as_symmetric().as_numpy_array()
             - packed_data.matrix_packed_u_as_symmetric().as_numpy_array()) * ls.sum_w_yo_sq()
    if origin in ("product", "project-before", "project-after"):
        n[1:, 1:] += extra
    elif origin in ("z2", "z4"):
        rows, _ = polar_projection(r, power=4 if origin == "z4" else 2)
        strength = np.max(np.diag(n)[1:])
        for gauge in rows:
            gauge = gauge / np.linalg.norm(gauge)
            n[1:, 1:] += np.outer(gauge, gauge) * strength
    elif r.n_origin_fixing:
        # Test hard translation gauges without guessing their penalty strength.
        from cctbx import sgtbx
        directions = sgtbx.structure_seminvariants(r.model.xray_structure.space_group()).select(discrete=False)
        jt = jac.as_dense_matrix().as_numpy_array()
        pm = r.model.xray_structure.parameter_map()
        for direction in directions.vectors_and_moduli():
            row = np.zeros(jt.shape[1])
            for entry in pm:
                if entry.site >= 0:
                    row[entry.site:entry.site + 3] = direction.v
            gauge = jt @ row
            if origin == "diagonal":
                gauge *= np.diag(n)[1:]
            gauge /= np.linalg.norm(gauge)
            n[1:, 1:] += np.outer(gauge, gauge) * np.max(np.diag(n)[1:])
    # Preserve D-50's existing structural units; a scale column must not change
    # its threshold. This experiment does not claim D-50/SHELXL equivalence.
    floor = max(np.diag(n)[1:]) * np.finfo(float).eps * (len(n) - 1)
    removed = np.flatnonzero(np.diag(n)[1:] < floor) + 1
    for i in removed:
        n[i, :] = 0
        n[:, i] = 0
        n[i, i] = floor
        rhs[i] = 0
    n[np.diag_indices(len(n))] *= 1 + damp / 1000
    if precision == "extended":
        scale = np.sqrt(np.diag(n))
        balanced = n / scale[:, None] / scale[None, :]
        delta = np.linalg.solve(balanced, rhs / scale) / scale
        inverse = np.linalg.inv(balanced) / scale[:, None] / scale[None, :]
    else:
        delta = np.linalg.solve(n, rhs)
        inverse = np.linalg.inv(n)
    n_data, p = len(o), len(delta)
    nf = n_data - r.fo_sq.n_bijvoet_pairs() if acentric and r.fo_sq.anomalous_flag() else n_data
    rss = float(w @ (o - k * y) ** 2)
    cov = inverse * rss / (nf - p)
    if origin == "project-before":
        _, projector = polar_projection(r)
        transform = np.eye(len(delta))
        transform[1:, 1:] = projector
        delta = transform @ delta
        cov = transform @ cov @ transform.T
    # Enforce that the single-pass weight convention is actually exercised.
    sig = r.fo_sq.sigmas().as_numpy_array()
    pw = (np.maximum(o, 0) + 2 * k0 * y) / 3
    expected_w = 1 / (sig ** 2 + (r.a * pw) ** 2 + r.b * k0 * pw)
    weight_error = float(np.max(abs(w / expected_w - 1)))
    if weight_error > 1e-10:
        raise RuntimeError("Weights were not formed at the input scale: %g" % weight_error)
    return delta, cov, k, dict(wr2=float(np.sqrt(rss / (w @ o ** 2))),
                              goof=float(np.sqrt(rss / (n_data - p))),
                              origin_matrix_max=float(np.max(abs(extra))),
                              weight_error=weight_error, removed=removed.tolist())


def values(r, osf):
    result = {key.upper().replace("U ", "U11 ", 1): value
              for key, value in base.initial_values(r, osf).items()}
    result.update({"FVAR %d" % number: value for number, value in r.free_variables().items()})
    return result


def torsion_metrics(r, labels):
    """Cartesian tangent length of the first H for each rotation parameter."""
    xs = r.model.xray_structure
    jt = r.reparametrisation.jacobian_transpose_matching_grad_fc().as_dense_matrix().as_numpy_array()
    atom_labels = [label.upper() for label in r._display_labels()]
    pm = xs.parameter_map()
    result = {}
    for i, label in enumerate(labels):
        if label.startswith("TORS "):
            entry = pm[atom_labels.index(label[5:])]
            tangent = xs.unit_cell().orthogonalize(tuple(jt[i, entry.site:entry.site + 3]))
            result[label] = float(np.linalg.norm(tangent))
    return result


def final_checks(r, directory, damp, full=True, origin="product", precision="double"):
    """Apply existing §2 value/su/statistic criteria to the probe's final model.

    Fourier output, WGHT proposals and formatting are outside this check.
    Raw model values are compared with the final .res (not five-digit cycle
    tables); su are compared with the final .lst atom table.
    """
    from cctbx import adptbx
    lst = shelxl.read_listing((directory / "t.lst").read_text(encoding="latin-1"))
    res = insfile.read((directory / "t.res").read_text(encoding="latin-1"))
    stats = r._statistics()
    result = compare.Comparison(directory.name)
    from types import SimpleNamespace
    compare._statistics(result, lst, SimpleNamespace(final=stats, refinement=r, cycles=[]))
    xs = r.stored_structure()
    if len(lst.atoms) != len(xs.scatterers()) or len(res.atoms) != len(xs.scatterers()):
        raise RuntimeError("Final atom counts differ")
    if full:
        _, covariance, _, _ = full_equations(r, r.scale, damp, origin=origin, precision=precision)
        jt = r.reparametrisation.jacobian_transpose_matching_grad_fc().as_dense_matrix().as_numpy_array()
        diag = np.diag(jt.T @ covariance[1:, 1:] @ jt)
        reciprocal = xs.unit_cell().reciprocal_parameters()[:3]
        su_by_atom = {}
        for i, e in enumerate(xs.parameter_map()):
            su = {}
            if e.site >= 0:
                su.update({c: float(np.sqrt(max(diag[e.site + j], 0))) for j, c in enumerate("xyz")})
            if e.u_iso >= 0:
                su["U"] = float(np.sqrt(max(diag[e.u_iso], 0)))
            if e.u_aniso >= 0:
                for j, (label, a, b) in enumerate(compare._USTAR_TO_CIF):
                    su[label] = float(np.sqrt(max(diag[e.u_aniso + j], 0)) / (reciprocal[a] * reciprocal[b]))
            if e.occupancy >= 0:
                su["occ"] = float(np.sqrt(max(diag[e.occupancy], 0)))
            su_by_atom[i] = su
    else:
        su_by_atom = compare.takanawa_su(r)
    distances = {}
    for i, (s, a, entry) in enumerate(zip(xs.scatterers(), res.atoms, lst.atoms)):
        if a.label.upper() != s.label.upper():
            raise RuntimeError("Final atom identities differ")
        if all(v is None for v in entry.su[:3]):
            distance = xs.unit_cell().distance(s.site, tuple(c.value(res.fvar) for c in a.site))
            distances[s.label] = float(distance)
            result.rows.append(compare.Row(s.label + " riding position", 0, distance, ".001 A", distance < .001))
        for j, c in enumerate(a.site):
            if c.kind == "free":
                compare._compare_value(result.rows, a.label + " " + "xyz"[j], c.p, s.site[j],
                                       entry.su[j], su_by_atom[i].get("xyz"[j]), 6)
        if a.is_isotropic:
            vals = [s.u_iso]
            names = ["U"]
        else:
            u = adptbx.u_star_as_u_cif(xs.unit_cell(), s.u_star)
            vals = [u[j] for j in (0, 1, 2, 5, 4, 3)]
            names = compare.U_NAMES
        for j, (c, value, label) in enumerate(zip(a.u, vals, names)):
            if c.kind == "free" and not c.is_riding_u:
                compare._compare_value(result.rows, a.label + " " + label, c.p, value,
                                       entry.su[4 + j], su_by_atom[i].get(label), 5)
    free_su = compare._free_variable_su(r.model, su_by_atom)
    for number, value in r.free_variables().items():
        key = "FVAR %d" % number
        _, s_su = lst.parameters[key]
        compare._compare_value(result.rows, key, res.fvar[number - 1], value, s_su, free_su[number], 5)
    return dict(failures=[asdict(row) for row in result.failures],
                judged=sum(row.ok is not None for row in result.rows),
                max_riding_distance=max(distances.values(), default=0),
                statistics=vars(stats))


def simulate(ins, hkl, observed, damp, limit, history="raw", acentric=True, origin="product",
             fvar_mode="standard", precision="double"):
    r = base.refinement(ins, hkl)
    k0 = r.model.ins.fvar[0] ** 2
    previous = np.zeros(r.n_parameters)
    previous_displayed = None
    previous_labels = None
    cycles = []
    for number, table in enumerate(observed, 1):
        initial = values(r, k0 ** .5)
        delta, cov, k, stats = full_equations(r, k0, damp, origin, acentric, precision)
        labels = [" ".join(pair).upper() for pair in r._parameter_names()]
        if previous_labels is not None and labels != previous_labels:
            raise RuntimeError("The independent-parameter identity changed between cycles")
        previous_labels = labels
        su = np.sqrt(np.diag(cov))
        fvar_indices = [i + 1 for i, label in enumerate(labels) if label.startswith("FVAR ")]
        limited = [i for i in range(1, len(delta))
                   if fvar_mode != "exclude-limit" or i not in fvar_indices]
        raw_max = float(np.max(abs(delta[limited]) / su[limited]))
        q = min(1, limit / raw_max) if raw_max else 1
        raw = q * delta
        applied = history_step(raw, previous)
        if fvar_mode == "fixed":
            applied[fvar_indices] = .75 * raw[fvar_indices]
        if origin == "project-after":
            _, projector = polar_projection(r)
            applied[1:] = projector @ applied[1:]
        jt = r.reparametrisation.jacobian_transpose_matching_grad_fc().as_dense_matrix().as_numpy_array()
        raw_displayed = jt.T @ raw[1:]
        if previous_displayed is None:
            previous_displayed = np.zeros_like(raw_displayed)
        display_applied = history_step(raw_displayed, previous_displayed)
        projected, *_ = np.linalg.lstsq(jt.T, display_applied, rcond=None)
        projection_error = float(np.max(abs(jt.T @ projected - display_applied)))
        if history == "display":
            applied[1:] = projected
        if history == "fixed":
            applied = .75 * raw
        next_k = k + applied[0]
        if next_k <= 0:
            raise RuntimeError("Intensity scale became nonpositive")
        # Save the linearized displayed shifts, before nonlinear reparameterization.
        displayed = {key.upper().replace("U ", "U11 ", 1): value for key, value in
                     base.displayed_step(r, np.r_[0, applied[1:]]).items()}
        predicted = {key: initial[key] + shift for key, shift in displayed.items() if key != "OSF"}
        predicted["OSF"] = next_k ** .5
        metrics = torsion_metrics(r, labels)
        predicted.update({label: float(applied[i + 1]) * metrics[label] for i, label in enumerate(labels)
                          if label.startswith("TORS ")})
        errors = {key: table["rows"][key][0] - value for key, value in predicted.items()
                  if key in table["rows"]}
        missing = sorted(set(table["rows"]) - set(predicted))
        ratios = applied / su
        # OSF's listed shift includes the once-optimized scale offset from k0.
        ratios[0] = (next_k ** .5 - k0 ** .5) / (su[0] / (2 * k ** .5))
        largest = int(np.argmax(abs(ratios[1:]))) + 1
        summary = dict(cycle=number, q=float(q), raw_max=raw_max,
                       max_value_error=max(abs(v) for key, v in errors.items() if key != "OSF"),
                       osf_error=errors["OSF"], compared=len(errors), printed=len(table["rows"]),
                       missing=missing, errors=errors,
                       predicted_mean_with_osf=float(np.mean(abs(ratios))),
                       predicted_mean_no_osf=float(np.mean(abs(ratios[1:]))),
                       predicted_max=float(ratios[largest]), predicted_label=labels[largest - 1],
                       predicted_osf_ratio=float(ratios[0]),
                       observed_mean=table["mean"], observed_max=table["maximum"],
                       observed_label=table["maximum_label"],
                       independent_labels=labels,
                       independent_raw=raw.tolist(), independent_applied=applied.tolist(),
                       independent_su=su.tolist(), **stats)
        summary["torsion_metrics"] = metrics
        summary["display_history_projection_error"] = projection_error
        if abs(ratios[0]) > abs(ratios[largest]):
            summary["predicted_max_with_osf"] = float(ratios[0])
            summary["predicted_label_with_osf"] = "OSF"
        else:
            summary["predicted_max_with_osf"] = float(ratios[largest])
            summary["predicted_label_with_osf"] = labels[largest - 1]
        # Every printed row has a declared classification, including torsion.
        summary["unmapped_non_torsion"] = [key for key in missing if not key.startswith("TORS ")]
        if summary["unmapped_non_torsion"]:
            raise RuntimeError("Unmapped printed parameters: %s" % summary["unmapped_non_torsion"])
        xs = r.model.xray_structure
        u_before = [tuple(s.u_star) for s in xs.scatterers()]
        r._u_iso_before = [s.u_iso for s in xs.scatterers()]
        r.reparametrisation.apply_shifts(flex.double(applied[1:]))
        r.reparametrisation.linearise()
        r.reparametrisation.store()
        r._limit_adps(u_before, flex.double(applied[1:]))
        previous = applied.copy() if history == "applied" else raw.copy()
        previous_displayed = raw_displayed.copy()
        k0 = next_k
        actual = values(r, k0 ** .5)
        summary["after_apply_max_error"] = max(abs(table["rows"][key][0] - value)
                                                for key, value in actual.items()
                                                if key in table["rows"] and key != "OSF")
        cycles.append(summary)
    r.scale = k0
    final_stats = r.evaluate(max_builds=500, tolerance=1e-13)
    return r, dict(cycles=cycles, final_statistics=vars(final_stats))


def run_case(name, output, damp, limit, count, variants=False, omit=False, reuse=False,
             origins=False, current_only=False):
    stripped_name = name.replace(":noh", "")
    ins, hkl = base.case_input(stripped_name)
    if ":noh" in name:
        parsed = insfile.read(ins)
        hydrogens = {atom.label.upper() for atom in parsed.atoms if atom.element.upper() in ("H", "D")}
        ins = "\n".join("\n".join(record.lines) for record in lexer.lex(ins)
                        if record.keyword != "AFIX" and (record.keyword or "").upper() not in hydrogens)
    directory = output / name.replace(":", "_") / ("omitted" if omit else "d%g_l%g" % (damp, limit))
    directory.mkdir(parents=True, exist_ok=True)
    extra = ["MORE 3"] + ([] if omit else ["DAMP %g %g" % (damp, limit)])
    ins = shelxl.edited(ins, drop={"DAMP", "MORE"}, ls_cycles=count, add=extra)
    if reuse:
        if ((directory / "t.ins").read_text(encoding="latin-1") != ins
                or (directory / "t.hkl").read_text(encoding="latin-1") != hkl):
            raise RuntimeError("Saved run input does not match the requested experiment")
    else:
        (directory / "t.ins").write_text(ins, encoding="latin-1")
        (directory / "t.hkl").write_text(hkl, encoding="latin-1")
    if not reuse:
        process = shelxl.run(directory.resolve(), "t", flags=("-t1",), mem="2g", timeout=300)
        (directory / "stdout.txt").write_text(process.stdout + process.stderr)
    lst = (directory / "t.lst").read_text(encoding="latin-1")
    observed = tables(lst)
    if len(observed) != count:
        raise RuntimeError("Expected %d cycle tables, found %d in %s" % (count, len(observed), directory))
    result = dict(case=name, damp=damp, limit=limit, omitted=omit,
                  shelxl_final=asdict(shelxl.read_listing(lst)), simulations={})
    if current_only:
        result = json.loads((directory / "result.json").read_text())
    modes = [("raw", True, "product")]
    if variants:
        modes += [("applied", True, "product"), ("fixed", True, "product"),
                  ("raw", False, "product"), ("display", True, "product")]
    if origins:
        modes += [("raw", True, "uniform"), ("raw", True, "diagonal")]
    if current_only:
        modes = []
    for history, acentric, origin in modes:
        fitted, simulation = simulate(ins, hkl, observed, damp, limit, history, acentric, origin)
        if history == "raw" and acentric and origin == "product":
            simulation["final_checks"] = final_checks(fitted, directory, damp)
        key = "%s_su%s_%s" % (history, acentric, origin)
        result["simulations"][key] = simulation
    current = base.refinement(ins, hkl)
    current.damping, current.limse = current.model.ins.damp
    current.evaluate()
    current.run(count)
    current.evaluate()
    current_values = values(current, current.scale ** .5)
    last_rows = observed[-1]["rows"]
    result["current_errors"] = {key: last_rows[key][0] - value for key, value in current_values.items()
                                if key in last_rows}
    result["current_statistics"] = vars(current._statistics())
    result["current_cycles"] = [dict(cycle=c.number, maximum=c.max_shift_over_su,
                                     mean=c.mean_shift_over_su) for c in current.cycles]
    result["current_final_checks"] = final_checks(current, directory, damp, full=False)
    (directory / "result.json").write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps(dict(case=name, directory=str(directory),
          simulations={key: dict(max_error=max(c["max_value_error"] for c in value["cycles"]),
                                 max_osf_error=max(abs(c["osf_error"]) for c in value["cycles"]),
                                 final_error=value["cycles"][-1]["max_value_error"])
                       for key, value in result["simulations"].items()})), flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cases", nargs="+")
    parser.add_argument("--output", type=Path, default=Path("out/shift"))
    parser.add_argument("--damp", type=float, default=.7)
    parser.add_argument("--limit", type=float, default=15)
    parser.add_argument("--cycles", type=int, default=10)
    parser.add_argument("--variants", action="store_true")
    parser.add_argument("--omit-damp", action="store_true")
    parser.add_argument("--reuse", action="store_true", help="Reanalyze the existing matching run")
    parser.add_argument("--origins", action="store_true", help="Test the two alternate polar gauges")
    parser.add_argument("--current-only", action="store_true", help="With --reuse, refresh only the product control")
    args = parser.parse_args()
    if args.current_only and not args.reuse:
        parser.error("--current-only requires --reuse")
    for case in args.cases:
        run_case(case, args.output, args.damp, args.limit, args.cycles,
                 args.variants, args.omit_damp, args.reuse, args.origins, args.current_only)


if __name__ == "__main__":
    main()
