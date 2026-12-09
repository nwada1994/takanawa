"""Compare printed SHELXL shifts with a full OSF Gauss-Newton step.

Run with PYTHONPATH=src and the project's Python. Outputs stay under out/.
Only public smtbx APIs and observed SHELXL text are used.
"""

from __future__ import annotations

import argparse
import json
import os
from pathlib import Path
import re
import sys

for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ[key] = "1"

import numpy as np
from cctbx import adptbx

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "tests" / "shelxl"))
import probe
import npd_scenarios as scenarios
from takanawa import reflections
from takanawa.dev import shelxl
from takanawa.refine import Refinement
from takanawa.shelx import build


def refinement(ins, hkl):
    model = build.build(ins)
    raw = reflections.read_hklf4(hkl, build.crystal_symmetry(model.ins))
    fo, _ = reflections.prepare(raw, model.wavelength, reflections.options_for(model))
    return Refinement(model, fo, may_parallelise=False)


def coordinates(ins, amplitude, seed=28):
    """Move independent atomic sites by seeded Cartesian normal offsets."""
    model = build.build(ins)
    uc = model.xray_structure.unit_cell()
    rng = np.random.default_rng(seed)
    changed = {}
    for atom in model.ins.atoms:
        if atom.afix or atom.element.upper() in ("H", "D"):
            continue
        changed[atom.label.upper()] = uc.fractionalize(tuple(rng.normal(0, amplitude, 3)))
    lines = []
    for line in ins.split("\n"):
        words = line.split()
        if words and words[0].upper() in changed:
            delta = changed[words[0].upper()]
            words[2:5] = ["%.9f" % (float(v) + d) for v, d in zip(words[2:5], delta)]
            line = " ".join(words)
        lines.append(line)
    return "\n".join(lines)


def case_input(name):
    if name.startswith("@"):
        path = Path(name[1:])
        return path.read_text(encoding="latin-1"), path.with_suffix(".hkl").read_text(encoding="latin-1")
    if name == "probe-simple":
        def stripped(text):
            text = "\n".join(line for line in text.split("\n")
                             if not line.startswith(("AFIX", "H3", "O2", "PART")))
            return text.replace("FVAR 1.0 0.6", "FVAR 1.0")
        return stripped(probe.npd_ins_text(1)), probe.hkl_text(stripped(probe.ins_text(1)))
    if name == "probe-noh":
        def stripped(text):
            return "\n".join(line for line in text.split("\n")
                             if not line.startswith(("AFIX", "H3")))
        return stripped(probe.npd_ins_text(1)), probe.hkl_text(stripped(probe.ins_text(1)))
    if name == "probe":
        return probe.npd_ins_text(1), probe.npd_hkl_text()
    bits = name.split(":")
    ins, hkl = scenarios.base(bits[0])
    if len(bits) > 1:
        if bits[1] == "swap":
            ins = swap_existing(ins, bits[2], bits[3])
        elif bits[1] == "swap-old":
            ins = scenarios.swap_element(ins, bits[2], bits[3])
        else:
            ins = coordinates(ins, float(bits[1]))
    return ins, hkl


def swap_existing(ins, old, new):
    """Change atom indices, retaining distinct SFAC entries and explicit DISP.

    Replacing an SFAC name by an already present name duplicates the entry.
    SHELXL's DISP $element then need not reach both copies. Keep the unused
    old SFAC instead; the matrix does not depend on UNIT or unused entries.
    """
    model = build.build(ins)
    elements = [e.upper() for e in model.ins.sfac]
    old_index, new_index = elements.index(old.upper()) + 1, elements.index(new.upper()) + 1
    labels = {a.label.upper() for a in model.ins.atoms if a.sfac == old_index}
    lines = []
    for line in ins.split("\n"):
        words = line.split()
        if words and words[0].upper() in labels:
            words[1] = str(new_index)
            line = " ".join(words)
        elif words and words[0].upper() == "UNIT":
            amounts = list(map(float, words[1:]))
            amounts[new_index - 1] += amounts[old_index - 1]
            amounts[old_index - 1] = 0
            line = "UNIT " + " ".join("%g" % v for v in amounts)
        lines.append(line)
    return "\n".join(lines)


def equations(ins, hkl, osf=None):
    r = refinement(ins, hkl)
    if not r.model.xray_structure.space_group().is_centric():
        raise NotImplementedError("This probe does not add polar-origin restraints or acentric su factors")
    r.evaluate(max_builds=500, tolerance=1e-13)
    k = r.scale if osf is None else osf ** 2
    s = k ** 0.5
    jac = r.reparametrisation.jacobian_transpose_matching_grad_fc()
    linear = r.ls.one_h_linearisation
    design, obs = [], []
    for h in r.fo_sq.indices():
        linear.linearise(h)
        design.append((jac * linear.grad_observable).as_numpy_array().copy())
        obs.append(linear.observable)
    d, y = np.array(design), np.array(obs)
    o = r.fo_sq.data().as_numpy_array()
    sig = r.fo_sq.sigmas().as_numpy_array()
    p = (np.maximum(o, 0) + 2 * k * y) / 3
    w = 1 / (sig ** 2 + (r.a * p) ** 2 + r.b * k * p)
    a = np.column_stack((2 * s * y, k * d))
    n, b = a.T @ (w[:, None] * a), a.T @ (w * (o - k * y))
    step = np.linalg.solve(n, b)
    cov = np.linalg.inv(n) * (w @ ((o - k * y) ** 2)) / (len(o) - len(step))
    # The Schur complement and the extra rank-one term are measured independently.
    c = w @ (y * y)
    v, z = d.T @ (w * y), d.T @ (w * (o - k * y))
    schur = k * k * (d.T @ (w[:, None] * d) - np.outer(v, v) / c)
    sep = np.linalg.solve(schur + np.outer(z, z) / c, k * z)
    factor = float(sep @ step[1:] / (step[1:] @ step[1:]))
    # Exercise the current product's BLAS-3 build, independently of the full GN.
    r.ls.build_up()
    product_w = r.ls.weights.as_numpy_array()
    product_k = r.ls.scale_factor()
    product_c = product_w @ (y * y)
    product_v = d.T @ (product_w * y)
    product_z = d.T @ (product_w * (o - product_k * y))
    product_a = product_w @ (o * o)
    expected_n = (product_k ** 2 * (d.T @ (product_w[:, None] * d)
                  - np.outer(product_v, product_v) / product_c)
                  + np.outer(product_z, product_z) / product_c) / product_a
    expected_b = product_k * product_z / product_a
    actual_n = r.ls.normal_matrix_packed_u().matrix_packed_u_as_symmetric().as_numpy_array()
    actual_b = r.ls.opposite_of_gradient().as_numpy_array()
    product_check = dict(normal_relative=float(np.max(abs(actual_n - expected_n)) / np.max(abs(expected_n))),
                         rhs_relative=float(np.max(abs(actual_b - expected_b)) / np.max(abs(expected_b))))
    if max(product_check.values()) > 1e-10:
        raise RuntimeError("The independent equations differ from the product: %s" % product_check)
    return r, dict(osf=s, step=step, normal=n, cov=cov, design=d,
                   obs=y, fo=o, weights=w, smtbx_factor=factor, product_check=product_check)


def printed_shifts(lst):
    result = {}
    active = False
    for line in lst.splitlines():
        if line.strip().startswith("N      value        esd"):
            active = True
            continue
        if active and "Mean shift/esd" in line:
            break
        if active:
            m = re.match(r"\s+\d+\s+([-\d.]+)\s+([-\d.]+)\s+([-\d.]+)\s+(.*?)\s*$", line)
            if m:
                value, esd, ratio = map(float, m.groups()[:3])
                result[" ".join(m.group(4).split()).upper()] = (value, esd, ratio * esd)
    return result


def displayed_step(r, step):
    jac = r.reparametrisation.jacobian_transpose_matching_grad_fc()
    dense = jac.as_dense_matrix().as_numpy_array()
    full = dense.T @ step[1:]
    xs = r.model.xray_structure
    pm = xs.parameter_map()
    result = {"OSF": float(step[0])}
    labels = r._display_labels()
    for i, atom in enumerate(xs.scatterers()):
        entry = pm[i]
        label_name = labels[i]
        if entry.site >= 0:
            for j, label in enumerate(("x", "y", "z")):
                result[label + " " + label_name] = float(full[entry.site + j])
        if entry.u_aniso >= 0:
            u = adptbx.u_star_as_u_cif(xs.unit_cell(), tuple(full[entry.u_aniso:entry.u_aniso + 6]))
            for j, label in enumerate(("U11", "U22", "U33", "U12", "U13", "U23")):
                result[label + " " + label_name] = float(u[j])
        if entry.u_iso >= 0:
            result["U " + label_name] = float(full[entry.u_iso])
    for number, link in r.model.free_variable_links.items():
        entry = pm[link.scatterer]
        result["FVAR %d" % number] = float(full[entry.occupancy] / link.a)
    return result


def initial_values(r, osf):
    """Values in the same units as the cycle table, before its ADP bounds."""
    result = {"OSF": osf}
    xs = r.model.xray_structure
    for label_name, atom in zip(r._display_labels(), xs.scatterers()):
        for label, value in zip(("x", "y", "z"), atom.site):
            result[label + " " + label_name] = value
        if atom.flags.use_u_aniso():
            u = adptbx.u_star_as_u_cif(xs.unit_cell(), atom.u_star)
            for label, value in zip(("U11", "U22", "U33", "U12", "U13", "U23"), u):
                result[label + " " + label_name] = value
        else:
            result["U " + label_name] = atom.u_iso
    for number in r.model.free_variable_links:
        result["FVAR %d" % number] = r.model.ins.fvar[number - 1]
    return result


def compare(predicted, printed, initial):
    rows = []
    for original_key, gn in predicted.items():
        key = original_key.upper()
        if key not in printed or abs(gn) < 1e-7:
            continue
        value, esd, listed_shift = printed[key]
        shift = value - initial[original_key]
        # SHELXL refines an intensity scale and reports its square root.
        # Exclude OSF from the linear fit and retain it as a diagnostic.
        if key == "OSF":
            continue
        rows.append(dict(parameter=key, gn=gn, shift=shift, esd=esd,
                         ratio=shift / gn))
    # The printed values have five decimal places. Fit in printed units.
    x = np.array([row["gn"] for row in rows])
    y = np.array([row["shift"] for row in rows])
    factor = float(x @ y / (x @ x))
    error = np.abs(y - factor * x)
    return dict(factor=factor, max_print_error=float(max(error)),
                rms_print_error=float(np.sqrt(np.mean(error ** 2))), rows=rows)


def shelxl_step(eq, damp=0):
    """Full GN at the once-optimized scale, keeping the input-scale weights."""
    w, o, y = eq["weights"], eq["fo"], eq["obs"]
    k = float((w @ (o * y)) / (w @ (y * y)))
    s = k ** .5
    design = np.column_stack((2 * s * y, k * eq["design"]))
    n = design.T @ (w[:, None] * design)
    n[np.diag_indices(len(n))] *= 1 + damp / 1000
    rhs = design.T @ (w * (o - k * y))
    step = np.linalg.solve(n, rhs)
    goof_sq = (eq["weights"] @ ((eq["fo"] - k * eq["obs"]) ** 2)
               / (len(eq["fo"]) - len(step)))
    cov = np.linalg.inv(n) * goof_sq
    return step, cov, k


def candidate(r, eq, damp, limse, printed, initial):
    """Test the first-cycle 3/4 factor after the raw shift/esd limit."""
    step, cov, k = shelxl_step(eq, damp)
    s = k ** .5
    maximum = float(max(abs(step[1:]) / np.sqrt(np.diag(cov)[1:])))
    multiplier = .75 * min(1, limse / maximum)
    predicted = displayed_step(r, step * multiplier)
    errors = {key: printed[key.upper()][0] - initial[key] - shift
              for key, shift in predicted.items() if key.upper() in printed and key != "OSF"}
    osf = s * np.sqrt(1 + multiplier * 2 * step[0] / s)
    return dict(multiplier=multiplier, equation_scale=k,
                atomic_factor_at_input_scale=multiplier * eq["osf"] ** 2 / k,
                raw_max_shift_esd=maximum,
                max_value_error=max(abs(v) for v in errors.values()),
                outside_rounding=sum(abs(v) > 5e-6 for v in errors.values()),
                compared=len(errors), osf_prediction=float(osf),
                osf_error=float(printed["OSF"][0] - osf))


def run_case(name, output, variants, bloc=False, osf_factor=1):
    ins, hkl = case_input(name)
    r, eq = equations(ins, hkl)
    ins = scenarios.with_osf(ins, eq["osf"] * osf_factor)
    # Use exactly the rounded FVAR that SHELXL reads.
    r, eq = equations(ins, hkl, osf=float(re.search(r"^FVAR\s+(\S+)", ins, re.M).group(1)))
    predicted = displayed_step(r, eq["step"])
    initial = initial_values(r, eq["osf"])
    base = output / name.replace(":", "_").replace("/", "_").replace("@", "restart-")
    base.mkdir(parents=True, exist_ok=True)
    result = dict(case=name, osf=eq["osf"], smtbx_factor=eq["smtbx_factor"],
                  product_check=eq["product_check"],
                  gn_max_shift_esd=float(max(abs(eq["step"]) / np.sqrt(np.diag(eq["cov"])))),
                  gn_osf_relative=float(eq["step"][0] / eq["osf"]), variants=[])
    for damp, limse in variants:
        directory = base / ("d%s_l%s" % (damp, limse))
        directory.mkdir(parents=True, exist_ok=True)
        extra = ["DAMP %s %s" % (damp, limse), "MORE 3"]
        if bloc:
            extra.append("BLOC 1 -1")
        text = shelxl.edited(ins, drop={"DAMP", "MORE"}, ls_cycles=1, add=extra)
        (directory / "t.ins").write_text(text, encoding="latin-1")
        (directory / "t.hkl").write_text(hkl, encoding="latin-1")
        proc = shelxl.run(directory.resolve(), "t", flags=("-t1",), mem="2g", timeout=180)
        (directory / "stdout.txt").write_text(proc.stdout + proc.stderr)
        lst = (directory / "t.lst").read_text(encoding="latin-1")
        printed = printed_shifts(lst)
        if not printed:
            raise RuntimeError("No cycle table: " + str(directory))
        match = compare(predicted, printed, initial)
        match["osf_value"] = printed["OSF"][0]
        match["osf_intensity_factor"] = float((printed["OSF"][0] ** 2 - eq["osf"] ** 2)
                                                   / (2 * eq["osf"] * eq["step"][0]))
        match["candidate"] = candidate(r, eq, damp, limse, printed, initial)
        result["variants"].append(dict(damp=damp, limse=limse, **match))
        (base / "result.json").write_text(json.dumps(result, indent=2) + "\n")
        print(json.dumps(dict(case=name, damp=damp, limse=limse,
                             **{k: v for k, v in match.items() if k != "rows"})), flush=True)
    np.savez(base / "equations.npz", **{k: v for k, v in eq.items() if isinstance(v, np.ndarray)})
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cases", nargs="+", help="probe or COD[:amplitude] or COD:swap:old:new")
    parser.add_argument("--output", type=Path, default=Path("out/i28"))
    parser.add_argument("--variants", default="0.0005:15,0.0005:1000")
    parser.add_argument("--bloc", action="store_true", help="Request the BLOC control")
    parser.add_argument("--osf-factor", type=float, default=1)
    args = parser.parse_args()
    variants = [tuple(map(float, v.split(":"))) for v in args.variants.split(",")]
    for case in args.cases:
        run_case(case, args.output, variants, args.bloc, args.osf_factor)


if __name__ == "__main__":
    main()
