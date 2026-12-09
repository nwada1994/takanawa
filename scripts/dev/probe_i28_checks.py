"""Line-objective and within-job history controls for the I-28 shift probe."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import re

import probe_i28_scale as probe
import numpy as np
from cctbx.array_family import flex
from takanawa.dev import shelxl


def read_input(directory):
    ins = (directory / "t.ins").read_text(encoding="latin-1")
    hkl = (directory / "t.hkl").read_text(encoding="latin-1")
    osf = float(re.search(r"^FVAR\s+(\S+)", ins, re.M).group(1))
    return ins, hkl, osf


def line_objectives(directory):
    ins, hkl, osf = read_input(directory)
    _, eq = probe.equations(ins, hkl, osf=osf)
    rows = []
    for alpha in (0, .1, .25, .5, .6, .7, .75, .8, .9, 1, 1.1, 1.25):
        r = probe.refinement(ins, hkl)
        r.reparametrisation.apply_shifts(flex.double(alpha * eq["step"][1:]))
        r.reparametrisation.linearise()
        r.reparametrisation.store()
        r.ls.build_up(objective_only=True)
        y = r.ls.fc_sq.data().as_numpy_array()
        k = osf ** 2 + alpha * 2 * osf * eq["step"][0]
        p = (np.maximum(eq["fo"], 0) + 2 * k * y) / 3
        sig = r.fo_sq.sigmas().as_numpy_array()
        w = 1 / (sig ** 2 + (r.a * p) ** 2 + r.b * k * p)
        residual = (eq["fo"] - k * y) ** 2
        optimal_k = (eq["weights"] @ (eq["fo"] * y)) / (eq["weights"] @ (y * y))
        rows.append(dict(alpha=alpha,
            fixed_weights=float(eq["weights"] @ residual),
            updated_weights=float(w @ residual),
            wr2=float(np.sqrt((w @ residual) / (w @ (eq["fo"] ** 2)))),
            optimized_scale_fixed_weights=float(eq["weights"] @ ((eq["fo"] - optimal_k * y) ** 2))))
    return rows


def history(directory, output):
    """Compare the second cycle of one job with a fresh job at rounded cycle 1."""
    ins, hkl, osf = read_input(directory)
    damp, limit = map(float, re.search(r"^DAMP\s+(\S+)\s+(\S+)", ins, re.M).groups())
    if damp != 0:
        # The continuous run below uses DAMP 0, and the first-cycle prediction has no
        # diagonal damping, so a saved t.res from another DAMP is not its first cycle.
        raise ValueError("history needs a first cycle run with DAMP 0, got DAMP %g" % damp)
    first_r, first_eq = probe.equations(ins, hkl, osf=osf)
    first_step, first_cov, _ = probe.shelxl_step(first_eq)
    first_limit = min(1, limit / max(abs(first_step[1:]) / np.sqrt(np.diag(first_cov)[1:])))
    first_step *= first_limit
    previous = {key.upper(): val for key, val in probe.displayed_step(first_r, first_step).items()}
    result = {}
    second_input = (directory / "t.res").read_text(encoding="latin-1")
    second_osf = float(re.search(r"^FVAR\s+(\S+)", second_input, re.M).group(1))
    r, eq = probe.equations(second_input, hkl, osf=second_osf)
    initial = probe.initial_values(r, second_osf)
    predicted = probe.displayed_step(r, eq["step"])
    current_step, current_cov, _ = probe.shelxl_step(eq)
    current_limit = min(1, limit / max(abs(current_step[1:]) / np.sqrt(np.diag(current_cov)[1:])))
    current_step *= current_limit
    current = {key.upper(): val for key, val in probe.displayed_step(r, current_step).items()}
    for name, text, cycles in (("continuous", ins, 2), ("restart", second_input, 1)):
        work = output / name
        work.mkdir(parents=True, exist_ok=True)
        text = shelxl.edited(text, drop={"DAMP", "MORE", "BLOC"}, ls_cycles=cycles,
                             add=["DAMP 0 %g" % limit, "MORE 3"])
        (work / "t.ins").write_text(text, encoding="latin-1")
        (work / "t.hkl").write_text(hkl, encoding="latin-1")
        process = shelxl.run(work.resolve(), "t", flags=("-t1",), mem="2g", timeout=180)
        (work / "stdout.txt").write_text(process.stdout + process.stderr)
        lst = (work / "t.lst").read_text(encoding="latin-1")
        # Each tail starts with its own cycle table, so select the last cycle.
        tables = lst.split("N      value        esd")
        printed = probe.printed_shifts("N      value        esd" + tables[-1])
        result[name] = probe.compare(predicted, printed, initial)
        errors, multipliers = {}, {}
        for key, old in initial.items():
            label = key.upper()
            if label not in printed or label not in current or label == "OSF":
                continue
            raw = current[label]
            if abs(raw) < 1e-12:
                continue
            multiplier = float(np.clip(.75 + .25 * previous.get(label, 0) / raw, .5, 1))
            shift = multiplier * raw if name == "continuous" else .75 * raw
            errors[label] = printed[label][0] - old - shift
            multipliers[label] = multiplier
        result[name]["history_candidate"] = dict(max_value_error=max(abs(v) for v in errors.values()),
            rms_value_error=float(np.sqrt(np.mean(np.array(list(errors.values())) ** 2))),
            multipliers=multipliers, errors=errors,
            compared=len(errors), first_limit=float(first_limit), current_limit=float(current_limit))
    return result


def summarize(directory):
    rows = []
    for path in sorted(directory.rglob("t.lst")):
        ins, hkl, s = read_input(path.parent)
        match = re.search(r"^DAMP\s+(\S+)\s+(\S+)", ins, re.M)
        damp, limit = map(float, match.groups())
        r, eq = probe.equations(ins, hkl, osf=s)
        printed = probe.printed_shifts(path.read_text(encoding="latin-1"))
        rows.append(dict(path=str(path), smtbx_factor=eq["smtbx_factor"],
                         **probe.candidate(r, eq, damp, limit, printed, probe.initial_values(r, s))))
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=("line", "history", "summary"))
    parser.add_argument("directory", type=Path, help="A completed first-cycle probe directory")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.parent.mkdir(parents=True, exist_ok=True)
    if args.mode == "line":
        result = line_objectives(args.directory)
    elif args.mode == "summary":
        result = summarize(args.directory)
    else:
        result = history(args.directory, args.output.with_suffix(""))
    args.output.write_text(json.dumps(result, indent=2) + "\n")
    if args.mode == "history":
        result = {key: {k: ({a: b for a, b in v.items() if a not in ("errors", "multipliers")}
                           if k == "history_candidate" else v)
                       for k, v in value.items() if k != "rows"} for key, value in result.items()}
    print(json.dumps(result, indent=2), flush=True)


if __name__ == "__main__":
    main()
