"""Bounded follow-up of the predeclared polar and FVAR hypotheses.

No product code is patched. Use --reference for an exactly matching saved
SHELXL run, or --reuse for a reference saved by this script. Raw artifacts
and downloaded COD data stay under out/.
"""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

import probe_shift_cycles as cycles
from takanawa.dev import cifref, shelxl
from takanawa.shelx import insfile, lexer


def input_text(name, count, damp, limit):
    source = name.replace(":noh", "")
    if source.startswith("cif@"):
        deposit = cifref.read_deposit(Path(source[4:]))
        text = shelxl.edited(deposit.res_text, drop=cycles.base.scenarios.OUTPUT_ONLY,
                             ls_cycles=count)
        text = shelxl.with_disp(text, {el: (0., 0.) for el in insfile.read(text).sfac})
        hkl = deposit.hkl_text
    else:
        text, hkl = cycles.base.case_input(source)
    if ":noh" in name:
        parsed = insfile.read(text)
        hydrogens = {a.label.upper() for a in parsed.atoms if a.element.upper() in ("H", "D")}
        text = "\n".join("\n".join(r.lines) for r in lexer.lex(text)
                         if r.keyword != "AFIX" and (r.keyword or "").upper() not in hydrogens)
    text = shelxl.edited(text, drop={"DAMP", "MORE"}, ls_cycles=count,
                         add=["MORE 3", "DAMP %g %g" % (damp, limit)])
    return text, hkl


def run(name, output, count, damp, limit, group, reference=None, reuse=False):
    text, hkl = input_text(name, count, damp, limit)
    label = name.replace(":", "_").replace("/", "_").replace("@", "file-")
    output = output / label / ("d%g_l%g" % (damp, limit))
    output.mkdir(parents=True, exist_ok=True)
    if reference is None:
        reference = output / "reference"
    reference.mkdir(parents=True, exist_ok=True)
    if reuse or (reference / "t.lst").exists():
        if ((reference / "t.ins").read_text(encoding="latin-1") != text
                or (reference / "t.hkl").read_text(encoding="latin-1") != hkl):
            raise RuntimeError("Saved input differs from the requested case")
    else:
        (reference / "t.ins").write_text(text, encoding="latin-1")
        (reference / "t.hkl").write_text(hkl, encoding="latin-1")
        proc = shelxl.run(reference.resolve(), "t", flags=("-t1",), mem="2g", timeout=300)
        (reference / "stdout.txt").write_text(proc.stdout + proc.stderr)
        if proc.returncode:
            raise RuntimeError("SHELXL failed: %s" % reference)
    observed = cycles.tables((reference / "t.lst").read_text(encoding="latin-1"))
    if len(observed) != count:
        raise RuntimeError("Unexpected cycle count: %s" % reference)
    modes = [("baseline", "product", "standard", "double")]
    if group in ("polar", "all"):
        modes += [("P1", "z4", "standard", "double"),
                  ("P2", "project-before", "standard", "double"),
                  ("P3", "project-after", "standard", "double")]
    if group in ("fvar", "all"):
        modes += [("F1", "product", "fixed", "double"),
                  ("F2", "product", "exclude-limit", "double"),
                  ("F3", "product", "standard", "extended")]
    result = dict(case=name, cycles=count, damp=damp, limit=limit,
                  ins_sha256=hashlib.sha256(text.encode("latin-1")).hexdigest(),
                  hkl_sha256=hashlib.sha256(hkl.encode("latin-1")).hexdigest(),
                  reference=str(reference), modes={})
    summaries = {}
    for key, origin, fvar, precision in modes:
        fitted, report = cycles.simulate(text, hkl, observed, damp, limit,
                                        origin=origin, fvar_mode=fvar, precision=precision)
        report["final_checks"] = cycles.final_checks(fitted, reference, damp,
                                                      origin=origin, precision=precision)
        result["modes"][key] = report
        cs = report["cycles"]
        summary = dict(max_error=max(c["max_value_error"] for c in cs),
                       max_z_error=max((abs(v) for c in cs for k, v in c["errors"].items()
                                        if k.startswith("Z ")), default=0),
                       max_other_error=max((abs(v) for c in cs for k, v in c["errors"].items()
                                            if not k.startswith(("Z ", "TORS ")) and k != "OSF"), default=0),
                       max_fvar_error=max((abs(v) for c in cs for k, v in c["errors"].items()
                                           if k.startswith("FVAR ")), default=0),
                       final_fvar_error={k: v for k, v in cs[-1]["errors"].items() if k.startswith("FVAR ")},
                       final_failures=len(report["final_checks"]["failures"]),
                       final_judged=report["final_checks"]["judged"],
                       min_q=min(c["q"] for c in cs),
                       missing=sum(len(c["missing"]) for c in cs))
        summaries[key] = summary
        result["summary"] = summaries
        (output / "result.json").write_text(json.dumps(result, indent=2) + "\n")
        print(json.dumps(dict(case=name, mode=key, **summary)), flush=True)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cases", nargs="+")
    parser.add_argument("--group", choices=("polar", "fvar", "all"), required=True)
    parser.add_argument("--output", type=Path, default=Path("out/shift/resume"))
    parser.add_argument("--cycles", type=int, default=10)
    parser.add_argument("--damp", type=float, default=.7)
    parser.add_argument("--limit", type=float, default=15)
    parser.add_argument("--reference", type=Path)
    parser.add_argument("--reuse", action="store_true")
    args = parser.parse_args()
    if args.reference and len(args.cases) != 1:
        parser.error("--reference is for one case")
    for case in args.cases:
        run(case, args.output, args.cycles, args.damp, args.limit,
            args.group, args.reference, args.reuse)


if __name__ == "__main__":
    main()
