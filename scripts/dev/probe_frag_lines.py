"""What shelxl does with the instructions written inside a FRAG ... FEND block (step 13, stage 2).

Run from the worktree with PYTHONPATH=src and the main checkout's Python:

    PYTHONPATH=src ~/claude/takanawa/env/bin/python \
        scripts/dev/probe_frag_lines.py [--case NAME ...]

Each case is written twice in tests/shelxl/probe.py's structure, each time with an
unused FRAG block (fragment atoms only) before HKLF:

- "frag": the instruction is inside the FRAG block;
- "out":  the same instruction is outside the block, before HKLF;
- "base": the FRAG block alone (the reference for "frag").

Effect inside  = the shelxl output of "frag" differs from "base".
Effect outside = the shelxl output of "out" differs from "base".

The output of each run is compared as the .res and .lst text with the lines
that change from run to run (date, time, file names, the run header) removed.
Outputs go to out/frag-lines/<case>/<variant>/ (outside git) with summary.json.
shelxl runs one at a time (the project lock, -t1, SHELXL_MEM=2g).
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import re
import sys
from pathlib import Path

for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ[key] = "1"

from takanawa.dev import shelxl

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "tests/shelxl"))
import probe  # noqa: E402
import run_helpers  # noqa: E402

FRAG_BLOCK = [
    "FRAG 17 1 1 1 90 90 90",
    "Cf1 1 0.20000 0.30000 0.40000 11.0 0.030",
    "Cf2 1 0.25000 0.35000 0.45000 11.0 0.030",
    "FEND",
]

# name -> the instruction lines (each placed inside or outside the FRAG block)
CASES = {
    "ls0": ["L.S. 0"],
    "wght": ["WGHT 0.1"],
    "omit": ["OMIT 1 0 0"],
    "shel": ["SHEL 999 1.2"],
    "dfix_16": ["DFIX 1.6 C1 C2"],
    "dfix_215": ["DFIX 21.5 C1 C2"],
    "same": ["SAME C1 C2"],
    "sadi": ["SADI C1 C2 C2 C3"],
    "fmap_garbage": ["FMAP 2 garbage"],
    "acta": ["ACTA"],
    # an atom named as one outside (C1); "out" then has the same name twice
    "dup_name": ["C1 1 0.10000 0.20000 0.30000 11.0 0.02"],
}

# lines that change from run to run
VOLATILE = re.compile(r"(date|time|elapsed|started|finished|created by|Filename|\.ins|\.hkl|\.res|\.lst|\.cif|\.fcf"
                      r"|Total|Program|copyright|version|hostname|cpu|Memory|processor)",
                      re.I)


def make(variant, lines):
    """variant "base": the FRAG block alone; "frag": the lines inside it; "out": the lines
    before HKLF, outside it."""
    head, tail = probe.ins_text(ls_cycles=8).split("HKLF 4\n", 1)
    block = FRAG_BLOCK[:-1] + (lines if variant == "frag" else []) + FRAG_BLOCK[-1:]
    outside = lines if variant == "out" else []
    body = head + "\n".join(block + outside) + "\n"
    return body + "HKLF 4\n" + tail


def normalise(text):
    kept = [line.rstrip() for line in text.splitlines() if not VOLATILE.search(line)]
    return "\n".join(kept).strip() + "\n"


def digest(text):
    return hashlib.sha256(text.encode("latin-1")).hexdigest()[:16]


def run_variant(out_dir, name, variant, text, hkl):
    directory = out_dir / name / variant
    directory.mkdir(parents=True, exist_ok=True)
    for path in directory.glob("t.*"):
        path.unlink()
    (directory / "t.ins").write_text(text, encoding="latin-1")
    (directory / "t.hkl").write_text(hkl, encoding="latin-1")
    result = shelxl.run(directory.resolve(), "t", flags=("-t1",), mem="2g", timeout=600)
    stdout = result.stdout + result.stderr
    (directory / "stdout.txt").write_text(stdout)
    res = (directory / "t.res").read_text(encoding="latin-1") if (directory / "t.res").exists() else ""
    lst = (directory / "t.lst").read_text(encoding="latin-1") if (directory / "t.lst").exists() else ""
    info = dict(returncode=result.returncode,
                finished="Total elapsed time:" in stdout,
                diagnostics=[s.strip() for s in stdout.splitlines() if "**" in s][:5],
                res_digest=digest(normalise(res)) if res.strip() else None,
                lst_digest=digest(normalise(lst)) if lst.strip() else None,
                cycles=len(re.findall(r"Max\. shift", lst)),
                restraint_rows=len(re.findall(r"\b(DFIX|DANG|SADI|SAME)\b", lst)),
                lst_lines=len(lst.splitlines()))
    (directory / "info.json").write_text(json.dumps(info, indent=2) + "\n")
    return info


# the boundaries of the block and the lines a FRAG may hold: each is the block with the given
# lines (atoms Cf1 and Cf2 around them), and "base" is the block with the atoms alone
FRAG_HEAD = "FRAG 17 1 1 1 90 90 90"
CF1 = "Cf1 1 0.20000 0.30000 0.40000 11.0 0.030"
CF2 = "Cf2 1 0.25000 0.35000 0.45000 11.0 0.030"
BOUNDARY = {
    "base": [CF1, CF2],
    "hkl_in_frag": None,      # HKLF inside the block, then END
    "nested_frag": None,      # FRAG 18 ... FEND inside the block
    "afix0_before": ["AFIX 0", CF1, CF2],
    "afix0_after": [CF1, "AFIX 0", CF2],
    "afix23_before": ["AFIX 23", CF1, CF2],
    "afix23_after": [CF1, "AFIX 23", CF2],
    "part1": ["PART 1", CF1, CF2],
    "resi_lig": ["RESI 1 LIG", CF1, CF2],
    "rem": ["REM something", CF1, CF2],
    "blank": ["", CF1, "", CF2],
    "no_fend": "no_fend",     # no FEND: the block runs on to HKLF
}


def boundary_text(name, head, tail):
    if name == "hkl_in_frag":
        return head + "\n".join([FRAG_HEAD, CF1, "HKLF 4", "FEND", "END", ""])
    if name == "nested_frag":
        return head + "\n".join([FRAG_HEAD, CF1, "FRAG 18 1 1 1 90 90 90", "Cf3 1 0.1 0.1 0.1 11.0 0.03",
                                  "FEND", CF2, "FEND"]) + "\nHKLF 4\nEND\n"
    if name == "no_fend":
        return head + "\n".join([FRAG_HEAD, CF1, CF2, "HKLF 4", "END", ""])
    return head + "\n".join([FRAG_HEAD] + BOUNDARY[name] + ["FEND"]) + "\nHKLF 4\nEND\n"


def boundary(output, hkl):
    head, tail = probe.ins_text(ls_cycles=8).split("HKLF 4\n", 1)
    base = None
    for name in BOUNDARY:
        text = boundary_text(name, head, tail)
        info = run_variant(output, "boundary", name, text, hkl)
        if name == "base":
            base = info["res_digest"]
        print(json.dumps({name: info["diagnostics"], "res": info["res_digest"],
                          "cycles": info["cycles"], "returncode": info["returncode"]},
                         ensure_ascii=False), flush=True)
    print(json.dumps({"base_res": base}), flush=True)


def read_run(directory):
    """What a saved run left: the .res and .lst text (empty when shelxl wrote none), the diagnostics
    and the input lines (for the echo in the .lst)."""
    def text(name):
        path = directory / name
        return path.read_text(encoding="latin-1") if path.exists() else ""
    info = json.loads((directory / "info.json").read_text())
    return dict(res=text("t.res"), lst=text("t.lst"), ins=text("t.ins"),
                diagnostics=info["diagnostics"], finished=info["finished"])


def model_of(run):
    """The numbers a run gives: the atoms of the .res, the statistics lines and the cycle count."""
    atoms = [(name, numbers) for name, numbers in run_helpers.atoms(run["res"])]
    stats = [line.strip() for line in run["lst"].splitlines()
             if re.search(r"R1\(|wR2|GooF", line)]
    return dict(atoms=atoms, stats=stats,
                cycles=len(re.findall(r"Max\. shift", run["lst"])),
                diagnostics=run["diagnostics"])


def transcript_of(run):
    """The lines of the .lst that are not the echo of the input (or the time), and the .res text
    without the time it was created."""
    echo = {line.strip() for line in run["ins"].splitlines()}
    lst = [line.strip() for line in normalise(run["lst"]).splitlines()
           if line.strip() not in echo]
    return lst, normalise(run["res"])


def classify(base, other):
    """What the input line did, from the saved runs: stopped; the model changed (the atoms, the
    statistics or the cycles); a warning only; only written out (the .res or .lst text changed,
    the model did not); or no difference."""
    if not other["res"].strip() and base["res"].strip():
        return "stopped (no .res)"
    if other["res"].strip() and not base["res"].strip():
        return "ran (base stopped)"
    if not base["res"].strip() and not other["res"].strip():
        return "stopped in both"
    a, b = model_of(base), model_of(other)
    if (a["atoms"], a["stats"], a["cycles"]) != (b["atoms"], b["stats"], b["cycles"]):
        parts = [k for k in ("atoms", "stats", "cycles") if a[k] != b[k]]
        return "model changed (%s)" % ", ".join(parts)
    if a["diagnostics"] != b["diagnostics"]:
        return "warning only (diagnostics differ, model the same)"
    if transcript_of(base) != transcript_of(other):
        return "only written out (.res or .lst text)"
    return "no difference"


def report(output):
    """The classes of the saved runs, for findings/frag-lines.md (no shelxl run)."""
    rows = {}
    for name in CASES:
        d = output / name
        if not (d / "base").exists():
            continue
        base = read_run(d / "base")
        rows[name] = dict(frag=("stopped" if not read_run(d / "frag")["res"].strip()
                                else "ran"),
                          out=classify(base, read_run(d / "out")))
    base = read_run(output / "boundary" / "base")
    for name in BOUNDARY:
        if name == "base" or not (output / "boundary" / name).exists():
            continue
        other = read_run(output / "boundary" / name)
        rows["boundary:" + name] = dict(
            frag=("stopped" if not other["res"].strip() else "ran"),
            out=classify(base, other))
    (output / "classes.json").write_text(json.dumps(rows, indent=2, ensure_ascii=False) + "\n")
    for key, row in rows.items():
        print(key, row["frag"], "|", row["out"], flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case", action="append", default=None)
    parser.add_argument("--output", type=Path, default=ROOT / "out/frag-lines")
    parser.add_argument("--hkl-seed", type=int, default=1)
    parser.add_argument("--boundary", action="store_true")
    parser.add_argument("--classify", action="store_true",
                        help="classify the saved runs (no shelxl)")
    args = parser.parse_args()
    if args.classify:
        report(args.output)
        return
    if args.boundary:
        boundary(args.output, probe.hkl_text(probe.ins_text(ls_cycles=8), seed=args.hkl_seed))
        return
    names = args.case or list(CASES)
    unknown = set(names) - set(CASES)
    if unknown:
        parser.error("unknown cases: %s" % sorted(unknown))
    hkl = probe.hkl_text(probe.ins_text(ls_cycles=8), seed=args.hkl_seed)
    base = make("base", [])
    summary = {}
    for name in names:
        lines = CASES[name]
        rows = {"base": run_variant(args.output, name, "base", base, hkl)}
        rows["frag"] = run_variant(args.output, name, "frag", make("frag", lines), hkl)
        rows["out"] = run_variant(args.output, name, "out", make("out", lines), hkl)
        summary[name] = dict(
            effect_inside=rows["frag"]["res_digest"] != rows["base"]["res_digest"]
            or rows["frag"]["lst_digest"] != rows["base"]["lst_digest"],
            effect_outside=rows["out"]["res_digest"] != rows["base"]["res_digest"]
            or rows["out"]["lst_digest"] != rows["base"]["lst_digest"],
            rows=rows)
        print(json.dumps({name: dict(effect_inside=summary[name]["effect_inside"],
                                     effect_outside=summary[name]["effect_outside"],
                                     diagnostics={v: rows[v]["diagnostics"] for v in rows})},
                         ensure_ascii=False), flush=True)
    args.output.mkdir(parents=True, exist_ok=True)
    (args.output / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")


if __name__ == "__main__":
    main()
