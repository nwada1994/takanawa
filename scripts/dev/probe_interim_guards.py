"""shelxl checks behind the interim guards (stage 2, step 13-0c, decisions D58).

Run from the worktree with PYTHONPATH=src and the main checkout's Python:

    PYTHONPATH=src ~/claude/takanawa/env/bin/python \
        scripts/dev/probe_interim_guards.py --shelxl dfix_75 dfix_115

Each case writes out/interim-guards/<case>/{takanawa,shelxl}/ and result.json
(outside git). --shelxl uses the project's lock, -t1 and SHELXL_MEM=2g, one
shelxl at a time. The inputs are those of scripts/dev/probe_silent_input.py
(the silent-input audit, step 13-0b), which is only read here: the micro
structure and the hydrogen fixture of tests/shelxl/probe.py.

Review checks (SHELXL 2025/1): both DFIX and DANG take the first number,
whether before, between or after atom names (Target 1.6 in all six cases).
With FVAR 2 = .6, DFIX 14.9/15.0/15.1 give Target 14.9/-3.0/-2.94;
DANG 15.0 gives -3.0 too. All negative occupancy cases stop before refinement;
zero, a positive PART override and an AFIX reset are accepted.
"""

from __future__ import annotations

import argparse
import hashlib
import io
import json
import os
from pathlib import Path
import re
import sys

for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ[key] = "1"

from takanawa import job
from takanawa.dev import cifref, shelxl
from takanawa.shelx import insfile, lexer, policy

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "tests/shelxl"))
import probe


def micro():
    """The micro structure of probe_silent_input.py: six atoms, FVAR .8 .6, L.S. 6."""
    lines = ["TITL silent input audit", "CELL .71073 14 15 16 90 90 90",
             "ZERR 2 .001 .001 .001 0 0 0", "LATT 1", "SFAC C O H",
             "DISP C 0 0 0", "DISP O 0 0 0", "DISP H 0 0 0",
             "UNIT 10 2 0", "L.S. 6", "WGHT .03 .5", "FVAR .8 .6"]
    sites = [(2, 2, 2), (3.45, 2, 2), (4.25, 3.2, 2.18),
             (5.5, 3.1, 2), (4.25, 4.6, 2.5), (6, 5, 5)]
    for i, site in enumerate(sites):
        u = (.025 + i*.003, .035 + i*.002, .045 - i*.002,
             .002 + i*.001, .003 - i*.001, -.001 + i*.001)
        lines.append("%s%d %d %s 11 %s =\n %s" % (
            "C" if i < 5 else "O", i+1, 1 if i < 5 else 2,
            " ".join("%.9f" % (v/d) for v, d in zip(site, (14, 15, 16))),
            " ".join("%.6f" % v for v in u[:2]),
            " ".join("%.6f" % v for v in u[2:])))
    return "\n".join(lines + ["HKLF 4", "END", ""])


def add(text, *lines):
    return text.replace("FVAR .8 .6\n", "\n".join(lines) + "\nFVAR .8 .6\n")


def wrap(text):
    """Wrap the atom lines longer than 80 characters (SHELXL's limit) onto a continuation line."""
    lines = []
    for line in text.splitlines():
        words = line.split()
        if len(line) > 80:
            lines.extend([" ".join(words[:8]) + " =", " " + " ".join(words[8:])])
        else:
            lines.append(line)
    return "\n".join(lines) + "\n"


def cases():
    """name -> (ins text, hkl text).  Each case changes one thing from the base."""
    base = micro()
    micro_hkl = probe.hkl_text(base, d_min=1.2, seed=17)
    hydrogen = probe.ins_text(ls_cycles=0)
    hydrogen_hkl = probe.hkl_text(hydrogen, d_min=1.2, seed=19)
    out = {
        # R01: DFIX target 7.5 and 11.5, read from the Target column of the listing
        "dfix_75": (add(base, "DFIX 7.5 .0001 C1 C2"), micro_hkl),
        "dfix_115": (add(base, "DFIX 11.5 .0001 C1 C2"), micro_hkl),
        # R04: AFIX 30, 31, 32 with the coordinates of the H of the CH3 (shelxl idealises?)
        "afix_30": (wrap(hydrogen.replace("AFIX 137", "AFIX 30")), hydrogen_hkl),
        "afix_31": (wrap(hydrogen.replace("AFIX 137", "AFIX 31")), hydrogen_hkl),
        "afix_32": (wrap(hydrogen.replace("AFIX 137", "AFIX 32")), hydrogen_hkl),
        # R03: sof -45 with five free variables reads as m = -5, p = 5 (value 5 * (fv5 - 1))
        "coded_minus45": (base.replace("FVAR .8 .6", "FVAR .8 .6 1.1 1.3 1.2")
                          .replace("11 0.025000", "-45 0.025000", 1)
                          .replace("L.S. 6", "L.S. 0"), micro_hkl),
        # R15: sof 15 reads as m = 2, p = -5: the occupancy is -5 * .6 = -3 (shelxl stops)
        "coded_half15": (base.replace("11 0.025000", "15 0.025000", 1), micro_hkl),
        # R03 at the tie 0.5: away from zero, sof 5 reads as m = 1, p = -5 (fixed, negative)
        "coded_plus5": (base.replace("11 0.025000", "5 0.025000", 1), micro_hkl),
    }
    # Review P1: three hypotheses: same target, refusal, or another interpretation.
    # All six ordinary-target cases accept the same target; the other hypotheses fail.
    for keyword in ("DFIX", "DANG"):
        for position, arguments in {
            "first": "1.6 .0001 C1 C2",
            "middle": "C1 1.6 .0001 C2",
            "last": "C1 C2 1.6 .0001",
        }.items():
            out[f"{keyword.lower()}_order_{position}"] = (
                add(base, f"{keyword} {arguments}").replace("L.S. 6", "L.S. 0"), micro_hkl)
            if position != "first":
                for name, target in (("negative", "-1.0"), ("fvar", "21.5")):
                    reordered = arguments.replace("1.6", target)
                    out[f"{keyword.lower()}_order_{position}_{name}"] = (
                        add(base, f"{keyword} {reordered}")
                        .replace("L.S. 6", "L.S. 0"), micro_hkl)
    # L.S. 0 keeps FVAR 2 at .6, distinguishing a literal 15 A target from -5 * .6.
    for keyword, targets in (("DFIX", ("14.9", "15.0", "15.1")), ("DANG", ("15.0",))):
        for target in targets:
            out[f"{keyword.lower()}_boundary_{target.replace('.', '_')}"] = (
                add(base, f"{keyword} {target} .0001 C1 C2")
                .replace("L.S. 6", "L.S. 0"), micro_hkl)
    # Review P2: resolved initial occupancy, including PART/AFIX overrides and H.
    zero_cycles = base.replace("L.S. 6", "L.S. 0")
    for name, sof, fvar in (
        ("free_negative", "-0.5", ".8 .6"),
        ("fv_minus_negative", "-21", ".8 1.2"),
        ("fv_negative", "21", ".8 -0.5"),
        ("zero", "10", ".8 .6"),
    ):
        out[f"occupancy_{name}"] = (
            zero_cycles.replace("11 0.025000", f"{sof} 0.025000", 1)
            .replace("FVAR .8 .6", f"FVAR {fvar}"), micro_hkl)
    out["occupancy_part_negative"] = (
        zero_cycles.replace("FVAR .8 .6", "FVAR .8 1.2")
        .replace("C1 1 ", "PART 1 -21\nC1 1 ")
        .replace("C2 1 ", "PART 0\nC2 1 "), micro_hkl)
    out["occupancy_afix_negative"] = (
        zero_cycles.replace("C1 1 ", "AFIX 0 0 -0.5\nC1 1 ")
        .replace("C2 1 ", "AFIX 0\nC2 1 "), micro_hkl)
    out["occupancy_afix_part_override"] = (
        zero_cycles.replace("C1 1 ", "AFIX 0 0 -0.5\nPART 1 11\nC1 1 ")
        .replace("C2 1 ", "AFIX 0\nPART 0\nC2 1 "), micro_hkl)
    out["occupancy_afix_reset"] = (
        zero_cycles.replace("C1 1 ", "AFIX 0 0 -0.5\nAFIX 0\nC1 1 "), micro_hkl)
    out["occupancy_afix_group_negative"] = (
        wrap(hydrogen.replace("AFIX 137", "AFIX 137 0 -0.5")), hydrogen_hkl)
    out["occupancy_h_negative"] = (
        zero_cycles.replace("HKLF 4", "H1 3 .2 .2 .2 -0.5 .05\nHKLF 4"), micro_hkl)
    return out


def digest(text):
    return hashlib.sha256(text.encode("latin-1")).hexdigest()


def disagreeable_targets(lst_text):
    """Target column of the 'Disagreeable restraints' rows (Observed Target Error Sigma Restraint)."""
    row = re.compile(r"^\s+([-+]?\d+\.\d+)\s+([-+]?\d+\.\d+)\s+[-+]?\d+\.\d+\s+[-+]?\d+\.\d+\s+(\w+)")
    out = []
    for line in lst_text.splitlines():
        m = row.match(line)
        if m and m.group(3) in ("DFIX", "DANG"):
            out.append((m.group(3), float(m.group(2))))
    return out


def summarize(directory, stdout, ins_text):
    res_path, lst_path = directory / "t.res", directory / "t.lst"
    res = res_path.read_text(encoding="latin-1") if res_path.exists() else ""
    lst = lst_path.read_text(encoding="latin-1") if lst_path.exists() else ""
    row = dict(res_nonempty=bool(res.strip()),
               diagnostics=[s.strip() for s in stdout.splitlines() if "**" in s],
               targets=disagreeable_targets(lst))
    before = insfile.read(ins_text)
    row["input_parser_occupancies"] = {
        insfile.display_name(a): a.sof.value(before.fvar) for a in before.atoms}
    listing = shelxl.read_listing(lst)
    row["goof"] = listing.goof
    row["listing_atoms"] = {a.name: a.values for a in listing.atoms}
    if res.strip():
        parsed = insfile.read(res)
        written = {a.label: [c.written for c in a.site + (a.sof,) + a.u] for a in parsed.atoms}
        row["res_atoms"] = written
        shift = {}
        for a in before.atoms:
            if a.label in written:
                here = [c.written for c in a.site]
                there = written[a.label][:3]
                shift[a.label] = max(abs(x - y) for x, y in zip(here, there))
        row["site_shift_from_input"] = shift
    return row


def run_case(output, name, text, hkl, run_shelxl, shelxl_only=False):
    if any(len(line) > 80 for line in text.splitlines()):
        raise ValueError("Probe input exceeds SHELXL's 80-character line limit: " + name)
    directory = output / name
    directory.mkdir(parents=True, exist_ok=True)
    (directory / "result.json").unlink(missing_ok=True)
    row = dict(case=name, ins_sha256=digest(text), hkl_sha256=digest(hkl))
    engines = (("shelxl",) if shelxl_only else
               ("takanawa", "shelxl") if run_shelxl else ("takanawa",))
    for engine in engines:
        target = directory / engine
        target.mkdir(exist_ok=True)
        for path in target.glob("t.*"):
            path.unlink()
        (target / "t.ins").write_text(text, encoding="latin-1")
        (target / "t.hkl").write_text(hkl, encoding="latin-1")
        if engine == "takanawa":
            stream = io.StringIO()
            returncode = job.run(str(target / "t"), threads=1, stream=stream)
            stdout = stream.getvalue()
        else:
            result = shelxl.run(target.resolve(), "t", flags=("-t1",), mem="2g", timeout=180)
            stdout, returncode = result.stdout + result.stderr, result.returncode
        (target / "stdout.txt").write_text(stdout)
        if returncode != 0:
            raise RuntimeError("%s launcher failed: %s" % (engine, stdout))
        row[engine] = summarize(target, stdout, text)
        row[engine]["returncode"] = returncode
        row[engine]["finished"] = "Total elapsed time:" in stdout
        if not row[engine]["finished"]:
            raise RuntimeError("%s output incomplete in %s" % (engine, target))
    (directory / "result.json").write_text(json.dumps(row, indent=2) + "\n")
    print(json.dumps({"case": name, **{e: {k: row[e].get(k) for k in (
        "res_nonempty", "diagnostics", "targets", "goof", "site_shift_from_input")}
        for e in ("takanawa", "shelxl") if e in row}}, ensure_ascii=False), flush=True)
    return row


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("names", nargs="*")
    parser.add_argument("--shelxl", action="store_true")
    parser.add_argument("--shelxl-only", action="store_true",
                        help="observe shelxl before changing takanawa's policy")
    parser.add_argument("--check-deposits", action="store_true",
                        help="check the interim guards on all COD and the two local CCDC inputs")
    parser.add_argument("--output", type=Path, default=ROOT / "out/interim-guards")
    args = parser.parse_args()
    if args.check_deposits:
        check_deposits(args.output)
        return
    definitions = cases()
    names = args.names or list(definitions)
    unknown = set(names) - definitions.keys()
    if unknown:
        parser.error("unknown cases: %s" % sorted(unknown))
    args.output.mkdir(parents=True, exist_ok=True)
    rows = [run_case(args.output, name, *definitions[name], args.shelxl, args.shelxl_only)
            for name in names]
    (args.output / "results.json").write_text(json.dumps(rows, indent=2) + "\n")


def check_deposits(output):
    """Check only the interim guards; existing ACTA/SAME/etc refusals are unrelated.

    These are the 35 COD CIFs and two locally available CCDC .res inputs used
    before the review. Missing local CCDC data is an error for this manual check.
    """
    cod = sorted((ROOT / "tests/data/cod").rglob("*.cif"))
    ccdc = [ROOT / "tests/data" / f"{number}.cif" for number in (2333601, 2506278)]
    rows = []
    for path in cod + ccdc:
        ins = insfile.read(cifref.read_deposit(path).res_text)
        v = policy.Verdict()
        after_hklf = {id(r) for r in ins.after_hklf}
        for r in ins.records:
            if id(r) not in after_hklf and r.kind == lexer.INSTRUCTION:
                if r.keyword in ("DFIX", "DANG"):
                    policy._check_restraint_target(r, v)
                elif r.keyword in ("L.S.", "CGLS"):
                    policy._check_cycles(r, v)
        policy._check_afix_zero(ins, v, after_hklf)
        policy._check_occupancies(ins, v)
        policy._check_afix(ins, v)
        rows.append(dict(input=str(path.relative_to(ROOT)), errors=v.errors))
    output.mkdir(parents=True, exist_ok=True)
    (output / "deposit-check.json").write_text(json.dumps(rows, indent=2) + "\n")
    failures = [row for row in rows if row["errors"]]
    print(json.dumps(dict(cod=len(cod), ccdc=len(ccdc), failures=failures)), flush=True)
    if failures:
        raise RuntimeError("Previously accepted deposits were refused; see deposit-check.json")


if __name__ == "__main__":
    main()
