"""Inventory deposited instructions and run bounded restraint experiments.

Run from the worktree with PYTHONPATH=src and the main checkout's Python.
All generated input and SHELXL output stays below --output (default out/).
SHELXL runs are sequential, use the project's locks, -t1 and a 2g VM.
"""

from __future__ import annotations

import argparse
from collections import Counter
import hashlib
import json
import os
from pathlib import Path
import re
import sys

for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ[key] = "1"

import numpy as np
from takanawa.dev import cifref, shelxl
from takanawa.shelx import build, insfile, lexer

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "tests" / "shelxl"))
import probe

COMMANDS = set("DFIX DANG SADI FLAT CHIV DELU SIMU RIGU ISOR SAME SUMP DEFS BUMP XNPD CONN BIND FREE EQIV".split())


def inventory(output):
    rows = []
    paths = sorted((ROOT / "tests/data/cod").rglob("*.cif"))
    paths += [ROOT / ("tests/data/%s.cif" % n) for n in (2333601, 2506278)]
    for path in paths:
        dep = cifref.read_deposit(path)
        parsed = insfile.read(dep.res_text)
        counts, forms, instructions = Counter(), Counter(), []
        part = 0
        for record in lexer.lex(dep.res_text):
            if record.keyword == "HKLF":
                break
            if record.keyword == "PART":
                part = int(float(record.words[0]))
            if record.kind != lexer.INSTRUCTION or record.keyword not in COMMANDS:
                continue
            counts[record.keyword] += 1
            tags = []
            if record.suffix:
                tags.append("suffix:" + record.suffix)
            if any(w in ("<", ">") for w in record.words):
                tags.append("range")
            if any("_$" in w for w in record.words):
                tags.append("eqiv")
            if any(re.search(r"_(?:\d+|\+|\-)$", w) for w in record.words):
                tags.append("atom_suffix")
            if part:
                tags.append("inside_part")
            words = {w.split("_")[0].upper() for w in record.words}
            if any(a.part and a.name.upper() in words for a in parsed.atoms):
                tags.append("names_part_atom")
            numeric = sum(bool(re.fullmatch(r"[-+]?(?:\d*\.)?\d+(?:[eEdD][-+]?\d+)?", w)) for w in record.words)
            needed = 2 if record.keyword in ("DFIX", "DANG", "CHIV") else 1
            if record.keyword in COMMANDS - {"EQIV", "CONN", "BIND", "FREE", "DEFS", "XNPD", "SUMP"} and numeric < needed:
                tags.append("omitted_sigma")
            for tag in tags:
                forms[tag] += 1
            instructions.append(dict(command=record.keyword, words=record.words,
                                     line=record.first_line, tags=tags))
        # Private inputs are summarized, never copied into tracked findings.
        rows.append(dict(source=str(path.relative_to(ROOT)), counts=dict(counts),
                         forms=dict(forms), instructions=instructions))
    (output / "inventory.json").write_text(json.dumps(rows, indent=2) + "\n")
    for row in rows:
        if row["counts"]:
            print(row["source"], json.dumps(row["counts"]), json.dumps(row["forms"]))
    print("files", len(rows), "totals", dict(sum((Counter(r["counts"]) for r in rows), Counter())))


SITES = np.array([(2, 2, 2), (3.45, 2, 2), (4.25, 3.2, 2.18),
                  (5.5, 3.1, 2), (4.25, 4.6, 2.5), (6, 5, 5)])


def micro():
    lines = ["TITL restraint framework survey", "CELL .71073 14 15 16 90 90 90",
             "ZERR 2 .001 .001 .001 0 0 0", "LATT 1", "SFAC C", "DISP C 0 0 0",
             "UNIT 12", "L.S. 1", "WGHT .03 .5", "FVAR .8"]
    for i, site in enumerate(SITES / (14, 15, 16)):
        u = (.025 + i*.003, .035 + i*.002, .045 - i*.002,
             .002 + i*.001, .003 - i*.001, -.001 + i*.001)
        lines.append("C%d 1 %s 11 %s =\n %s" % (
            i+1, " ".join("%.9f" % v for v in site),
            " ".join("%.6f" % v for v in u[:2]),
            " ".join("%.6f" % v for v in u[2:])))
    return "\n".join(lines + ["HKLF 4", "END", ""])


# Exact diagnostics distinguish deliberate input rejections from failed runs.
EXPECTED_INPUT_ERRORS = {
    "missing": ("No match for XX in DFIX", "No match for 1 atoms in DFIX"),
    "missing_range": ("No match for XX in FLAT", "No match for 1 atoms in FLAT"),
    "reverse": ("< NOT ALLOWED HERE",),
    "res_next": ("ODD NUMBER OF ENTRIES FOR DFIX_1",),
    "res_prev": ("ODD NUMBER OF ENTRIES FOR DFIX_2",),
    "res_previous": ("INCORRECT USE OF + OR - SYMBOLS IN DFIX INSTRUCTION",),
    "res_following": ("INCORRECT USE OF + OR - SYMBOLS IN DFIX INSTRUCTION",),
}
CACHE_FILES = ("t.ins", "t.hkl", "stdout.txt", "t.lst", "t.res")


def file_hashes(directory):
    return {name: hashlib.sha256((directory / name).read_bytes()).hexdigest()
            for name in CACHE_FILES}


def observation_outcome(directory, expected_errors):
    """Accept completed refinements or the explicitly requested input rejection."""
    lst = (directory / "t.lst").read_text(encoding="latin-1")
    stdout = (directory / "stdout.txt").read_text()
    res = (directory / "t.res").read_text(encoding="latin-1")
    parsed = shelxl.read_listing(lst)
    finished = r"finished at[^\n]+Total elapsed time:"
    if not all(re.search(finished, text) for text in (lst, stdout)):
        raise RuntimeError("Incomplete SHELXL output in %s" % directory)
    if expected_errors:
        actual = tuple(" ".join(e.strip("* ").split()) for e in parsed.errors)
        if actual != expected_errors or res.strip() or parsed.goof is not None:
            raise RuntimeError("Expected input rejection differs in %s: %s" % (directory, actual))
        return "input_error"
    if parsed.goof is None or not res.strip():
        raise RuntimeError("SHELXL did not finish refinement in %s: %s" % (directory, parsed.errors))
    return "refinement"


def reusable(directory, ins, hkl, expected_errors):
    """A marker binds the output bytes to an observed successful launcher exit."""
    try:
        record = json.loads((directory / "complete.json").read_text())
        if (not isinstance(record, dict) or record.get("schema") != 1
                or record.get("status") != "complete" or record.get("returncode") != 0
                or record.get("expected_errors") != list(expected_errors)
                or record.get("sha256") != file_hashes(directory)
                or (directory / "t.ins").read_bytes() != ins.encode("latin-1")
                or (directory / "t.hkl").read_bytes() != hkl.encode("latin-1")):
            return False
        return record.get("outcome") == observation_outcome(directory, expected_errors)
    except (OSError, ValueError, RuntimeError):
        return False


def run_one(output, name, ins, hkl, reuse=False):
    directory = output / name
    directory.mkdir(parents=True, exist_ok=True)
    expected_errors = EXPECTED_INPUT_ERRORS.get(name, ())
    if not reuse or not reusable(directory, ins, hkl, expected_errors):
        # Invalidate BEFORE touching either input, including on interruption.
        (directory / "complete.json").unlink(missing_ok=True)
        (directory / "complete.json.tmp").unlink(missing_ok=True)
        (directory / "t.ins").write_text(ins, encoding="latin-1")
        (directory / "t.hkl").write_text(hkl, encoding="latin-1")
        for filename in ("t.lst", "t.res", "t.fcf", "stdout.txt", "summary.json"):
            (directory / filename).unlink(missing_ok=True)
        result = shelxl.run(directory.resolve(), "t", flags=("-t1",), mem="2g", timeout=240)
        (directory / "stdout.txt").write_text(result.stdout + result.stderr)
        if result.returncode:
            raise RuntimeError("SHELXL launcher failed in %s: %s"%(directory,result.returncode))
        outcome = observation_outcome(directory, expected_errors)
        record = dict(schema=1, status="complete", returncode=result.returncode,
                      outcome=outcome, expected_errors=list(expected_errors),
                      sha256=file_hashes(directory))
        # Publish only after all checks; a truncated temporary file is never reused.
        temporary = directory / "complete.json.tmp"
        temporary.write_text(json.dumps(record, indent=2) + "\n")
        temporary.replace(directory / "complete.json")
    lst = (directory / "t.lst").read_text(encoding="latin-1")
    stdout = (directory / "stdout.txt").read_text()
    parsed = shelxl.read_listing(lst)
    if any("NUMERICAL PARAMETERS" in e or "LONGER THAN" in e for e in parsed.errors):
        raise RuntimeError("Invalid probe input: %s: %s" % (name, parsed.errors))
    count = re.findall(r"parameters refined using\s+(\d+) restraints", (directory / "t.res").read_text(encoding="latin-1"))
    events = []
    for line in lst.splitlines():
        if any(s in line for s in ("Disagreeable restraints", "Summary of restraints", "before cycle", "Final Structure Factor", "GooF =")):
            events.append(line.strip())
    row = dict(case=name, n_restraints=parsed.n_restraints,
               outcome=observation_outcome(directory, expected_errors),
               res_count=int(count[-1]) if count else None,
               goof=parsed.goof, restrained_goof=parsed.restrained_goof,
               errors=parsed.errors, events=events,
               stdout_disagreeable="Disagreeable restraints" in stdout)
    (directory / "summary.json").write_text(json.dumps(row, indent=2) + "\n")
    print(json.dumps({k:v for k,v in row.items() if k != "events"}), flush=True)
    return row


def cases():
    base = micro()
    definitions = {
        "none": [], "dfix": ["DFIX 1.6 C1 C2"], "dang": ["DANG 2.6 C1 C3"],
        "sadi2": ["SADI C1 C2 C2 C3"],
        "sadi3": ["SADI C1 C2 C2 C3 C3 C4"],
        "sadi4": ["SADI C1 C2 C2 C3 C3 C4 C3 C5"],
        "sadi_overlap": ["SADI C1 C2 C2 C3", "SADI C2 C3 C3 C4"],
        "flat4": ["FLAT C1 C2 C3 C4"], "flat5": ["FLAT C1 > C5"],
        "chiv": ["CHIV 0 C3"], "chiv_target": ["CHIV 1.0 C3"],
        "delu12": ["DELU .01 0 C1 > C5"],
        "delu13": ["DELU 0 .02 C1 > C5"], "delu": ["DELU C1 > C5"],
        "simu": ["SIMU .004 .008 2 C1 > C5"],
        "simu_short": ["SIMU .004 .008 1.4 C1 > C5"],
        "simu_free": ["FREE C1 C2", "SIMU .004 .008 2 C1 > C5"],
        "rigu12": ["RIGU .004 0 C1 > C5"],
        "rigu13": ["RIGU 0 .008 C1 > C5"], "rigu": ["RIGU C1 > C5"],
        "isor": ["ISOR .005 .01 C1 C3"],
        "delu_free": ["FREE C1 C2", "DELU C1 > C5"],
        "delu_bind": ["BIND C1 C6", "DELU C1 > C6"],
        "delu_conn": ["CONN 0 C3", "DELU C1 > C5"],
        "defs": ["DEFS .03 .2 .005 .06", "DFIX 1.6 C1 C2", "DANG 2.6 C1 C3", "CHIV C3", "FLAT C1 > C5", "DELU C1 > C5", "SIMU C1 > C5"],
        "bump": ["FREE C1 C2", "BUMP"],
        "negative_dfix_active": ["DFIX -1.6 .02 C1 C2"],
        "negative_dfix_inactive": ["DFIX -1.3 .02 C1 C2"],
        "missing": ["DFIX 1.5 C1 XX"],
        "missing_range": ["FLAT C1 > XX"],
        "reverse": ["FLAT C5 < C1"],
        "eqiv": ["EQIV $1 -X,-Y,-Z", "DFIX 8 .02 C1 C2_$1"],
        "table_order": ["DANG 3 .02 C1 C3", "DFIX 2 .02 C1 C2", "DFIX 2 .02 C3 C4"],
        "threshold": ["DFIX 1.47 .02 C1 C2", "DFIX 1.487 .02 C1 C2", "DFIX 1.49 .02 C1 C2", "DFIX 1.491 .02 C1 C2", "DFIX 1.50 .02 C1 C2"],
    }
    result = {k: shelxl.edited(base, add=["MORE 3", "DAMP .7 0.000000001"]+v) for k,v in definitions.items()}
    # Keep SAME's positional meaning in the input, unlike header restraints.
    result["same"] = shelxl.edited(base.replace("C4 1", "SAME .02 .04 C1 C2 C3\nC4 1"),
                                     add=["MORE 3", "DAMP .7 0.000000001"])
    for n in (1,2):
        result["xn%d" % n] = shelxl.edited(base.replace("11 0.025000 0.035000", "11 -0.003000 0.035000"),
                                             add=["MORE 3", "DAMP .7 0.000000001", "XNPD" if n == 1 else "XNPD .002"])
    # Two alternate sites with the same name. H1-H3 are the only I-5 hypotheses.
    duplicate = base.replace("C2 1", "PART 1\nC2 1").replace("C3 1", "PART 2\nC2 1 .25 .2 .15 11 .03\nPART 0\nC3 1")
    for name, line in (("part0", "DFIX 1.6 C1 C2"), ("part_pair", "DFIX 1.6 C2 C3"), ("part_tag", "DFIX 1.6 C1 C2^a")):
        result[name] = shelxl.edited(duplicate, add=["MORE 3", "DAMP .7 0.000000001", line])
    residues = base.replace("C1 1", "RESI 1 LIG\nC1 1").replace("C4 1", "RESI 2 LIG\nC1 1").replace("C5 1", "C2 1").replace("C6 1", "C3 1")
    for name, line in (("res_num", "DFIX_1 1.6 C1 C2"), ("res_class", "DFIX_LIG 1.6 C1 C2"), ("res_all", "DFIX_* 1.6 C1 C2"), ("res_next", "DFIX_1 2 C1 C1_+"), ("res_prev", "DFIX_2 2 C1 C1_-"), ("res_crossrange", "FLAT C1_1 > C2_2")):
        result[name] = shelxl.edited(residues, add=["MORE 3", "DAMP .7 0.000000001", line])
    for name in ("table_order", "threshold", "sadi3"):
        result[name+"_default"] = shelxl.edited(result[name],drop={"MORE"})
    result["flat_shuffled"] = shelxl.edited(base, add=["MORE 3", "DAMP .7 0.000000001", "FLAT C5 C3 C1 C4 C2"])
    result["res_next_attached"] = shelxl.edited(residues, add=["MORE 3", "DAMP .7 0.000000001", "DFIX_1 2 C1 C1_2"])
    result["res_previous"] = shelxl.edited(residues.replace("RESI 2 LIG", "RESI 2 LIG\nDFIX 2 C1 C1_-") ,add=["MORE 3", "DAMP .7 0.000000001"])
    result["res_following"] = shelxl.edited(residues.replace("RESI 1 LIG", "RESI 1 LIG\nDFIX 2 C1 C1_+") ,add=["MORE 3", "DAMP .7 0.000000001"])
    result["riding_h"] = shelxl.edited(probe.ins_text(1),add=["MORE 3", "DAMP .7 0.000000001", "DFIX 1.2 C3 H3A"])
    result["threshold4"] = shelxl.edited(base,add=["DAMP .7 0.000000001"]+[
        "DFIX %.6f .02 C1 C2"%v for v in (1.509,1.51,1.511,1.529,1.53,1.531,1.55)])
    result["res_relative_all"] = shelxl.edited(residues,add=["MORE 3", "DAMP .7 0.000000001", "DFIX_* 2 C1 C1_+"])
    polar = base.replace("LATT 1", "LATT -1").replace("UNIT 12", "UNIT 6")
    result["polar"] = shelxl.edited(polar,add=["MORE 3", "DAMP .7 0.000000001"])
    result["polar_ls0"] = shelxl.edited(result["polar"],ls_cycles=0)
    result["polar_dfix"] = shelxl.edited(result["polar"],add=["DFIX 1.6 C1 C2"])
    sump = base.replace("FVAR .8", "FVAR .8 .6 .3").replace("C1 1", "PART 1 21\nC1 1").replace("C2 1", "PART 2 31\nC2 1").replace("C3 1", "PART 0\nC3 1")
    result["sump"] = shelxl.edited(sump, add=["SUMP 1 .01 1 2 1 3", "MORE 3", "DAMP .7 0.000000001"])
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=("inventory", "cases", "deposited"))
    parser.add_argument("names", nargs="*")
    parser.add_argument("--output", type=Path, default=ROOT / "out/restraints")
    parser.add_argument("--reuse", action="store_true")
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    if args.mode == "inventory":
        inventory(args.output)
    elif args.mode == "cases":
        available = cases()
        hkl = probe.hkl_text(micro(), d_min=1.0, seed=14)
        rows = []
        for name in (args.names or list(available)):
            data = hkl
            if name == "riding_h":
                data = probe.hkl_text(probe.ins_text(1))
            elif name.startswith("polar"):
                data = probe.hkl_text(micro().replace("LATT 1", "LATT -1"),d_min=1.0,seed=14)
            rows.append(run_one(args.output, name, available[name],data,args.reuse))
        (args.output / "cases.json").write_text(json.dumps(rows, indent=2) + "\n")
    else:
        for name in (args.names or ["2333601", "2506278", "cod/extra/1569852"]):
            dep = cifref.read_deposit(ROOT / ("tests/data/"+name+".cif"))
            ins = shelxl.with_disp(shelxl.edited(dep.res_text,drop={"ACTA"},ls_cycles=0),dep.reference.dispersion)
            run_one(args.output,name.replace("/","_"),ins,dep.hkl_text,args.reuse)


if __name__ == "__main__":
    main()
