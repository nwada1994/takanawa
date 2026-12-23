"""shelxl and takanawa with `L.S. n 0 m` (nextra, issue takanawa_private#16, docs/findings/lsx-nextra.md).

Run from the worktree with PYTHONPATH=src:scripts/dev and the main checkout's Python.  Every run of shelxl goes through the
project's lock (takanawa.dev.shelxl.run), -t1 and a 2 GB VM; the outputs stay under out/lsx/ (git ignores out/).

    probe_lsx_nextra.py shelxl CASE m [m ...]      shelxl on CASE with nextra = each m (written as it is: "-3", "2.5")
    probe_lsx_nextra.py diff CASE m1 m2            the lines of name.lst / stdout / name.res / name.fcf that differ
    probe_lsx_nextra.py takanawa CASE m [m ...]    the same with takanawa
    probe_lsx_nextra.py cases                      the names of the synthetic cases
"""

from __future__ import annotations

import argparse
import difflib
import io
import os
import re
import sys
from pathlib import Path

for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ[key] = "1"

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "out" / "lsx"
sys.path.insert(0, str(ROOT / "tests" / "shelxl"))

from takanawa.dev import cifref, shelxl                          # noqa: E402
from takanawa.dev.dmin import without_the_edge as dmin_edge          # noqa: E402
from takanawa.shelx import lexer                                  # noqa: E402

NAME = "x"


# ---- the inputs ------------------------------------------------------------------------------------------------------------

def noisy_data(text, dmin, seed, relative=0.0, anomalous=True):
    """Fo^2 = scale * Fc^2 + noise: sigma = 0.1 Fo^2 + 5 (as probe_dfix_weights.data) and noise of
    sqrt(sigma^2 + (relative * Fo^2)^2), so that a WGHT of 0 0 is not the best one when relative > 0."""
    import random
    from cctbx import miller
    from cctbx.array_family import flex
    from takanawa.shelx import build
    xs = build.build(text).xray_structure
    ms = miller.build_set(xs.crystal_symmetry(), anomalous_flag=anomalous, d_min=dmin_edge(dmin))
    intensity = ms.structure_factors_from_scatterers(xs, algorithm="direct").f_calc().as_intensity_array()
    scale = 3000 / flex.max(intensity.data())
    rng = random.Random(seed)
    sigmas = flex.double(0.10 * scale * v + 5 for v in intensity.data())
    values = flex.double(scale * v + rng.gauss(0, (s * s + (relative * scale * v) ** 2) ** 0.5)
                         for v, s in zip(intensity.data(), sigmas))
    stream = io.StringIO()
    intensity.customized_copy(data=values, sigmas=sigmas).export_as_shelx_hklf(file_object=stream)
    return stream.getvalue()


def micro(group="centric", cycles=6, restraints=(), more=(), dmin=1.1, relative=0.0, seed=144):
    """probe_dfix_weights.micro (six C, P-1 or a noncentrosymmetric group) with noisy data."""
    import probe_dfix_weights as p
    text = p.micro(group)
    hkl = noisy_data(text, dmin, seed, relative)
    text = shelxl.edited(text, ls_cycles=cycles, add=[*restraints, *more])
    return text, hkl


def micro_flack(group="nonpolar", cycles=30, dmin=1.6, relative=0.06, restraints=()):
    """micro in a noncentrosymmetric group with Cu radiation and two S atoms (f'' = 0.56): shelxl prints Flack x."""
    import probe_dfix_weights as p
    text = p.micro(group)
    text = text.replace("CELL .71073", "CELL 1.54184").replace("SFAC C", "SFAC C S").replace("DISP C 0 0 0", "DISP $C 0.0181 0.0091 0\nDISP $S 0.3331 0.5567 0")
    text = text.replace("UNIT 24", "UNIT 16 8").replace("UNIT 6", "UNIT 4 2")
    lines = text.split("\n")
    out = []
    for line in lines:
        if line.startswith("C2 1 ") or line.startswith("C5 1 "):
            line = line.replace(" 1 ", " 2 ", 1).replace("C2", "S2", 1).replace("C5", "S5", 1)
        out.append(line)
    text = "\n".join(out)
    hkl = noisy_data(text, dmin, 144, relative)
    return shelxl.edited(text, ls_cycles=cycles, add=list(restraints)), hkl


def probe_structure(cycles=6, restraints=()):
    """tests/shelxl/probe.py: P2(1)/c, Co, O, N, C, a riding CH3 and a disordered water (FVAR 2)."""
    import probe
    text = probe.ins_text(cycles)
    hkl = probe.hkl_text(text, d_min=0.9, seed=3)
    if restraints:
        text = shelxl.edited(text, add=list(restraints))
    return text, hkl


def cases():
    out = {}
    # P-1, six C, 1.6 A data with 6 % relative noise: the weights are not the best, so the WGHT suggestion is not 0 0
    out["micro"] = lambda: micro(dmin=1.6, relative=0.06, cycles=30)
    out["micro_ls0"] = lambda: micro(cycles=0, dmin=1.6, relative=0.06)
    out["micro_dfix"] = lambda: micro(dmin=1.6, relative=0.06, cycles=30, restraints=(
        "DFIX 1.55 0.02 C1 C2", "DFIX 1.45 0.02 C3 C4", "SIMU 0.05 C1 C2 C3"))
    out["micro_polar"] = lambda: micro("polar", dmin=1.6, relative=0.06, cycles=30)
    out["micro_nonpolar"] = lambda: micro("nonpolar", dmin=1.6, relative=0.06, cycles=30)
    out["flack"] = lambda: micro_flack()
    out["flack_polar"] = lambda: micro_flack("polar")
    out["probe"] = lambda: probe_structure(30)
    out["probe_ls0"] = lambda: probe_structure(0)
    out["probe_dfix"] = lambda: probe_structure(30, restraints=("DFIX 1.52 0.02 C2 C3", "SADI 0.02 CO1 N1 CO1 O1"))
    return out


# ---- the runs --------------------------------------------------------------------------------------------------------------

def with_extra(ins_text, nextra, nrf="0", keyword=None, maxvec=None):
    """The L.S./CGLS line with `nrf` and `nextra` after the cycles (nextra None: the line as it is)."""
    out = []
    for record in lexer.lex(ins_text):
        if record.kind == lexer.INSTRUCTION and record.keyword in ("L.S.", "CGLS") and nextra is not None:
            words = record.words
            n = words[0] if words else "1"
            line = "%s %s %s %s" % (keyword or record.keyword, n, nrf, nextra)
            out.append(line if maxvec is None else line + " " + str(maxvec))
        else:
            out.extend(record.lines)
    return "\n".join(out) + "\n"


def run_shelxl(case, ins_text, hkl_text, tag, fab_text=None):
    directory = OUT / "shelxl" / case / tag
    directory.mkdir(parents=True, exist_ok=True)
    (directory / (NAME + ".ins")).write_text(ins_text)
    (directory / (NAME + ".hkl")).write_text(hkl_text)
    if fab_text is not None:
        (directory / (NAME + ".fab")).write_text(fab_text)
    for old in directory.glob(NAME + ".[lrf]*"):
        if old.suffix in (".lst", ".res", ".fcf"):
            old.unlink()
    done = shelxl.run(directory, NAME, flags=["-t1"], mem="2g")
    (directory / "stdout.txt").write_text(done.stdout)
    return directory


def run_takanawa(case, ins_text, hkl_text, tag, fab_text=None):
    from takanawa import job
    directory = OUT / "takanawa" / case / tag
    directory.mkdir(parents=True, exist_ok=True)
    (directory / (NAME + ".ins")).write_text(ins_text)
    (directory / (NAME + ".hkl")).write_text(hkl_text)
    if fab_text is not None:
        (directory / (NAME + ".fab")).write_text(fab_text)
    stream = io.StringIO()
    cwd = os.getcwd()
    os.chdir(directory)
    try:
        job.run(NAME, threads=1, stream=stream)
    finally:
        os.chdir(cwd)
    (directory / "stdout.txt").write_text(stream.getvalue())
    return directory


def tag_of(m, keyword=None, nrf="0", maxvec=None):
    tag = "m" + str(m).replace("-", "neg").replace(".", "p")
    if keyword and keyword != "L.S.":
        tag = keyword.lower() + "_" + tag
    if nrf != "0":
        tag += "_nrf" + str(nrf)
    if maxvec is not None:
        tag += "_v" + str(maxvec)
    return tag


# ---- reading and comparing -------------------------------------------------------------------------------------------------

FILES = ("stdout.txt", NAME + ".lst", NAME + ".res", NAME + ".fcf")
VOLATILE = re.compile(r"(Total elapsed|elapsed|finished at|Started at|started at|Maximum memory|Memory required|created by|"
                      r"^\s*$|Running|Command line|SHELXL-|Copyright|Date|Time|Uses|  \d\d:\d\d)")


def read(directory, name):
    path = Path(directory) / name
    return path.read_text(encoding="latin-1").splitlines() if path.exists() else []


def differences(a, b, name):
    la, lb = read(a, name), read(b, name)
    return [line for line in difflib.unified_diff(la, lb, lineterm="", n=0) if not line.startswith(("---", "+++", "@@"))]


def show_diff(a, b):
    for name in FILES:
        diff = differences(a, b, name)
        print("=== %s: %d differing lines" % (name, len(diff)))
        for line in diff[:120]:
            if not VOLATILE.search(line[1:]):
                print(line)


def summary(directory):
    """The lines with the numbers of interest from the standard output and name.lst."""
    keep = re.compile(r"(wR2|GooF|R1 =|parameters|Mean shift|Max\. shift|WGHT|REM |L\.S\.|CGLS|restraints|Flack|\*\*)")
    rows = []
    for name in ("stdout.txt", NAME + ".res"):
        for line in read(directory, name):
            if keep.search(line):
                rows.append("%s: %s" % (name[:6], line.rstrip()))
    return rows


def table_row(case, ins_text, hkl_text, tag, fab_text=None):
    """One line for the table of the findings: the statistics of both programs, the WGHT suggestions, the su compared."""
    from takanawa.dev import compare
    directory = OUT / "compare" / case / tag
    result = compare.compare(ins_text, hkl_text, directory, name=NAME, mem="2g", fab_text=fab_text)
    rows = {r.item: r for r in result.rows}
    pair = lambda item: "%s / %s" % (rows[item].shelxl, rows[item].takanawa) if item in rows else "-"
    suggestions = []
    for program in ("shelxl", "takanawa"):
        res = directory / program / (NAME + ".res")
        suggestions.append(shelxl.read_suggestion(res.read_text(encoding="latin-1")) if res.exists() and res.stat().st_size else None)
    su_rows = [r for r in result.rows if r.item.endswith(" su") and r.ok is not None]
    failing = [r.item for r in result.failures]
    notes = "; ".join(result.notes)
    return ("%-16s %-8s GooF %s | RGooF %s | wR2 %s | R1 %s | p %s | r %s | WGHT %s | su %d compared | fail %d %s %s"
            % (case, tag, pair("GooF"), pair("Restrained GooF"), pair("wR2"), pair("R1(all)"), pair("parameters"),
               pair("restraints"), " / ".join(str(x) for x in suggestions), len(su_rows), len(failing), failing[:6], notes))


def compare_both(case, ins_text, hkl_text, tag, fab_text=None):
    """takanawa.dev.compare on the input, and the WGHT of the end of both .res files."""
    from takanawa.dev import compare
    directory = OUT / "compare" / case / tag
    result = compare.compare(ins_text, hkl_text, directory, name=NAME, mem="2g", fab_text=fab_text)
    text = compare.format_comparison(result)
    suggestions = []
    for program in ("shelxl", "takanawa"):
        res = directory / program / (NAME + ".res")
        suggestions.append((program, shelxl.read_suggestion(res.read_text(encoding="latin-1")) if res.exists() else None))
    return text + "\nWGHT suggestion: " + ", ".join("%s %s" % x for x in suggestions) + "\nfailures: %d" % len(result.failures)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("command", choices=("shelxl", "takanawa", "diff", "cases", "summary", "compare", "table"))
    parser.add_argument("case", nargs="?")
    parser.add_argument("values", nargs="*")
    parser.add_argument("--program", default="shelxl")
    parser.add_argument("--keyword", default=None, help="CGLS instead of the L.S. of the case")
    parser.add_argument("--nrf", default="0")
    parser.add_argument("--maxvec", default=None)
    args = parser.parse_args(argv)
    table = cases()
    if args.command == "cases":
        print("\n".join(table))
        return 0
    if args.command == "diff":
        a, b = (OUT / args.program / args.case / tag_of(m, args.keyword, args.nrf, args.maxvec) for m in args.values[:2])
        show_diff(a, b)
        return 0
    if args.command == "summary":
        for m in args.values:
            print("--- m =", m)
            print("\n".join(summary(OUT / args.program / args.case / tag_of(m, args.keyword, args.nrf, args.maxvec))))
        return 0
    ins, hkl = table[args.case]()
    if args.command == "table":
        for m in args.values:
            print(table_row(args.case, with_extra(ins, m, args.nrf, args.keyword, args.maxvec), hkl,
                            tag_of(m, args.keyword, args.nrf, args.maxvec)), flush=True)
        return 0
    if args.command == "compare":
        for m in args.values:
            print("=== %s, nextra %s" % (args.case, m))
            print(compare_both(args.case, with_extra(ins, m, args.nrf, args.keyword, args.maxvec), hkl, tag_of(m, args.keyword, args.nrf, args.maxvec)))
        return 0
    runner = run_shelxl if args.command == "shelxl" else run_takanawa
    for m in args.values:
        text = with_extra(ins, m, args.nrf, args.keyword, args.maxvec)
        directory = runner(args.case, text, hkl, tag_of(m, args.keyword, args.nrf, args.maxvec))
        print("--- m =", m, directory)
        print("\n".join(summary(directory)))
    return 0


if __name__ == "__main__":
    sys.exit(main())
