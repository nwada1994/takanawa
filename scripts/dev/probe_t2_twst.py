"""Runs of shelxl for step T-2 (issue takanawa_private#13, TWST; docs/findings/hklf5-abin-twst.md, section `T-2`).

`PYTHONPATH=src env/bin/python scripts/dev/probe_t2_twst.py <family> [<family> ...]` runs a family of inputs with the TWST
lines `TWST_VALUES` gives it and prints, for each, the `Reflection statistics` block and what differs from the run without TWST
in name.lst, the terminal's output, name.res and name.fcf (the dates, the names, the times and the `TWST` echo left out).
`probe_t2_twst.py cmp <family> ...` runs takanawa on the inputs that a family wrote and lists what differs from shelxl: the
reflection sections, the su, the stops, the TWST line of the .res.  The inputs are written under out/t2/exp/<family>/<name>/ (git
does not take them).

Families (`FAMILIES`): `inversion` (`TWIN` alone and `TWIN -1 0 0 0 -1 0 0 0 -1 2`, with and without BASF), `general` (A: n = 2 and
n = -4, B: n = 3), `hklf5` (three and four domains), `exti` (EXTI with each of them), `format` and `format2` (the forms of the
TWST line), `places` and `unit` (where the line is), and `gap`, `gap2` ... `gap9` (the lines of HKLF 5 data that a component
counts and when SHELXL stops: section 2, item 7 of the findings).  `inversion()`, `general()` and `thin()` make the HKLF 4 twin
inputs of tests/shelxl/test_twst.py (the structure of a seed, an incomplete share of the indices)."""

from __future__ import annotations

import difflib
import re
import shutil
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[1] / "tests" / "shelxl"))

import hklf5_synth as hs                    # noqa: E402
from takanawa.dev import shelxl             # noqa: E402

ROOT = HERE.parents[1] / "out" / "t2" / "exp"

LAW2 = (1, 0, 0, 0, -1, 0, 0, 0, -1)
LAW3 = (0, 0, 1, 0, 1, 0, -1, 0, 0)
LAW4 = (0, 0, -1, 0, 1, 0, 1, 0, 0)
CELL = (7.914, 6.358, 10.858, 90.0, 97.5, 90.0)


def run(group, name, ins, hkl, flags=("-t1",)):
    """Write name.ins and name.hkl under out/t2/exp/<group>/<name>/ and run shelxl; the directory."""
    d = ROOT / group / name
    if d.exists():
        shutil.rmtree(d)
    d.mkdir(parents=True)
    (d / (name + ".ins")).write_text(ins if isinstance(ins, str) else "\n".join(ins) + "\n")
    (d / (name + ".hkl")).write_text(hkl if isinstance(hkl, str) else "\n".join(hkl) + "\n")
    proc = shelxl.run(d, name, flags=flags, mem="2g", timeout=1800)
    (d / "stdout.txt").write_text(proc.stdout)
    (d / "returncode").write_text(str(proc.returncode))
    return d


NOISE = re.compile(r"started at|finished at|created by SHELXL|Command line parameters|^\s*TWST|^\s+\d+\.\d\d: |Total elapsed|"
                   r"^\s*$|Time profile|^ ---+$")
CLOCK = re.compile(r"\s+at \d\d:\d\d:\d\d\s*$")


def normalised(text, name):
    """The lines of an output without what a different run name, date or TWST line changes."""
    out = []
    for line in text.splitlines():
        if NOISE.search(line):
            continue
        out.append(CLOCK.sub("", line.replace(name, "NAME")))
    return out


def files_of(d):
    name = d.name
    return {"lst": (d / (name + ".lst")).read_text(errors="replace") if (d / (name + ".lst")).exists() else "",
            "stdout": (d / "stdout.txt").read_text(errors="replace"),
            "res": (d / (name + ".res")).read_text(errors="replace") if (d / (name + ".res")).exists() else "",
            "fcf": (d / (name + ".fcf")).read_text(errors="replace") if (d / (name + ".fcf")).exists() else ""}


def statistics_block(lst):
    """The lines of `Reflection statistics` (the heading to the last row) and the error line that follows, if any."""
    lines = lst.splitlines()
    for i, line in enumerate(lines):
        if "Reflection statistics for" in line:
            block = []
            for text in lines[i:i + 12]:
                if text.strip().startswith("Time profile"):
                    break
                if text.strip():
                    block.append(text.rstrip())
            return block
    return ["(no Reflection statistics)"]


def stats_summary(lst):
    """The heading and the numbers of the block, compactly: (heading, d_min, [(label, found, possible)]) as one string."""
    block = statistics_block(lst)
    out = []
    for text in block:
        m = re.match(r"\s*Reflection statistics for (.*)", text)
        if m:
            out.append(m.group(1))
            continue
        m = re.match(r"\s*Number of data for d > ([\d.]+)A", text)
        if m:
            out.append("dmin " + m.group(1))
            continue
        m = re.match(r"\s*(Unique \D+?)\s+(\d+)\s+(\d+)\s*$", text)
        if m:
            label = (m.group(1).replace("Unique reflections", "R").replace("Friedel pairs", "F").replace("(point group)", "pt")
                     .replace("(Laue group)", "La").replace(" found", "f").replace(" possible", "p"))
            out.append("%s %s %s" % (label, m.group(2), m.group(3)))
            continue
        if "**" in text:
            out.append(text.strip())
    return " | ".join(out)


def diff(base, other, name_base, name_other):
    """What differs between two runs of the same input in the four outputs, as lines '<file>: -line' / '<file>: +line'."""
    a, b = files_of(base), files_of(other)
    out = []
    for key in ("lst", "stdout", "res", "fcf"):
        la = normalised(a[key], name_base)
        lb = normalised(b[key], name_other)
        for line in difflib.unified_diff(la, lb, lineterm="", n=0):
            if line.startswith(("---", "+++", "@@")):
                continue
            out.append("%s: %s" % (key, line))
    return out


def report(group, cases):
    """cases: [(name, ins, hkl)], the first the run without TWST; prints each run's statistics and its diff from the first."""
    base = None
    for name, ins, hkl in cases:
        d = run(group, name, ins, hkl)
        files = files_of(d)
        print("== %s: rc %s, res %d bytes, fcf %d bytes" % (name, (d / "returncode").read_text(), len(files["res"]), len(files["fcf"])))
        summary = stats_summary(files["lst"])
        print("   " + summary)
        if base is None:
            base = (d, name)
            continue
        if "TWST component number" in summary:
            tail = [l for l in files["lst"].splitlines() if l.strip()]
            print("   STOPPED: name.lst has %d lines, the last before the time profile: %s; the terminal ends with: %s"
                  % (len(files["lst"].splitlines()), [l.strip() for l in tail if "TWST component" in l], [l.strip() for l in files["stdout"].splitlines() if l.strip()][-8:-6]))
            continue
        changes = []
        for line in diff(base[0], d, base[1], name):
            if "Reflection statistics" in line or re.search(r"Number of data|Unique ", line):
                continue
            changes.append(line)
        for line in changes[:40]:
            print("   DIFF " + line)
        if len(changes) > 40:
            print("   DIFF ... %d more" % (len(changes) - 40))
    sys.stdout.flush()


def thin(hkl, keep=0.65, seed=5):
    """The reflection file with a share `keep` of its lines left (random, the terminating line kept): incomplete data, so that the
    indices a twin law makes are not all in the data."""
    import random
    rng = random.Random(seed)
    lines = hkl.splitlines() if isinstance(hkl, str) else list(hkl)
    body, end = lines[:-1], lines[-1]
    kept = [l for l in body if rng.random() < keep]
    return "\n".join(kept + [end]) + "\n"


# ---------------------------------------------------------------- the inputs

def with_twst(ins, value):
    """The .ins with `TWST value` just before FVAR (none for value None)."""
    if value is None:
        return ins
    return ins.replace("FVAR", "TWST %d\nFVAR" % value, 1)


def settle(ins, cycles):
    return re.sub(r"(?m)^L\.S\. \d+", "L.S. %d" % cycles, ins)


def inversion(basf, law, cycles=3, seed=79):
    """The inversion twin of probe_twin_synth.case: `law` is None (TWIN alone) or the nine numbers and n written."""
    import probe_twin_synth
    ins, hkl = probe_twin_synth.case(seed, .3, cycles=cycles)
    if law is not None:
        ins = ins.replace("TWIN\n", "TWIN %s\n" % law)
    if not basf:
        ins = ins.replace("BASF 0.2\n", "")
    return ins, hkl


def general(kind, basf, cycles=3, seed=79):
    """A general twin made as the adjustment inputs of the twins are (probe_twin_general_refine, _negative, _three), with the
    structure of `seed`: kind 'A2' (0 1 0 1 0 0 0 0 -1, n = 2), 'A-4' (n = -4), 'B3' (0 -1 0 1 -1 0 0 0 1, n = 3).  Returns
    (.ins, .hkl text): the data are the incomplete set of indices that `case` makes, the intensities those of the components."""
    import random
    import probe_twin_synth
    from takanawa import fourier_data
    from takanawa.shelx import build
    ins, hkl = probe_twin_synth.case(seed, .3, cycles=cycles)
    if kind == "B3":
        ins = re.sub(r"(?m)^CELL (\S+) (\S+) (\S+) (\S+) 90.0 90.0 90.0$", r"CELL \1 \2 \2 \4 90.0 90.0 60.0", ins).replace("LATT -1", "LATT 1")
        ins = "\n".join(line for line in ins.split("\n") if not line.startswith("SYMM "))
        ins = ins.replace("TWIN\nBASF 0.2", "TWIN 0 -1 0 1 -1 0 0 0 1 3\nBASF 0.15 0.2")
        matrix = np.array([[0, -1, 0], [1, -1, 0], [0, 0, 1]])
        laws = ((.55, np.eye(3, dtype=int)), (.18, matrix), (.27, matrix @ matrix))
        if not basf:
            ins = ins.replace("BASF 0.15 0.2\n", "")
    else:
        ins = re.sub(r"(?m)^CELL (\S+) (\S+) (\S+) (\S+) ", r"CELL \1 \2 \2 \4 ", ins)
        exchange = np.array([[0, 1, 0], [1, 0, 0], [0, 0, -1]])
        unit = np.eye(3, dtype=int)
        if kind == "A2":
            ins = ins.replace("TWIN\nBASF 0.2", "TWIN 0 1 0 1 0 0 0 0 -1 2\nBASF 0.2")
            laws = ((.7, unit), (.3, exchange))
        else:
            ins = ins.replace("TWIN\nBASF 0.2", "TWIN 0 1 0 1 0 0 0 0 -1 -4\nBASF 0.15 0.15 0.15")
            laws = ((.4, unit), (.25, exchange), (.2, -unit), (.15, -exchange))
        if not basf:
            ins = ins.replace("BASF 0.2\n", "").replace("BASF 0.15 0.15 0.15\n", "")
    xs = build.build(ins).xray_structure
    indices = [tuple(int(line[i:i + 4]) for i in (0, 4, 8)) for line in hkl.splitlines()[:-1]]
    intensity = np.zeros(len(indices))
    for fraction, law in laws:
        factors, _ = fourier_data.structure_factors([tuple(law @ h) for h in indices], xs.crystal_symmetry(), xs)
        intensity += fraction * np.abs(np.asarray(factors)) ** 2
    intensity *= 3000 / max(intensity)
    rng = random.Random(seed)
    lines = []
    for h, value in zip(indices, intensity):
        sigma = .03 * abs(value) + 2
        lines.append("%4d%4d%4d%8.2f%8.2f" % (*h, value + rng.gauss(0, sigma), sigma))
    lines.append("   0   0   0    0.00    0.00")
    return settle(ins, cycles), "\n".join(lines) + "\n"


def hklf5(regions, basf, seed=7, cycles=3, symbol="P 1 21/c 1", anomalous=False, extra=(), exti=None, d_min=0.9):
    """HKLF 5 data of `regions` domains (2, 3 or 4) of the structure of `seed`; BASF is given for all but the first when `basf`."""
    s = hs.structure(symbol, seed=seed, d_min=d_min, cell=CELL, anomalous=anomalous)
    laws = [LAW2, LAW3, LAW4][:regions - 1]
    fractions = [0.3, 0.2, 0.1][:regions - 1]
    lines, _ = hs.hklf5(s, laws, fractions, overlap=0.6, noise=1.0, seed=seed, extinction=exti)
    extra_lines = list(extra)
    if exti is not None:
        extra_lines.append("EXTI %g" % (exti * 0.6))
    ins = hs.ins_for(s, basf=fractions if basf else None, ls=cycles, extra_lines=extra_lines, lists=("LIST 6",))
    ins = ins.replace("FVAR 1.0", "FVAR 1.0")
    return ins, lines


def with_exti(ins, value=0.01):
    return ins.replace("FVAR", "EXTI %g\nFVAR" % value, 1)


TWST_VALUES = {
    "inv": [None, 0, 1, 2, 3, -1],
    "A2": [None, 0, 1, 2, 3, -1],
    "A-4": [None, 0, 1, 2, 3, 4, 5, -1],
    "B3": [None, 0, 1, 2, 3, 4, -1],
    "h5": [None, 0, 1, 2, 3, 4, 5],
}


def family_inversion():
    for law_name, law in (("alone", None), ("explicit", "-1 0 0 0 -1 0 0 0 -1 2")):
        for basf in (True, False):
            tag = "inv_%s_%s" % (law_name, "basf" if basf else "nobasf")
            ins, hkl = inversion(basf, law)
            hkl = thin(hkl)
            yield tag, [("%s_twst%s" % (tag, "none" if v is None else v), with_twst(ins, v), hkl) for v in TWST_VALUES["inv"]]


def family_general():
    for kind in ("A2", "A-4", "B3"):
        for basf in (True, False):
            tag = "gen_%s_%s" % (kind, "basf" if basf else "nobasf")
            ins, hkl = general(kind, basf)
            hkl = thin(hkl)
            yield tag, [("%s_twst%s" % (tag, "none" if v is None else v), with_twst(ins, v), hkl) for v in TWST_VALUES[kind]]


def family_hklf5():
    for regions in (3, 4):
        for basf in (True, False):
            tag = "h5_%dreg_%s" % (regions, "basf" if basf else "nobasf")
            ins, hkl = hklf5(regions, basf)
            yield tag, [("%s_twst%s" % (tag, "none" if v is None else v), with_twst(ins, v), hkl) for v in TWST_VALUES["h5"]]


def family_exti():
    ins, hkl = inversion(True, None)
    hkl = thin(hkl)
    yield "exti_inv_basf", [("exti_inv_basf_twst%s" % ("none" if v is None else v), with_twst(with_exti(ins), v), hkl)
                            for v in (None, 0, 1, 2, 3)]
    ins, hkl = general("A2", True)
    hkl = thin(hkl)
    yield "exti_A2_basf", [("exti_A2_basf_twst%s" % ("none" if v is None else v), with_twst(with_exti(ins), v), hkl)
                           for v in (None, 0, 1, 2, 3)]
    for basf in (True, False):
        ins, hkl = hklf5(2, basf, exti=0.05)
        tag = "exti_h5_%s" % ("basf" if basf else "nobasf")
        yield tag, [("%s_twst%s" % (tag, "none" if v is None else v), with_twst(ins, v), hkl) for v in (None, 0, 1, 2, 3)]


FORMATS = [("none", None), ("t1", "TWST 1"), ("t2", "TWST 2"), ("bare", "TWST"), ("abc", "TWST abc"), ("t1.5", "TWST 1.5"),
           ("t2.9", "TWST 2.9"), ("t0.5", "TWST 0.5"), ("t-0.5", "TWST -0.5"), ("t-2", "TWST -2"), ("t-5", "TWST -5"),
           ("t1_2", "TWST 1 2"), ("t2_1", "TWST 2 1"), ("tplus1", "TWST +1"), ("t2e0", "TWST 2e0"), ("t2su", "TWST 2(1)"),
           ("t1d0", "TWST 1D0"), ("t3.0", "TWST 3.0"), ("t100", "TWST 100")]


def family_format():
    """The forms of the TWST line: no number, not a number, more than one number, a fraction, a negative number."""
    ins, hkl = inversion(True, None)
    hkl = thin(hkl)
    yield "format_inv_basf", [("format_inv_basf_%s" % tag, with_twst_line(ins, line), hkl) for tag, line in FORMATS]
    ins, hkl = hklf5(3, True)
    yield "format_h5_basf", [("format_h5_basf_%s" % tag, with_twst_line(ins, line), hkl) for tag, line in FORMATS]


def with_twst_line(ins, line):
    return ins if line is None else ins.replace("FVAR", line + "\nFVAR", 1)


FORMATS2 = [("none", None)] + [("v%s" % v.replace(" ", "_"), "TWST %s" % v) for v in
                               ("0.4", "-0.4", "1.49", "-1.5", "2.5", "9", "10", "11", "99", "100", "-10", "-99", "0.0", "-0", "00002", "+2",
                                "2.", ".5", "1.9999999", "0.49999")]


def family_format2():
    ins, hkl = inversion(True, None)
    hkl = thin(hkl)
    yield "format2_inv_basf", [("format2_inv_basf_%s" % tag, with_twst_line(ins, line), hkl) for tag, line in FORMATS2]


def family_unit():
    """Where UNIT is needed: TWST between SFAC and UNIT, before SFAC, before CELL."""
    ins, hkl = inversion(True, None)
    hkl = thin(hkl)
    cases = [("none", ins), ("before_unit", ins.replace("UNIT", "TWST 0\nUNIT", 1)), ("before_sfac", ins.replace("SFAC", "TWST 0\nSFAC", 1)),
             ("before_symm", ins.replace("SYMM", "TWST 0\nSYMM", 1)), ("before_latt", ins.replace("LATT", "TWST 0\nLATT", 1)),
             ("after_cell", ins.replace("ZERR", "TWST 0\nZERR", 1)), ("before_disp", ins.replace("DISP", "TWST 0\nDISP", 1)),
             ("twin_before_unit", ins.replace("UNIT", "TWIN\nUNIT", 1))]
    yield "unit_inv_basf", [("unit_inv_basf_%s" % tag, ins_, hkl) for tag, ins_ in cases]


def family_gap():
    """HKLF 5 data with the batches 1 and -3 only (no line of the batch 2) and two BASF values: is TWST 2 out of range?"""
    s = hs.structure("P 1 21/c 1", seed=7, d_min=0.9, cell=CELL)
    idx = s.indices[:400]
    groups = [[(hs.apply_law(LAW3, h), -3), (h, 1)] for h in idx]
    lines = hs.raw_lines(s, groups, lambda b: 0.7 if abs(b) == 1 else 0.2, noise=1.0)
    ins = hs.ins_for(s, basf=[0.3, 0.2], ls=0, lists=("LIST 6",))
    yield "gap_h5", [("gap_h5_twst%s" % ("none" if v is None else v), with_twst(ins, v), lines) for v in (None, 0, 1, 2, 3, 4)]
    # batches 1 and 3 together with a line of batch 2 only as a positive line of a group of its own
    groups2 = groups + [[(hs.apply_law(LAW2, h), 2)] for h in idx[:10]]
    lines2 = hs.raw_lines(s, groups2, lambda b: 0.7 if abs(b) == 1 else 0.2, noise=1.0)
    yield "gap2_h5", [("gap2_h5_twst%s" % ("none" if v is None else v), with_twst(ins, v), lines2) for v in (None, 2)]


def family_gap2():
    """Which lines make TWST k valid and what they count: negative lines only, positive lines only, both."""
    s = hs.structure("P 1 21/c 1", seed=7, d_min=0.9, cell=CELL)
    idx = s.indices
    scale = lambda b: 0.7 if abs(b) == 1 else 0.3
    ins = hs.ins_for(s, basf=[0.3], ls=0, lists=("LIST 6",))
    cases = {
        "v1_neg50_pos100": [[(hs.apply_law(LAW2, h), -2), (h, 1)] for h in idx[:50]] + [[(h, 1)] for h in idx[50:300]]
        + [[(hs.apply_law(LAW2, h), 2)] for h in idx[100:200]],
        "v2_neg50": [[(hs.apply_law(LAW2, h), -2), (h, 1)] for h in idx[:50]] + [[(h, 1)] for h in idx[50:300]],
        "v3_pos100": [[(h, 1)] for h in idx[:300]] + [[(hs.apply_law(LAW2, h), 2)] for h in idx[100:200]],
        "v4_pos_first": [[(hs.apply_law(LAW2, h), 2)] for h in idx[100:200]] + [[(h, 1)] for h in idx[:300]],
        "v5_neg_last_pos": [[(hs.apply_law(LAW2, h), -2), (h, 1)] for h in idx[:50]] + [[(hs.apply_law(LAW2, h), 2)] for h in idx[100:200]]
        + [[(h, 1)] for h in idx[50:300]],
    }
    for name, groups in cases.items():
        lines = hs.raw_lines(s, groups, scale, noise=1.0)
        yield "gap2_" + name, [("gap2_%s_twst%s" % (name, "none" if v is None else v), with_twst(ins, v), lines) for v in (None, 2)]


def family_gap3():
    s = hs.structure("P 1 21/c 1", seed=7, d_min=0.9, cell=CELL)
    idx = s.indices
    scale = lambda b: 0.7 if abs(b) == 1 else 0.3
    ins2 = hs.ins_for(s, basf=[0.3, 0.2], ls=0, lists=("LIST 6",))
    cases = {
        "w1_pos100_basf2": ([[(h, 1)] for h in idx[:300]] + [[(hs.apply_law(LAW2, h), 2)] for h in idx[100:200]], ins2),
        "w2_neg3_pos2_100": ([[(hs.apply_law(LAW3, h), -3), (h, 1)] for h in idx[:300]] + [[(hs.apply_law(LAW2, h), 2)] for h in idx[100:200]], ins2),
        "w3_neg3_pos2_10": ([[(hs.apply_law(LAW3, h), -3), (h, 1)] for h in idx[:300]] + [[(hs.apply_law(LAW2, h), 2)] for h in idx[100:110]], ins2),
        "w4_neg3_pos2_1": ([[(hs.apply_law(LAW3, h), -3), (h, 1)] for h in idx[:300]] + [[(hs.apply_law(LAW2, h), 2)] for h in idx[100:101]], ins2),
        "w5_pos2_10": ([[(h, 1)] for h in idx[:300]] + [[(hs.apply_law(LAW2, h), 2)] for h in idx[100:110]], hs.ins_for(s, basf=[0.3], ls=0, lists=("LIST 6",))),
    }
    for name, (groups, ins) in cases.items():
        lines = hs.raw_lines(s, groups, scale, noise=1.0)
        yield "gap3_" + name, [("gap3_%s_twst%s" % (name, "none" if v is None else v), with_twst(ins, v), lines) for v in (None, 2, 3)]


def family_gap4():
    s = hs.structure("P 1 21/c 1", seed=7, d_min=0.9, cell=CELL)
    idx = s.indices
    scale = lambda b: 0.7 if abs(b) == 1 else 0.3
    ins = hs.ins_for(s, basf=[0.3, 0.2], ls=0, lists=("LIST 6",))
    base = [[(hs.apply_law(LAW3, h), -3), (h, 1)] for h in idx[:300]]
    cases = {
        "x1_first10": base + [[(hs.apply_law(LAW2, h), 2)] for h in idx[:10]],
        "x2_100_110": base + [[(hs.apply_law(LAW2, h), 2)] for h in idx[100:110]],
        "x3_first1": base + [[(hs.apply_law(LAW2, h), 2)] for h in idx[:1]],
        "x4_first10_nolaw": base + [[(h, 2)] for h in idx[:10]],
        "x5_idx400_410": base + [[(hs.apply_law(LAW2, h), 2)] for h in idx[400:410]],
        "x6_first10_basf1": base + [[(hs.apply_law(LAW2, h), 2)] for h in idx[:10]],
    }
    for name, groups in cases.items():
        lines = hs.raw_lines(s, groups, scale, noise=1.0)
        yield "gap4_" + name, [("gap4_%s_twst%s" % (name, "none" if v is None else v), with_twst(ins, v), lines) for v in (None, 2)]


GAP5_N = (321, 322, 323, 324, 325, 326, 327, 328, 329)


def family_gap5():
    s = hs.structure("P 1 21/c 1", seed=7, d_min=0.9, cell=CELL)
    idx = s.indices
    scale = lambda b: 0.7 if abs(b) == 1 else 0.3
    ins = hs.ins_for(s, basf=[0.3, 0.2], ls=0, lists=("LIST 6",))
    cases = {}
    for n in GAP5_N:
        base = [[(hs.apply_law(LAW3, h), -3), (h, 1)] for h in idx[:n]]
        cases["y%d" % n] = base + [[(hs.apply_law(LAW2, h), 2)] for h in idx[:10]]
    for name, groups in cases.items():
        lines = hs.raw_lines(s, groups, scale, noise=1.0)
        yield "gap5_" + name, [("gap5_%s_twst%s" % (name, "none" if v is None else v), with_twst(ins, v), lines) for v in (None, 2)]


def family_gap6():
    s = hs.structure("P 1 21/c 1", seed=7, d_min=0.9, cell=CELL)
    idx = s.indices
    scale = lambda b: 0.7 if abs(b) == 1 else 0.3
    ins = hs.ins_for(s, basf=[0.3, 0.2], ls=0, lists=("LIST 6",))
    base = [[(hs.apply_law(LAW3, h), -3), (h, 1)] for h in idx[:330]]
    pos = [[(hs.apply_law(LAW2, h), 2)] for h in idx[:10]]
    cases = {"z1_first": pos + base, "z2_middle": base[:100] + pos + base[100:], "z3_end": base + pos,
             "z4_ten_composites": base + [[(hs.apply_law(LAW2, h), -2), (hs.apply_law(LAW2, h) if False else h, 1)] for h in idx[330:340]],
             "z5_end_100": base + [[(hs.apply_law(LAW2, h), 2)] for h in idx[:100]]}
    for name, groups in cases.items():
        lines = hs.raw_lines(s, groups, scale, noise=1.0)
        yield "gap6_" + name, [("gap6_%s_twst%s" % (name, "none" if v is None else v), with_twst(ins, v), lines) for v in (None, 2)]


def family_gap7():
    s = hs.structure("P 1 21/c 1", seed=7, d_min=0.9, cell=CELL)
    idx = s.indices
    scale = lambda b: 0.7 if abs(b) == 1 else 0.3
    ins = hs.ins_for(s, basf=[0.3, 0.2], ls=0, lists=("LIST 6",))
    base = [[(hs.apply_law(LAW3, h), -3), (h, 1)] for h in idx[:321]]
    pos = [[(hs.apply_law(LAW2, h), 2)] for h in idx[:10]]
    cases = {"q1_extra_single_321": base + [[(idx[321], 1)]] + pos,
             "q2_extra_single_400": base + [[(idx[400], 1)]] + pos,
             "q3_extra_pair_330": base + [[(hs.apply_law(LAW3, idx[330]), -3), (idx[330], 1)]] + pos,
             "q4_extra_single_0": base + [[(idx[0], 1)]] + pos,
             "q5_two_singles": base + [[(idx[400], 1)], [(idx[401], 1)]] + pos,
             "q6_single_pos2": base + [[(hs.apply_law(LAW2, idx[20]), 2)]] + pos}
    for name, groups in cases.items():
        lines = hs.raw_lines(s, groups, scale, noise=1.0)
        yield "gap7_" + name, [("gap7_%s_twst%s" % (name, "none" if v is None else v), with_twst(ins, v), lines) for v in (None, 2)]


def family_gap8():
    s = hs.structure("P 1 21/c 1", seed=7, d_min=0.9, cell=CELL)
    idx = s.indices
    scale = lambda b: 0.7 if abs(b) == 1 else 0.3
    ins1 = hs.ins_for(s, basf=[0.3], ls=0, lists=("LIST 6",))
    ins2 = hs.ins_for(s, basf=[0.3, 0.2], ls=0, lists=("LIST 6",))
    cases = {}
    for n in (330, 600):
        cases["r%d_two_region" % n] = ([[(hs.apply_law(LAW2, h), -2), (h, 1)] for h in idx[:n]] + [[(hs.apply_law(LAW2, h), 2)] for h in idx[:10]], ins1)
        cases["r%d_three_region_neg2" % n] = ([[(hs.apply_law(LAW2, h), -2), (h, 1)] for h in idx[:n]] + [[(hs.apply_law(LAW2, h), 2)] for h in idx[:10]], ins2)
        cases["r%d_three_region_neg3" % n] = ([[(hs.apply_law(LAW3, h), -3), (h, 1)] for h in idx[:n]] + [[(hs.apply_law(LAW3, h), 3)] for h in idx[:10]], ins2)
        cases["r%d_singles_pos2" % n] = ([[(h, 1)] for h in idx[:n]] + [[(hs.apply_law(LAW2, h), 2)] for h in idx[:10]], ins2)
        cases["r%d_singles_pos2_basf1" % n] = ([[(h, 1)] for h in idx[:n]] + [[(hs.apply_law(LAW2, h), 2)] for h in idx[:10]], ins1)
    for name, (groups, ins) in cases.items():
        lines = hs.raw_lines(s, groups, scale, noise=1.0)
        k = 3 if "neg3" in name else 2
        yield "gap8_" + name, [("gap8_%s_twst%s" % (name, "none" if v is None else v), with_twst(ins, v), lines) for v in (None, k)]


def family_gap9():
    s = hs.structure("P 1 21/c 1", seed=7, d_min=0.9, cell=CELL)
    idx = s.indices
    scale = lambda b: 0.7 if abs(b) == 1 else 0.3
    ins1 = hs.ins_for(s, basf=[0.3], ls=0, lists=("LIST 6",))
    ins2 = hs.ins_for(s, basf=[0.3, 0.2], ls=0, lists=("LIST 6",))
    cases = {}
    for n in (330, 600):
        # domain 2 only lines at the end, indices that no component line has
        cases["s%d_two_region" % n] = ([[(hs.apply_law(LAW2, h), -2), (h, 1)] for h in idx[:n]] + [[(hs.apply_law(LAW2, h), 2)] for h in idx[650:690]], ins1)
        cases["s%d_three_region_pos2" % n] = ([[(hs.apply_law(LAW3, h), -3), (h, 1)] for h in idx[:n]] + [[(hs.apply_law(LAW2, h), 2)] for h in idx[650:690]], ins2)
        cases["s%d_three_region_neg2neg3" % n] = ([[(hs.apply_law(LAW3, h), -3), (hs.apply_law(LAW2, h), -2), (h, 1)] for h in idx[:n]]
                                                  + [[(hs.apply_law(LAW2, h), 2)] for h in idx[650:690]], ins2)
    for name, (groups, ins) in cases.items():
        lines = hs.raw_lines(s, groups, scale, noise=1.0)
        yield "gap9_" + name, [("gap9_%s_twst%s" % (name, "none" if v is None else v), with_twst(ins, v), lines) for v in (None, 2, 3)]


def family_places():
    """TWST before TWIN and BASF, after HKLF, twice, with a comment, in lower case, with a residue-like prefix."""
    ins, hkl = inversion(True, None)
    hkl = thin(hkl)
    base = ins
    cases = [("none", base)]
    cases.append(("before_twin", base.replace("TWIN\n", "TWST 0\nTWIN\n")))
    cases.append(("after_hklf", base.replace("HKLF 4", "HKLF 4\nTWST 0")))
    cases.append(("twice_0_2", with_twst_line(with_twst_line(base, "TWST 0"), "TWST 2")))
    cases.append(("twice_2_0", with_twst_line(with_twst_line(base, "TWST 2"), "TWST 0")))
    cases.append(("lower", with_twst_line(base, "twst 0")))
    cases.append(("comment", with_twst_line(base, "TWST 0 = comment")))
    cases.append(("continued", with_twst_line(base, "TWST =\n 0")))
    cases.append(("before_cell", base.replace("CELL", "TWST 0\nCELL", 1)))
    cases.append(("in_atoms", base.replace("S1 ", "TWST 0\nS1 ", 1)))
    yield "places_inv_basf", [("places_inv_basf_%s" % tag, ins_, hkl) for tag, ins_ in cases]


FAMILIES = {"inversion": family_inversion, "general": family_general, "hklf5": family_hklf5, "exti": family_exti,
            "format": family_format, "places": family_places, "format2": family_format2, "unit": family_unit, "gap": family_gap, "gap2": family_gap2, "gap3": family_gap3, "gap4": family_gap4, "gap5": family_gap5, "gap6": family_gap6, "gap7": family_gap7, "gap8": family_gap8, "gap9": family_gap9}


# ---------------------------------------------------------------- takanawa against the runs of shelxl

TAK = HERE.parents[1] / "out" / "t2" / "tak"


def tail_after_heading(lst):
    """The lines from the heading of the statistics to the time profile (for the runs that stop there)."""
    lines = lst.splitlines()
    start = next((i for i, l in enumerate(lines) if "Reflection statistics for" in l), None)
    if start is None:
        return []
    stop = next((i for i, l in enumerate(lines) if "Time profile" in l), len(lines))
    return [l.rstrip() for l in lines[start:stop + 1]]


def compare_run(group, d, relative=0.015):
    """Run takanawa on the input of the shelxl run `d` and list what differs: the reflection sections of the listing, the errors
    of the terminal, the su of the parameters and of the atoms, the .res (the lines that SHELXL leaves out of the comparison: the
    date, the name), the .fcf header."""
    import io
    from takanawa import job
    from takanawa.dev import listing_reflections_check as lrc
    name = d.name
    t = TAK / group / name
    if t.exists():
        shutil.rmtree(t)
    t.mkdir(parents=True)
    for suffix in (".ins", ".hkl"):
        shutil.copy(d / (name + suffix), t / (name + suffix))
    buf = io.StringIO()
    problems = []
    try:
        job.run(t / name, threads=1, stream=buf)
    except Exception as e:      # noqa: BLE001
        return ["takanawa raised %s: %s" % (type(e).__name__, e)]
    shelxl_lst = (d / (name + ".lst")).read_text(errors="replace")
    tak_lst = (t / (name + ".lst")).read_text(encoding="latin-1")
    stops = [l.strip() for l in shelxl_lst.splitlines() if "No reflections with given TWST" in l]
    tak_stops = [l.strip() for l in tak_lst.splitlines() if l.strip().startswith("**") and "TWST" in l]
    stop_text = (d / "stdout.txt").read_text(errors="replace")
    other_stars = lambda text: [l.strip() for l in text.splitlines() if l.strip().startswith("**") and "Cell contents" not in l
                                and "Warning" not in l and "MERG code" not in l and "Analysis" not in l]
    if other_stars(stop_text) != other_stars(buf.getvalue()):
        problems.append("terminal errors: shelxl %s, takanawa %s" % (other_stars(stop_text), other_stars(buf.getvalue())))
    if stops or tak_stops:
        a, b = tail_after_heading(shelxl_lst), tail_after_heading(tak_lst)
        a = [l for l in a if not re.match(r"\s+\d+\.\d\d:", l)]
        b = [l for l in b if not re.match(r"\s+\d+\.\d\d:", l)]
        if a != b:
            problems.append("stop: shelxl %r, takanawa %r" % (a, b))
        for suffix in (".res", ".fcf"):
            sz = len((d / (name + suffix)).read_bytes()) if (d / (name + suffix)).exists() else None
            tz = len((t / (name + suffix)).read_bytes()) if (t / (name + suffix)).exists() else None
            if sz != tz:
                problems.append("%s size: shelxl %s, takanawa %s" % (suffix, sz, tz))
        return problems
    diff = lrc.differences(shelxl_lst, tak_lst)
    if diff:
        problems.append("reflection sections: " + " / ".join(l for l in diff if l.startswith(("+", "-")) and not l.startswith(("+++", "---")))[:400])
    sh, tk = shelxl.read_listing(shelxl_lst), shelxl.read_listing(tak_lst)
    for key, (value, su) in sh.parameters.items():
        other = tk.parameters.get(key)
        if other is None:
            problems.append("parameter %s missing in takanawa" % key)
        elif su and abs(other[1] - su) > relative * su + 6e-6:
            problems.append("su of %s: shelxl %g, takanawa %g" % (key, su, other[1]))
    for a, b in zip(sh.atoms, tk.atoms):
        for x, y in zip(a.su, b.su):
            if x is not None and y is not None and abs(x - y) > relative * abs(x) + 6e-6:
                problems.append("su of atom %s: shelxl %g, takanawa %g" % (a.name, x, y))
                break
    # the .res: all lines but the title, the date and the TWST
    def res_lines(path):
        return [l.rstrip() for l in path.read_text(errors="replace").splitlines() if not l.startswith(("TITL", "REM ")) and name not in l
                and "created by" not in l]
    ra, rb = res_lines(d / (name + ".res")), res_lines(t / (name + ".res"))
    twst_a, twst_b = [l for l in ra if l.upper().startswith("TWST")], [l for l in rb if l.upper().startswith("TWST")]
    if twst_a != twst_b:
        problems.append(".res TWST lines: shelxl %s, takanawa %s" % (twst_a, twst_b))
    keyed = lambda lines: [l for l in lines if l.split() and l.split()[0] in ("TWIN", "BASF", "TWST", "EXTI", "FVAR", "WGHT", "HKLF", "LIST")]
    if [l.split()[:1] for l in keyed(ra)] != [l.split()[:1] for l in keyed(rb)]:
        problems.append(".res instruction order: shelxl %s, takanawa %s" % ([l.split()[0] for l in keyed(ra)], [l.split()[0] for l in keyed(rb)]))
    return problems


def compare_all(families):
    names = {"inversion": "inversion", "general": "general", "hklf5": "hklf5", "exti": "exti", "format": "format", "format2": "format2"}
    bad = 0
    for family in families:
        root = ROOT / names.get(family, family)
        for d in sorted(root.iterdir()):
            problems = compare_run(root.name, d)
            print("%-6s %s" % ("OK" if not problems else "DIFF", d.name))
            for problem in problems:
                print("        " + problem)
            bad += bool(problems)
    print("%d runs differ" % bad)


def main(argv):
    if argv and argv[0] == "cmp":
        compare_all(argv[1:])
        return
    for family in argv or list(FAMILIES):
        for group, cases in FAMILIES[family]():
            print("#### %s" % group)
            report("%s" % family, cases)


if __name__ == "__main__":
    main(sys.argv[1:])
