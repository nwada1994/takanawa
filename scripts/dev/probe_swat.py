"""SWAT against SHELXL (step 27b).

One case = one input run through SHELXL and takanawa with LIST 6 + FMAP 2 + PLAN 20 (parameters,
su, R1, wR2, GooF, the .lst lines and the Most Disagreeable table, the LIST 6 .fcf, the Q peaks of
the .res), a LIST 4 run for the .fcf, and, with `--control`, the same input without SWAT
(compare.compare only).  Everything goes below out/swat/cmp/<name>.

    PYTHONPATH=src env/bin/python scripts/dev/probe_swat.py NAME [NAME ...] [--control] [--no-list4]

NAME is a key of CASES (synthetic: a micro model whose intensities are multiplied by the squared
A(s) = 1 - g exp(-8 pi^2 U s^2) of the true g and U, with the spacing limited to 6.5 A, the form
that docs/findings/swat.md settles) or `cod:<number>[:ls0]` (a deposit; its intensities get the
same multiplier, with the `g` and `u` of CODS).
"""
from __future__ import annotations

import json
import math
import os
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[1] / "tests" / "shelxl"))

import hinputs                                                # noqa: E402
import probe_restraints_survey as survey                     # noqa: E402
from takanawa import job                                      # noqa: E402
from takanawa.dev import cifref, compare, fcf_check, fourier_check, listing_check, shelxl  # noqa: E402
from takanawa.shelx import build, insfile, lexer              # noqa: E402

# the cell of survey.micro() is 14 x 15 x 16 A, orthorhombic; these are its settings
SETTINGS = {
    "p-1": ("1", ""),
    "p2m": ("1", "SYMM -X,Y,-Z"),
    "p1": ("-1", ""),
    "p21": ("-1", "SYMM -X,0.5+Y,-Z"),
    "c2": ("-7", "SYMM -X,Y,-Z"),
    "p212121": ("-1", "SYMM 0.5-X,-Y,0.5+Z\nSYMM -X,0.5+Y,0.5-Z\nSYMM 0.5+X,0.5-Y,-Z"),
    "pna21": ("-1", "SYMM -X,-Y,0.5+Z\nSYMM 0.5+X,0.5-Y,Z\nSYMM 0.5-X,0.5+Y,0.5+Z"),
    # the space groups of the second hold-out (docs/findings/swat.md)
    "p21c": ("1", "SYMM -X,0.5+Y,0.5-Z"),
    "p2122": ("-1", "SYMM -X,-Y,Z\nSYMM 0.5-X,0.5+Y,-Z\nSYMM 0.5+X,0.5-Y,-Z"),
}
POLAR_AXES = {"p1": "xyz", "p21": "y", "c2": "y", "pna21": "z"}
CELL = {"x": 14.0, "y": 15.0, "z": 16.0}

# stage: tuning (the inputs the implementation was looked at on) or holdout (chosen before looking,
# docs/findings/swat.md "held-out inputs").  kind, seed, g and u (the correction put into the data),
# start (the numbers of the SWAT line), extra instructions, WGHT, L.S., OSF
CASES = {
    # tuning
    "t-p-1-14": dict(kind="p-1", seed=14, g=.6, u=3.0, start="0.3 2", clamp=True),
    "t-p212121-79": dict(kind="p212121", seed=79, g=.5, u=2.0, start="0.4 2.5"),
    "t-p212121-79-far": dict(kind="p212121", seed=79, g=.5, u=2.0, start="0.3 4"),
    "t-p-1-14b": dict(kind="p-1", seed=14, g=.6, u=3.0, start="0.3 2"),
    "t-p-1-14-g0": dict(kind="p-1", seed=14, g=.6, u=3.0, start="0 2"),
    "t-p-1-14-def": dict(kind="p-1", seed=14, g=.6, u=3.0, start=""),
    "t-p-1-14-gonly": dict(kind="p-1", seed=14, g=.6, u=3.0, start=".4"),
    "t-p-1-14-damp": dict(kind="p-1", seed=14, g=.6, u=3.0, start="0.4 2.5", extra="DAMP 5 10\n"),
    "t-p-1-14-dfix": dict(kind="p-1", seed=14, g=.6, u=3.0, start="0.4 2.5",
                          extra="DFIX 1.45 .02 C1 C2\n"),
    "t-p212121-79-dfix-damp": dict(kind="p212121", seed=79, g=.5, u=2.0, start="0.4 2.5",
                                   extra="DAMP 5 10\nDFIX 1.45 .02 C1 C2\nSIMU 0.04 C2 C3 C4\n"),
    # no signal: the intensities carry no multiplier (g = 0), SWAT alone; takanawa stops (R2)
    "t-nosignal-p212121-79": dict(kind="p212121", seed=79, g=0.0, u=1.0, start=""),
    "t-nosignal-p-1-14": dict(kind="p-1", seed=14, g=0.0, u=1.0, start="0.4 2.5"),
    # the restraints and EADP with SWAT
    "t-r-dang": dict(kind="p-1", seed=14, g=.6, u=3.0, start="0.4 2.5", extra="DANG 2.5 .04 C1 C3\n"),
    "t-r-sadi": dict(kind="p-1", seed=14, g=.6, u=3.0, start="0.4 2.5", extra="SADI .02 C1 C2 C3 C4\n"),
    "t-r-flat": dict(kind="p-1", seed=14, g=.6, u=3.0, start="0.4 2.5", extra="FLAT .1 C1 C2 C3 C4\n"),
    "t-r-delu": dict(kind="p-1", seed=14, g=.6, u=3.0, start="0.4 2.5", extra="DELU .01 C1 C2 C3\n"),
    "t-r-rigu": dict(kind="p-1", seed=14, g=.6, u=3.0, start="0.4 2.5", extra="RIGU .004 C1 C2 C3\n"),
    "t-r-isor": dict(kind="p-1", seed=14, g=.6, u=3.0, start="0.4 2.5", extra="ISOR .1 C1 C2 C3\n"),
    "t-r-eadp": dict(kind="p-1", seed=14, g=.6, u=3.0, start="0.4 2.5", extra="EADP C2 C3\n"),
    "t-r-conn": dict(kind="p-1", seed=14, g=.6, u=3.0, start="0.4 2.5", extra="CONN 4 C1\n"),
    # the restraints that EXTI was compared with and SWAT was not (step 27b, review R3)
    "t-r-simu": dict(kind="p-1", seed=14, g=.6, u=3.0, start="0.4 2.5", extra="SIMU .04 C1 C2 C3\n"),
    "t-r-chiv": dict(kind="p-1", seed=14, g=.6, u=3.0, start="0.4 2.5", extra="CHIV 0 .1 C3\n"),
    "t-r-bind-free": dict(kind="p-1", seed=14, g=.6, u=3.0, start="0.4 2.5",
                          extra="BIND C1 C4\nFREE C2 C3\n"),
    # L.S. 0 (the osf of the input is kept)
    "t-ls0-p-1-14": dict(kind="p-1", seed=14, g=.6, u=3.0, start="0.4 2.5", ls=0, osf=".8"),
    "t-ls0-p212121-79": dict(kind="p212121", seed=79, g=.5, u=2.0, start="0.3 2", ls=0, osf="1.2"),
    # hold-out (chosen before looking, docs/findings/swat.md "held-out inputs")
    "h-p-1-109": dict(kind="p-1", seed=109, g=.45, u=2.5, start="0.3 2"),
    "h-pna21-113": dict(kind="pna21", seed=113, g=.35, u=3.5, start="0.25 3", extra="DAMP 5 10\n"),
    "h-p21-127": dict(kind="p21", seed=127, g=.6, u=1.8, start="0.5 2.5",
                      extra="DFIX 1.45 .02 C1 C2\n"),
    "h-c2-131": dict(kind="c2", seed=131, g=.4, u=2.8, start="",
                     extra="DAMP 5 10\nDFIX 1.45 .02 C1 C2\n"),
    "h-p212121-139": dict(kind="p212121", seed=139, g=.3, u=4.0, start=".2"),
    "h-ls0-p-1-137": dict(kind="p-1", seed=137, g=.5, u=2.0, start="0.4 3", ls=0, osf="1.3"),
    "h-ls0-pna21-149": dict(kind="pna21", seed=149, g=.3, u=3.0, start="0.25 2", ls=0, osf=".8"),
    # the second hold-out, for the Q peaks (fixed before the review fixes were run; the one run
    # comes after all of them)
    "h2-p21c-151": dict(kind="p21c", seed=151, g=.55, u=2.2, start="0.4 2.5"),
    "h2-p2122-157": dict(kind="p2122", seed=157, g=.4, u=3.2, start="0.3 3"),
}


def synthetic(spec):
    latt, symm = SETTINGS[spec["kind"]]
    base = survey.micro().replace("L.S. 1", "L.S. %d" % spec.get("ls", 80))
    if spec["kind"] != "p-1":
        base = base.replace("LATT 1\n", "LATT %s\n%s\n" % (latt, symm) if symm else "LATT %s\n" % latt)
        base = base.replace("SFAC C\nDISP C 0 0 0\nUNIT 12",
                            "SFAC C S\nDISP C 0 0 0\nDISP S .3 .8 0\nUNIT 5 1").replace("C1 1 ", "C1 2 ")
    else:
        base = base.replace("LATT 1\n", "LATT 1\n%s\n" % symm if symm else "LATT 1\n")
    base = base.replace("WGHT .03 .5", "WGHT " + spec.get("wght", ".03 .5"))
    if "osf" in spec:
        base = base.replace("FVAR .8", "FVAR " + spec["osf"])
    hkl = survey.probe.hkl_text(base, d_min=1.0, seed=spec["seed"])
    hkl = with_solvent(hkl, spec["g"], spec["u"], spec.get("clamp", False))
    ins = base.replace("FVAR", spec.get("extra", "") + "SWAT %s\nFVAR" % spec["start"], 1)
    return ins, hkl, spec["kind"]


def with_solvent(hkl, g, u, clamp=False):
    """The intensities times A(s)^2, A = 1 - g exp(-8 pi^2 u s^2), with s^2 >= 1/(4 * 6.5^2) if
    `clamp` (the form of L.S. 0; the cycles of the least squares have none); the cell of
    survey.micro() is 14 x 15 x 16 A orthogonal."""
    rows = []
    for line in hkl.splitlines():
        try:
            h, k, l = (int(line[i:i + 4]) for i in (0, 4, 8))
            intensity, sigma = float(line[12:20]), float(line[20:28])
        except ValueError:
            rows.append(line)
            continue
        s2 = ((h / 14) ** 2 + (k / 15) ** 2 + (l / 16) ** 2) / 4
        if clamp:
            s2 = max(s2, 1 / (4 * 6.5 ** 2))
        a = 1 - g * math.exp(-8 * math.pi ** 2 * u * s2)
        rows.append("%4d%4d%4d%8.2f%8.2f" % (h, k, l, intensity * a * a, sigma))
    return "\n".join(rows) + "\n"


# real structures (tests/data/cod): the intensities get the multiplier of the true g and U
# (the cell of the deposit), the SWAT line the start.  `cod:<number>[:variant]`: the variant is
# "ls0", or the riding groups of the deposit as AFIX with their coordinates ("" ), as HFIX
# ("hfix": the hydrogen atoms are taken out and every group comes back as HFIX m n parent), or
# AFIX 147 changed to AFIX 83 ("afix83") or HFIX 147 to HFIX 83 ("hfix83"); "no13" in the variant
# takes the AFIX 13 groups out (their hydrogen atoms too), so that a group with a torsion
# (33, 147, 163) is not together with an AFIX 13 (the policy refuses that pair)
CODS = {
    # tuning
    "2243923": dict(g=.45, u=2.2, start="0.35 2.5"),
    # the riding groups of the review R3: AFIX/HFIX 33 and 163 (a deposit with both), 147 and 83
    # (four hydroxyl groups), 13 (a deposit with two and no other torsion group)
    "1571068": dict(g=.45, u=2.2, start="0.35 2.5"),
    "2244034": dict(g=.45, u=2.2, start="0.35 2.5"),
    "1569406": dict(g=.45, u=2.2, start="0.35 2.5"),
    "2243994": dict(g=.45, u=2.2, start="0.35 2.5"),
    # hold-out (chosen before looking, docs/findings/swat.md)
    "2023221": dict(g=.4, u=2.5, start="0.3 3"),
    "2244173": dict(g=.5, u=3.0, start="0.4 2"),
}


def _groups_to_hfix(ins_text, code):
    """The .ins with its AFIX `code` groups written as HFIX `code` <parent> (before the first atom):
    the AFIX line and the hydrogen atoms under it go, the parent is the atom before the AFIX line;
    every other group and hydrogen atom of the deposit stays as it is."""
    records = lexer.lex(ins_text)
    out, hfix, skipping, parent, first_atom = [], [], False, None, None
    for record in records:
        if record.kind == lexer.INSTRUCTION and record.keyword == "AFIX":
            skipping = bool(record.words) and record.words[0] == code
            if skipping:
                hfix.append("HFIX %s %s" % (code, parent))
                continue
        elif skipping and record.kind == lexer.ATOM:
            continue
        elif record.kind == lexer.ATOM:
            parent = record.keyword
            if first_atom is None:
                first_atom = len(out)
        out.extend(record.lines)
    out[first_atom:first_atom] = hfix
    return "\n".join(out) + "\n"


def _without_afix13(ins_text):
    """The .ins without its AFIX 13 groups: the instruction and the atoms up to the next AFIX."""
    out, skipping = [], False
    for record in lexer.lex(ins_text):
        if record.kind == lexer.INSTRUCTION and record.keyword == "AFIX":
            skipping = bool(record.words) and record.words[0] == "13"
            if skipping:
                continue
        elif skipping and record.kind == lexer.ATOM:
            continue
        out.extend(record.lines)
    return "\n".join(out) + "\n"


def with_solvent_cell(hkl, cell, g, u, clamp=False):
    """The same on the intensities of a HKLF 4 file of any cell."""
    from cctbx import uctbx
    unit_cell = uctbx.unit_cell(cell)
    rows = []
    for line in hkl.splitlines():
        try:
            h, k, l = (int(line[i:i + 4]) for i in (0, 4, 8))
            intensity, sigma = float(line[12:20]), float(line[20:28])
        except ValueError:
            rows.append(line)
            continue
        if (h, k, l) == (0, 0, 0):
            rows.append(line)
            continue
        s2 = unit_cell.d_star_sq((h, k, l)) / 4
        if clamp:
            s2 = max(s2, 1 / (4 * 6.5 ** 2))
        a = 1 - g * math.exp(-8 * math.pi ** 2 * u * s2)
        rows.append("%4d%4d%4d%8.2f%8.2f%s" % (h, k, l, intensity * a * a, sigma, line[28:]))
    return "\n".join(rows) + "\n"


def _deposit_path(number):
    for root in (os.environ.get("SWAT_COD_DIR"), "tests/data/cod/stage4", "tests/data/cod",
                 "tests/data/cod/extra", "tests/data/cod/stage3",
                 str(Path.home()) + "/claude/takanawa/tests/data/cod/stage4",
                 str(Path.home()) + "/claude/takanawa/tests/data/cod",
                 str(Path.home()) + "/claude/takanawa/tests/data/cod/extra",
                 str(Path.home()) + "/claude/takanawa/tests/data/cod/stage3"):
        if root and (Path(root) / (number + ".cif")).exists():
            return Path(root) / (number + ".cif")
    raise FileNotFoundError(number)


def cod_input(number, variant=""):
    """(the .ins of the deposit with the variant applied and without SWAT, the .hkl text, the
    spec with the true g and U): the input of `cod` before the multiplier and the SWAT line."""
    spec = dict(CODS[number])
    flags = set(variant.split(","))
    for flag in flags:
        # g0.30 or u3.0: other true values (the SWAT line starts at 0.75 g and 1.15 U)
        if flag[:1] in "gu" and flag[1:2].isdigit():
            spec["g" if flag[0] == "g" else "u"] = float(flag[1:])
            spec["start"] = "%.2f %.1f" % (0.75 * spec["g"], 1.15 * spec["u"])
    ls0 = "ls0" in flags
    path = _deposit_path(number)
    d = cifref.read_deposit(path)
    text = d.res_text
    for flag in sorted(flags):
        # to-hfix147, to-hfix13, to-hfix83: only those groups become HFIX, the rest of the
        # deposit stays as it is (its other hydrogen atoms keep their coordinates)
        if flag.startswith("to-hfix"):
            code = flag[len("to-hfix"):]
            if code == "83":
                text = "\n".join("AFIX  83" if line.split()[:2] == ["AFIX", "147"] else line
                                 for line in text.splitlines()) + "\n"
            if "no13" in flags:
                text = _without_afix13(text)
                flags = flags - {"no13"}
            text = _groups_to_hfix(text, code)
    if flags & {"hfix", "hfix83"}:
        text, _, _ = hinputs.stripped(number, ls_cycles=spec.get("ls", 100),
                                      directory=path.parent)
        if "hfix83" in flags:
            text = "\n".join("HFIX 83 " + line.split(None, 2)[2] if line.startswith("HFIX 147 ")
                             else line for line in text.splitlines()) + "\n"
        if "no13" in flags:
            text = "\n".join(line for line in text.splitlines()
                             if not line.startswith("HFIX 13 ")) + "\n"
    else:
        if "afix83" in flags:
            text = "\n".join("AFIX  83" if line.split()[:2] == ["AFIX", "147"] else line
                             for line in text.splitlines()) + "\n"
        if "no13" in flags:
            text = _without_afix13(text)
    ins = shelxl.with_disp(shelxl.edited(text, drop={"ACTA", "EXTI", "SWAT"},
                                         ls_cycles=0 if ls0 else spec.get("ls", 100)),
                           d.reference.dispersion)
    return ins, d.hkl_text, spec


def cod(number, variant=""):
    ins, hkl_text, spec = cod_input(number, variant)
    ins = shelxl.edited(ins, add=["SWAT %s" % spec["start"]])
    cell = insfile.read(ins).cell
    return ins, with_solvent_cell(hkl_text, cell, spec["g"], spec["u"]), None


def case(name):
    if name.startswith("cod:"):
        parts = name.split(":")
        return cod(parts[1], parts[2] if len(parts) > 2 else "")
    return synthetic(CASES[name])


def with_outputs(ins, list_code):
    """The input with LIST n, FMAP 2 and PLAN 20 (those the input has dropped)."""
    ins = shelxl.edited(ins, drop={"LIST", "FMAP", "PLAN"})
    add = ["LIST %d" % list_code]
    if list_code == 6:
        add += ["FMAP 2", "PLAN 20"]
    return shelxl.edited(ins, add=add)


def without_swat(ins):
    return shelxl.edited(ins, drop={"SWAT"})


def flack_lines(stdout):
    return [line.strip() for line in stdout.splitlines()
            if "Flack" in line or "from " in line and "selected quotients" in line]


def polar_summary(result, axes):
    """Largest difference (A) and su difference (%) of the coordinates along the polar axes."""
    out = {}
    for axis in axes:
        d_max = su_max = 0.0
        d_su = None
        for row in result.rows:
            m = re.fullmatch(r"(\S+) %s( su)?" % axis, row.item)
            if m is None or row.shelxl is None or row.takanawa is None:
                continue
            if m.group(2):
                if row.shelxl:
                    pct = 100 * (row.takanawa - row.shelxl) / row.shelxl
                    if abs(pct) > abs(su_max):
                        su_max = pct
            else:
                d = abs(row.shelxl - row.takanawa) * CELL[axis]
                if d > d_max:
                    d_max = d
        out[axis] = (d_max, su_max)
    return out


def summarize(result):
    n_rows = sum(r.ok is not None for r in result.rows)
    return dict(compared=n_rows, outside=len(result.failures),
                failures=[r.item for r in result.failures])


def run_main(ins, hkl, wd, kind, control):
    """compare.compare-equivalent on the LIST 6 / FMAP 2 input, plus the listing, .fcf and Q peaks."""
    name = "t"
    summary = {}
    ins6 = with_outputs(ins, 6)
    out = listing_check.run_both(ins6, hkl, wd, name, mem="2g")
    sdir, tdir = wd / "shelxl", wd / "takanawa"
    lst = shelxl.read_listing((sdir / (name + ".lst")).read_text(encoding="latin-1"))
    res_s = (sdir / (name + ".res")).read_text(encoding="latin-1")
    result = compare.Comparison(name)
    result.shelxl_errors = list(lst.errors)
    tk = job.refine_files(tdir / (name + ".ins"), strict=True)
    res_t = (tdir / (name + ".res")).read_text(encoding="latin-1")
    compare._statistics(result, lst, tk)
    compare._parameters(result, lst, insfile.read(res_s, apply_shared=False),
                        insfile.read(res_t, apply_shared=False), tk)
    (wd / "comparison.md").write_text(compare.format_comparison(result, all_rows=True))
    summary["parameters"] = summarize(result)
    if kind in POLAR_AXES:
        summary["polar"] = {a: v for a, v in polar_summary(result, POLAR_AXES[kind]).items()}
    summary["flack_shelxl"] = flack_lines(out["shelxl"][0])
    # the listing lines and the Most Disagreeable table
    report = listing_check.check(out["shelxl"][0], out["shelxl"][1], out["takanawa"][0],
                                 out["takanawa"][1], name, symmetry=out["symmetry"],
                                 ties=out["ties"])
    (wd / "listing.md").write_text(listing_check.format_report(report))
    summary["listing"] = dict(failures=len(report.failures), kinds=[p.kind for p in report.failures],
                              lines=[[p.kind, p.shelxl, p.takanawa] for p in report.failures],
                              table_rows=len(report.table),
                              table_failures=len(report.table_failures),
                              missing=list(report.missing))
    # .fcf LIST 6
    rep = fcf_check.compare(out["shelxl_fcf"], out["takanawa_fcf"], name + "-list6")
    (wd / "fcf6.md").write_text(fcf_check.format_report(rep))
    summary["fcf6"] = dict(rows=rep.n_rows, same_reflections=rep.same_reflections,
                           header=rep.header, fc2_over=rep.fc2_over, phase_over=rep.phase_over,
                           fo2_over=rep.fo2_over, sigma_over=rep.sigma_over,
                           fc2_beyond_max=rep.fc2_beyond_max, phase_max=rep.phase_max)
    friedel = friedel_pairs(out["shelxl_fcf"])
    summary["fcf6"]["friedel_pairs_in_shelxl_fcf"] = friedel
    # Q peaks
    xs = build.build(res_s if res_s.strip() else ins).xray_structure
    q_s, q_t = fourier_check.q_lines(res_s), fourier_check.q_lines(res_t)
    peaks = fourier_check.compare_peak_lists(q_s, q_t, xs, count=20)
    (wd / "qpeaks.md").write_text(fourier_check.format_list(name, peaks))
    summary["qpeaks"] = dict(shelxl=peaks.n_shelxl, takanawa=peaks.n_takanawa,
                             paired=len(peaks.pairs), only_shelxl=len(peaks.only_shelxl),
                             only_takanawa=len(peaks.only_takanawa),
                             misordered=len(peaks.misordered),
                             max_d_height=peaks.max_d_height, max_d_position=peaks.max_d_position)
    return summary


def friedel_pairs(fcf_text):
    rows = fcf_check.read(fcf_text).rows
    seen = {r.hkl for r in rows}
    return sum(1 for h in seen if (-h[0], -h[1], -h[2]) in seen and h > (-h[0], -h[1], -h[2]))


def run_list4(ins, hkl, wd):
    name = "t"
    ins4 = with_outputs(ins, 4)
    for who in ("shelxl", "takanawa"):
        d = wd / who
        d.mkdir(parents=True, exist_ok=True)
        for suffix in (".res", ".lst", ".fcf"):
            (d / (name + suffix)).unlink(missing_ok=True)
        (d / (name + ".ins")).write_text(ins4, encoding="latin-1")
        (d / (name + ".hkl")).write_text(hkl, encoding="latin-1")
    shelxl.run(wd / "shelxl", name, flags=("-t1",), mem="2g")
    tk = job.refine_files(wd / "takanawa" / (name + ".ins"), strict=True)
    text = job._fcf_text(tk, name)
    rep = fcf_check.compare((wd / "shelxl" / (name + ".fcf")).read_text(encoding="latin-1"), text,
                            name + "-list4")
    (wd / "fcf4.md").write_text(fcf_check.format_report(rep))
    shelxl_fcf = (wd / "shelxl" / (name + ".fcf")).read_text(encoding="latin-1")
    return dict(rows=rep.n_rows, same_reflections=rep.same_reflections, header=rep.header,
                fc2_over=rep.fc2_over, fo2_over=rep.fo2_over, sigma_over=rep.sigma_over,
                fo2_max=rep.fo2_max, fc2_max=rep.fc2_max,
                friedel_pairs_in_shelxl_fcf=friedel_pairs(shelxl_fcf),
                friedel_pairs_in_takanawa_fcf=friedel_pairs(text))


def run_control(ins, hkl, wd):
    result = compare.compare(without_swat(ins), hkl, wd, name="t", mem="2g")
    (wd / "comparison.md").write_text(compare.format_comparison(result, all_rows=True))
    return result


def main(argv):
    names = [a for a in argv if not a.startswith("--")]
    control = "--control" in argv
    control_full = "--control-full" in argv     # the control with the listing, .fcf and Q peaks
    list4 = "--no-list4" not in argv
    root = Path("out/swat/cmp")
    root.mkdir(parents=True, exist_ok=True)
    for name in names:
        ins, hkl, kind = case(name)
        tag = name.replace(":", "_")
        results = {}
        wd = (root / tag).resolve()
        print("START", name, flush=True)
        if control_full:
            ins = without_swat(ins)
            tag += "-controlfull"
            wd = (root / tag).resolve()
            results["main"] = run_main(ins, hkl, wd / "main", kind, False)
            if list4:
                results["list4"] = run_list4(ins, hkl, wd / "list4")
        elif control:
            cwd = wd.parent / (tag + "-control")
            cres = run_control(ins, hkl, cwd)
            results["control"] = summarize(cres)
            if kind in POLAR_AXES:
                results["control"]["polar"] = polar_summary(cres, POLAR_AXES[kind])
        else:
            results["main"] = run_main(ins, hkl, wd / "main", kind, False)
            if list4:
                results["list4"] = run_list4(ins, hkl, wd / "list4")
        print("RESULT", name, json.dumps(results, default=str), flush=True)
        (root / ("%s%s.json" % (tag, "-control" if control else ""))).write_text(
            json.dumps(results, indent=1, default=str))


if __name__ == "__main__":
    main(sys.argv[1:])
