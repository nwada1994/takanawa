"""R_free (`L.S. n -m`, `L.S. n -1`, and the positive nrf of `L.S. n nrf`) against shelxl (issue #9, docs/findings/rfree.md).

shelxl leaves the m-th, 2m-th ... of the merged reflections, in the order of the .fcf, out of the refinement (or those whose measurements all
have a negative batch number, `-1`).  What these tests hold takanawa to: the statistics and the parameters of both programs (`compare`: R1, wR2, GooF,
the numbers of reflections, the su, the atoms), the counts and the sums of R1(Free) (listing_check: the lines R1(Free) and Nfree), the
sections of the reflections, the lines of name.lst and the standard output (the classical Flack x and Parsons' method among them), the table of the
most disagreeable reflections (the free ones with the star), the .fcf (LIST 4 with the status x, LIST 6 without the free reflections), the
analysis of variance, the next WGHT, and the difference map and the Q peaks (those of the reflections of the refinement).  The Sigma-A line is
compared within the differences that were measured (listing_check.SIGMA_A_TOLERANCE): its shells are not shelxl's (docs/findings/rfree.md).

COD structures: the rules (which reflections are free, the su, Parsons' x) were found on 2243923 and 2244034, and the Flack x and the n_F of the su on
2244206, 2243787 and 2243994; no rule was fitted to 2023475, 2023600, 2023450, 1571068, 2023477 and 2023085.  Which structure is compared at which m, LIST
and `L.S.` is the table of docs/findings/rfree.md (section 3).  The synthetic inputs are those of the tests of the corrections, ABIN and the twins.
"""

import re
import sys
from pathlib import Path

import pytest

import test_abin as ab
import test_hklf5 as t
from takanawa import rfree
from takanawa.dev import (cifref, compare, fcf_check, listing_check, listing_diagnostics_check as ldc, listing_format_check as lfc,
                          listing_reflections_check as lrc, shelxl)

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts" / "dev"))
COD = ROOT / "tests" / "data" / "cod"

pytestmark = t.pytestmark
slow = pytest.mark.slow

DROP = {"ACTA", "LIST", "L.S.", "CGLS", "MORE"}


def cod_input(name, ls, lst="LIST 6", extra=(), nomap=False):
    """The .ins of a COD structure with `ls` (`L.S. 4 -10`), a LIST and MORE 3; (ins, hkl lines)."""
    path = next(p for p in (COD / (name + ".cif"), COD / "holdout29" / (name + ".cif"), COD / "extra" / (name + ".cif")) if p.exists())
    deposit = cifref.read_deposit(path)
    drop = DROP | ({"FMAP", "PLAN", "GRID"} if nomap else set()) | ({"MERG"} if any(e.startswith("MERG") for e in extra) else set())
    ins = shelxl.edited(deposit.res_text, drop=drop, add=[ls, lst, *extra, "MORE 3"])
    return ins, deposit.hkl_text.rstrip("\n").split("\n")


def rfree_of(ins, m, keyword=None):
    """The `L.S. n` (or CGLS n) line with nrf = -m."""
    return re.sub(r"(?m)^(L\.S\.|CGLS) (\d+)\b.*$", lambda mo: "%s %s -%d" % (keyword or mo.group(1), mo.group(2), m), ins, count=1)


# the two kinds of the format check that every COD structure fails with or without R_free (takanawa's `Summary of restraints`, which shelxl does
# not write, and the blank lines round it)
BASELINE_FORMAT = ("lines only takanawa writes", "blank lines round the lines only takanawa writes")


def agree_free(tmp_path, ins, lines, fab=None, known=(), known_check=(), known_format=(), known_fcf=None, variance=True, table=True, **kwargs):
    """`test_abin.agree` with the format of name.lst checked but for the `Summary of restraints` that only takanawa writes
    (in the comparisons of every COD structure, with and without R_free; `known_format`: other kinds that may differ, by the start of the
    name), and the analysis of variance compared (`listing_diagnostics_check`: the values of the groups)."""
    hkl = "\n".join(lines) + "\n"
    problems = []
    # the statistics, the parameters and, with FMAP, the map (test_abin.agree)
    try:
        ab.agree(tmp_path / "a", ins, lines, fab, name="x", known=known, check=False, **kwargs)
    except AssertionError as e:
        problems.append(str(e))
    out = lfc.run_both(ins, hkl, tmp_path / "format", "x", mem="2g", fab_text=fab)
    diff = lrc.differences(out["shelxl"][1], out["takanawa"][1])
    if not (lrc.block(out["shelxl"][1]) and diff == []):
        problems.append("sections of the reflections:\n" + "\n".join(diff))
    format_report = lfc.check(out["shelxl"][0], out["shelxl"][1], out["takanawa"][0], out["takanawa"][1], "x")
    failed = [p for p in format_report.pairs if p.ok is False and not p.kind.startswith(BASELINE_FORMAT + tuple(known_format))]
    if failed:
        problems.append("format:\n" + lfc.format_report(format_report))
    o2 = listing_check.run_both(ins, hkl, tmp_path / "check", "x", fab_text=fab)
    checked = listing_check.check(o2["shelxl"][0], o2["shelxl"][1], o2["takanawa"][0], o2["takanawa"][1], "x",
                                  symmetry=o2["symmetry"], ties=o2["ties"])
    fcf_report = fcf_check.compare(o2["shelxl_fcf"], o2["takanawa_fcf"], "x")
    if not (o2["shelxl_fcf"].strip() and ab.fcf_agrees(fcf_report, known_fcf)):
        problems.append("fcf:\n" + fcf_check.format_report(fcf_report))
    bounds = known_check if isinstance(known_check, dict) else dict.fromkeys(known_check)
    bad = [p for p in checked.pairs if not (p.layout_ok and p.values_ok is not False)
           and not (p.kind in bounds and (bounds[p.kind] is None or (p.layout_ok and t.lines_within(p, bounds[p.kind]))))]
    if bad or not set(checked.missing) <= set(bounds):
        problems.append("lines of name.lst:\n" + listing_check.format_report(checked))
    free_lines = [p for p in checked.pairs if p.kind in ("R1(Free)", "Nfree")]
    if not free_lines or not all(p.layout_ok and p.values_ok for p in free_lines):
        problems.append("the lines of R1(Free) and Nfree: %s" % [(p.kind, p.shelxl, p.takanawa, p.note) for p in free_lines])
    if table:
        rows_s, _ = listing_check._table(o2["shelxl"][1])
        rows_t, _ = listing_check._table(o2["takanawa"][1])
        if not len(rows_s) == len(rows_t) > 0:
            problems.append("table of the most disagreeable reflections: %d and %d rows" % (len(rows_s), len(rows_t)))
        else:
            paired = listing_check.compare_tables_by_index(rows_s, rows_t)
            differing = [r for r in paired if abs((r.shelxl or r.takanawa)[3] - (rows_s if r.shelxl else rows_t)[-1][3]) > 0.03]
            if differing:
                problems.append("rows of the table: %s" % [(r.key, r.note) for r in differing][:6])
    if variance:
        # the boundaries of the groups are not shelxl's everywhere (the rule found for nine in ten, variance.py), so a few values may differ;
        # that every group is in both and that the groups hold the reflections of the refinement alone (and so the same numbers)
        _, counts = ldc.differences(out["shelxl"][1], out["takanawa"][1])
        if not (counts["values"] and counts["values_ok"] >= 0.8 * counts["values"] and counts["groups_off"] == 0):
            problems.append("analysis of variance: %s" % counts)
        for program in ("shelxl", "takanawa"):
            sums = [sum(float(v) for v in re.findall(r"[\d.]+(?=\.)", row)) for row in
                    re.findall(r"^ Number in group(.*)$", out[program][1][out[program][1].index("Analysis of variance"):], re.M)[:2]]
            used = int(re.search(r"R1 = \S+ for \d+ Fo > 4sig\(Fo\) and \S+ for all (\d+) data", out[program][1]).group(1))
            if sums != [used, used]:
                problems.append("the groups of the analysis of variance of %s hold %s reflections, not the %d of the refinement"
                                % (program, sums, used))
    assert not problems, "\n".join(problems)
    return out, o2


def free_lines_of(listing_text):
    return [line for line in listing_text.splitlines() if line.lstrip().startswith(("R1(Free)", "Nfree("))]


# ---- the default tests: a centric structure, a chiral one with Friedel pairs, the batch numbers --------------------------------------

def test_every_tenth_reflection_of_a_centric_structure_is_free_as_in_shelxl(tmp_path):
    """COD 2243923 (R-3): L.S. 4 -10, LIST 6 with the map: the numbers, R1(Free) and the sums, the su, the WGHT, the table with the stars."""
    ins, lines = cod_input("2243923", "L.S. 4 -10")
    out, _ = agree_free(tmp_path, ins, lines)
    assert len(free_lines_of(out["shelxl"][1])) == 3 and "Sigma-A =" in out["shelxl"][1] and "Sigma-A =" in out["takanawa"][1]
    # the sums of the lines are those of shelxl to the digits they have, before the model's own differences enter
    s, tk = (free_lines_of(out[p][1]) for p in ("shelxl", "takanawa"))
    assert s[0].split()[1] == tk[0].split()[1] and s[1].split()[1] == tk[1].split()[1]
    assert s[2] == tk[2]


def flack_agrees(shelxl_values, takanawa_values):
    """The (x, su) of the classical Flack x and of Parsons' x as listing_check compares them: x within half a unit of its su in 1e-4
    and the last digit of x printed, and the su within one unit."""
    return all(abs(float(a[0]) - float(b[0])) < int(a[1]) * 5e-5 + 1e-3 and abs(int(a[1]) - int(b[1])) <= 1
               for a, b in zip(shelxl_values, takanawa_values))


def test_a_chiral_structure_with_friedel_pairs_agrees_with_shelxl_in_both_flack_x(tmp_path):
    """COD 2244206 (P212121), L.S. 4 -3: a third of the reflections free; the classical Flack x is that of the reflections of the refinement
    with the Friedel classes of all of them for its su, Parsons' method has all the pairs (docs/findings/rfree.md)."""
    ins, lines = cod_input("2244206", "L.S. 4 -3")
    _, o2 = agree_free(tmp_path, ins, lines, peaks=5)
    # (the run of listing_check has the DISP that shelxl wrote, the format run takanawa's own, which moves x by 0.003)
    flack = lambda text: re.findall(r"Flack x =\s+(-?\d+\.\d+)\((\d+)\)", text)
    s, tk = flack(o2["shelxl"][0]), flack(o2["takanawa"][0])
    assert len(s) == len(tk) == 2
    assert flack_agrees(s, tk), (s, tk)


def test_a_structure_without_symmetry_agrees_with_shelxl_in_the_su_and_in_parsons_x(tmp_path):
    """COD 2244034 (P1, every class is its own Friedel pair), L.S. 4 -10 with MERG 2: the su of every parameter (n_F of all the merged
    reflections, 1.000 against shelxl; the work set alone gives 1.014), the classical Flack x of the reflections of the refinement and
    Parsons' x of all the pairs."""
    ins, lines = cod_input("2244034", "L.S. 4 -10", nomap=True)
    # (the su of x and y of CL1, the atom that holds the origin of P1, differ from shelxl's by 1.8e-5 and 1.3e-5 with or without R_free: D-127)
    _, o2 = agree_free(tmp_path, ins, lines, known={r"^CL1 [xy] su$": 2e-5})
    flack = lambda text: re.findall(r"Flack x =\s+(-?\d+\.\d+)\((\d+)\) (?:by classical fit|from (\d+) selected)", text)
    s, tk = flack(o2["shelxl"][0]), flack(o2["takanawa"][0])
    assert len(s) == len(tk) == 2 and s[1][2] == tk[1][2]            # the same number of quotients
    assert flack_agrees(s, tk), (s, tk)


def batch_input(name, every, mode="all"):
    """COD `name` with the batch number -1 on all the measurements (or on `mode`) of every `every`-th class, and 1 on the others;
    (ins with `L.S. 4 -1`, hkl lines, the number of flagged classes)."""
    from takanawa import reflections
    from takanawa.shelx import build, insfile
    ins, lines = cod_input(name, "L.S. 4 -1", nomap=True)
    group = build.crystal_symmetry(insfile.read(ins)).space_group()
    members = {}
    for i, line in enumerate(lines):
        if len(line) >= 28 and line[:12].split() and line[:12].split() != ["0", "0", "0"]:
            h = (int(line[0:4]), int(line[4:8]), int(line[8:12]))
            members.setdefault(reflections.representative(h, group, friedel=True), []).append(i)
    order = sorted(members, key=lambda c: (c[2], c[1], c[0]))
    flagged = {}
    for c in order[every - 1::every]:
        sel = members[c] if mode == "all" else members[c][:-1] if mode == "all but one" else members[c][:1]
        flagged.update(dict.fromkeys(sel, -1))
    out = [("%s%4d" % (line[:28], flagged.get(i, 1)) if i in flagged or (len(line) >= 28 and line[:12].split()
                                                                         and line[:12].split() != ["0", "0", "0"]) else line)
           for i, line in enumerate(lines)]
    return ins, out, len(order[every - 1::every])


def test_a_reflection_is_free_when_every_measurement_of_it_has_a_negative_batch_number(tmp_path):
    """-1: the batch numbers of the file; the classes whose measurements are all -1 are free, a class with one other number is not."""
    ins, lines, n = batch_input("2243923", 9, "all")
    out, _ = agree_free(tmp_path / "all", ins, lines, variance=False)
    count = int(re.search(r"R1\(Free\) = \S+ for \d+ Fo > 4sig\(Fo\) and \S+ for all (\d+) data", out["takanawa"][1]).group(1))
    assert count == n
    ins, lines, _ = batch_input("2243923", 9, "all but one")
    out, _ = agree_free(tmp_path / "all_but_one", ins, lines, variance=False)
    assert "R1(Free) = 0.0000 for 0 Fo > 4sig(Fo) and 0.0000 for all 0 data" in out["takanawa"][1]


# ---- slow: the other structures, L.S. 0 and the cycles, m = 10 and 20 --------------------------------------------------------------

@slow
@pytest.mark.parametrize("name", ["2023475", "2023600"])
@pytest.mark.parametrize("ls", ["L.S. 6 -10", "L.S. 0 -20", "L.S. 6 -20", "L.S. 0 -10"])
def test_cod_structures_that_nothing_was_fitted_to_agree_with_shelxl(tmp_path, name, ls):
    ins, lines = cod_input(name, ls)
    # (flat: the maps of these structures are noise, 0.26 e/A^3 at the highest, where the place of a weak maximum moves by 0.03 A with the last
    # digit of the map, with or without R_free: spec §2, docs/findings/rfree.md)
    agree_free(tmp_path, ins, lines, flat=0.3)


@slow
def test_a_cod_structure_with_extinction_agrees_with_shelxl(tmp_path):
    """COD 2023477 (P-1, EXTI in the deposited .ins): L.S. 6 -10; the free reflections have the Fo^2/m and the uncorrected Fc^2 of the .fcf, and
    R1(Free), the .fcf and the table are those of shelxl (docs/findings/rfree.md)."""
    ins, lines = cod_input("2023477", "L.S. 6 -10")
    assert "EXTI" in ins
    agree_free(tmp_path, ins, lines, peaks=6, flat=0.3)


@slow
@pytest.mark.parametrize("name, known", [
    # a polar axis (C2, Cc): the origin row differs from shelxl's (D-127) in the su along it, and the position of the atom that holds
    # the origin moves by 0.1 su with the reflections that are left out
    ("2023450", {r"^ZN01 y$": 1.5e-5, r"^ZN01 y su$": 6e-5, r"^H14 x$": 2e-4}),
    ("2243787", {r"^(BR1 [xz]|S1 z)$": 1e-5, r"^BR1 z su$": 3e-5}),
])
def test_polar_structures_agree_with_shelxl_but_for_the_origin_row(tmp_path, name, known):
    ins, lines = cod_input(name, "L.S. 6 -10", lst="LIST 4", nomap=True)
    agree_free(tmp_path, ins, lines, known=known, known_check={"Flack x": None, "Parsons x": None}, variance=False)


@slow
def test_omit_and_a_dropped_class_are_counted_as_shelxl_counts_them(tmp_path):
    """COD 1571068: OMIT -4 and OMIT 2 0 0 (a class dropped before the merging): the reflections that stay are numbered, m-th by m-th."""
    ins, lines = cod_input("1571068", "L.S. 4 -10")
    agree_free(tmp_path, ins, lines, known_check={"Flack x": None, "Parsons x": None})


@slow
def test_nextra_goes_with_r_free(tmp_path):
    """`L.S. 4 -10 20`: GooF, the su and the WGHT take p + 20, the reflections of the refinement n - p - 20."""
    ins, lines = cod_input("2023475", "L.S. 4 -10 20")
    agree_free(tmp_path, ins, lines)


@slow
def test_the_selection_counts_the_merged_reflections_of_merg_3(tmp_path):
    """MERG 3 (Friedel opposites merged, not verified against shelxl, so only the numbers of reflections and of free ones are asked)."""
    from takanawa.dev import shelxl as sx
    ins, lines = cod_input("2244034", "L.S. 4 -10", nomap=True, extra=("MERG 3",))
    hkl = "\n".join(lines) + "\n"
    disp = compare.learn_disp(ins.replace("MERG 3", "MERG 2"), hkl, tmp_path / "disp", "x", mem="2g")
    ins = sx.with_disp(ins, disp)
    out = listing_check.run_both(ins, hkl, tmp_path / "run", "x")
    count = lambda text: re.findall(r"for (\d+) Fo > 4sig\(Fo\) and \S+ for all (\d+) data", text)
    assert count(out["shelxl"][0]) == count(out["takanawa"][0]) and len(count(out["shelxl"][0])) == 2


# ---- slow: the corrections, the twins, ABIN and CGLS ------------------------------------------------------------------------------

def synthetic_free(tmp_path, ins, lines, m=10, fab=None, **kwargs):
    return agree_free(tmp_path, rfree_of(ins, m), lines, fab, **kwargs)


@slow
def test_an_inversion_twin_with_r_free(tmp_path):
    from probe_twin_synth import case
    ins, hkl = case(79, 0.2, cycles=6)
    synthetic_free(tmp_path, ins, hkl.rstrip("\n").split("\n"), known_check={"Flack x": None, "Parsons x": None})


@slow
def test_extinction_with_r_free(tmp_path):
    import probe_restraints_survey as survey
    import test_exti as te
    base = survey.micro().replace("L.S. 1", "L.S. 6")
    ins = base.replace("FVAR .8", "EXTI .02\nFVAR .8")
    synthetic_free(tmp_path, ins, te.extinguished_hkl(base).rstrip("\n").split("\n"))


@slow
def test_extinction_and_an_inversion_twin_with_r_free(tmp_path):
    from probe_twin_synth import case
    ins, hkl = case(79, 0.2, cycles=6)
    ins = ins.replace("FVAR 1.0", "EXTI 0.02\nFVAR 1.0")
    synthetic_free(tmp_path, ins, hkl.rstrip("\n").split("\n"), known_check={"Flack x": None, "Parsons x": None})


@slow
def test_swat_with_r_free(tmp_path):
    """The one blank line of name.lst that differs in the SWAT tests (docs/findings/swat.md) is the known `blank lines` of the format check."""
    import probe_swat as ps
    ins, hkl, _ = ps.case("t-p-1-14b")
    synthetic_free(tmp_path, ins, hkl.rstrip("\n").split("\n"), variance=False, known_format=("blank lines (name.lst",))


@slow
def test_abin_with_r_free_has_no_a_plus_ib_for_the_free_reflections(tmp_path):
    """shelxl calculates the free reflections without the A + iB of the .fab: R1(Free) of this run is 0.36, and the .fcf and the table have the
    same values (docs/findings/rfree.md).  Sigma-A of the 77 free reflections (a correlation of 0.92 where the free reflections lack A + iB)
    differs by 0.0125, the sets of that size being sensitive to the shells (docs/findings/rfree.md, section 1.8)."""
    s = ab.synth()
    ins, lines, fab = ab.case(s, ls=4, keep=(0, 1, 2, 3, 4), fmap=False)
    out, _ = synthetic_free(tmp_path, ins, lines, 10, fab, variance=False, known_check={"Sigma-A": 0.0135})
    value = float(re.search(r"R1\(Free\) = (\S+)", out["shelxl"][0]).group(1))
    assert value > 0.2 and abs(value - float(re.search(r"R1\(Free\) = (\S+)", out["takanawa"][0]).group(1))) < 1e-4
    assert rfree.ABIN_WARNING in out["takanawa"][0] and "no measure of a model with ABIN" in rfree.ABIN_WARNING


# P2(1) and P2(1)2(1)2(1) with an anomalous scatterer (f'' in the .fab: B different from 0), LIST 4: Parsons' x of a model whose free
# reflections lack A + iB is far from 0 (0.19 where the data have none of it) and is that of shelxl's, for m = 3, 5, 10 and 20 in P2(1),
# P2(1)2(1)2(1) and P1.  (Before the fit took 10 steps from the slope 0, as shelxl's does, m = 10 differed by 0.011 in P2(1) and 0.007 in
# P2(1)2(1)2(1) and by one quotient in P1, and shelxl's own .fcf gave takanawa's value: docs/findings/rfree.md, section 1.5.)
ABIN_FREE_GROUPS = [("P 1 21 1", 5), ("P 21 21 21", 20)]


@slow
@pytest.mark.parametrize("symbol, seed", ABIN_FREE_GROUPS, ids=[g[0] for g in ABIN_FREE_GROUPS])
@pytest.mark.parametrize("m", [3, 10])
def test_abin_with_r_free_in_a_group_without_a_centre(tmp_path, symbol, seed, m):
    """LIST 4, ABIN and L.S. 6 -m in a group without a centre (the one centrosymmetric ABIN run had LIST 6 only): the free reflections have no
    A + iB in R1(Free), the .fcf and the table; the classical Flack x (the reflections of the refinement) and Parsons' x (all of them, the free ones
    without A + iB) are shelxl's.  The warning says that R1(Free) is no measure of the model."""
    s = ab.synth(symbol, seed=seed, d_min=1.0, cell=None, anomalous=True)
    ins, lines, fab = ab.case(s, ls=6, keep=(0, 1, 2, 3, 4), lists=("LIST 4",))
    known = {r"^\S+ [xyz]( su)?$": 2e-5} if symbol == "P 1 21 1" else ()
    out, _ = synthetic_free(tmp_path, ins, lines, m, fab, variance=False, known=known)
    parsons = lambda text: re.search(r"Flack x =\s+(-?\d\.\d+\(\d+\)) from \d+ selected quotients", text).group(1)
    assert parsons(out["shelxl"][0]) == parsons(out["takanawa"][0]) and float(parsons(out["takanawa"][0]).split("(")[0]) > 0.1
    assert rfree.ABIN_WARNING in out["takanawa"][0]


# f'' on both sides (the model has an S atom, name.fab another: ab.BOTH_SIDES) with R_free in a group without a centre (and without a polar
# axis, whose origin differs from shelxl's with ABIN: docs/findings/sponge-combinations.md): B is not 0, and A + iB at -h of the part is not the
# conjugate of that at h, so that the inverted structure of the classical Flack x (the conjugate at h, docs/findings/absolute-structure.md, 0.4.0)
# and the free reflections of the .fcf (no A + iB) are both in the comparison.  L.S. 0 keeps the parameters the same in both programs: the data
# of this input do not fit the model (A + iB at -h is not that of the data's part, GooF 4), so that at L.S. 6 the minimum is shallow and the
# parameters differ by 1e-4 in the small groups (the Fc^2 of the .fcf by up to 0.4 sigma, R1 by a unit of its fourth digit; the .fcf of the
# same parameters agrees to 0.004 sigma)
ABIN_FREE_BOTH_SIDES = [("P 21 21 21", 0), ("P 41 21 2", 0), ("P 21 3", 0), ("P 21 21 21", 6)]


@slow
@pytest.mark.parametrize("symbol, ls", ABIN_FREE_BOTH_SIDES, ids=["%s L.S. %d" % g for g in ABIN_FREE_BOTH_SIDES])
@pytest.mark.parametrize("m", [3, 10])
def test_abin_with_r_free_and_f_double_prime_on_both_sides(tmp_path, symbol, ls, m):
    """LIST 4, ABIN and L.S. n -m with f'' in the model and in name.fab: R1(Free) and Nfree, the .fcf (the free reflections have no A + iB),
    the classical Flack x (the reflections of the refinement) and Parsons' x (all of them) are shelxl's; Sigma-A is not compared (35 to 318 free
    reflections, where the shells that are not shelxl's give 0.02: docs/findings/rfree.md, section 1.8)."""
    s = ab.synth(symbol, seed=11, d_min=1.1, cell=None, **ab.BOTH_SIDES)
    ins, lines, fab = ab.case(s, ls=ls, lists=("LIST 4",))
    # (at L.S. 0 the table of the most disagreeable reflections takes the scale of the least squares, not the input's, where the two differ by 10 % as
    # here: the warning of takanawa that says so)
    out, _ = synthetic_free(tmp_path, ins, lines, m, fab, variance=False, table=ls > 0,
                            known_check={"Sigma-A": None, "R1 after merging": 1.1e-4})
    flack = lambda text: re.findall(r"Flack x =\s+(-?\d\.\d+\(\d+\)) (?:by classical fit|from \d+ selected quotients)", text)
    assert flack(out["shelxl"][0]) == flack(out["takanawa"][0]) and len(flack(out["shelxl"][0])) == 2
    assert rfree.ABIN_WARNING in out["takanawa"][0]


@slow
def test_abin_and_an_inversion_twin_with_r_free(tmp_path):
    """P2(1)2(1)2(1) with TWIN and BASF: both components of a measurement have F + A + iB, the free reflections have neither: the .fcf (LIST 4),
    the sums and R1(Free) are shelxl's.  (No Flack x is written for the twin.)"""
    s = ab.synth("P 21 21 21", seed=20, d_min=1.0, cell=None, anomalous=True)
    ins, lines, fab = ab.case(s, ls=6, extra=["ABIN", "TWIN", "BASF 0.2"], lists=("LIST 4",), twin=0.3)
    out, _ = synthetic_free(tmp_path, ins, lines, 10, fab, variance=False, known_check={"Flack x": None, "Parsons x": None})
    value = lambda text: float(re.search(r"R1\(Free\) = (\S+)", text).group(1))
    assert abs(value(out["shelxl"][0]) - value(out["takanawa"][0])) < 1e-4


@slow
@pytest.mark.parametrize("symbol", ["P 21 21 21", "P 41 21 2", "P 21 3"])
@pytest.mark.parametrize("m", [3, 10])
def test_abin_and_an_inversion_twin_with_r_free_and_f_double_prime_on_both_sides(tmp_path, symbol, m):
    """TWIN, BASF and ABIN with f'' in the model and in name.fab (BOTH_SIDES: A + iB at -h of the part is not the conjugate of that at h), R_free:
    the second component of a measurement has F(-h) + the conjugate of A + iB at h (the least squares and the .fcf alike), the free reflections have
    neither A + iB (docs/findings/hklf5-abin-twst.md, `ABIN and HKLF 5`, 6): R1(Free), Nfree and the .fcf are shelxl's (no Flack x is written for the twin)."""
    s = ab.synth(symbol, seed=11, d_min=1.1, cell=None, **ab.BOTH_SIDES)
    ins, lines, fab = ab.case(s, ls=6, extra=["ABIN", "TWIN", "BASF 0.2"], lists=("LIST 4",), twin=0.3)
    synthetic_free(tmp_path, ins, lines, m, fab, variance=False,
                   known_check={"Flack x": None, "Parsons x": None, "Sigma-A": None, "R1 after merging": 1.1e-4})


@slow
@pytest.mark.parametrize("twin", [False, True], ids=["no twin", "inversion twin"])
@pytest.mark.parametrize("which", ["free", "work", "free and work"])
def test_the_classes_without_a_line_are_asked_for_by_the_reflections_of_the_refinement_only(tmp_path, twin, which):
    """name.fab lacks the lines of classes that only reflections of one kind are in (the zones, where h and -h are one reflection of the group):
    `free` ones that R_free leaves out, `work` ones that it keeps.  shelxl asks for the lines of the classes of the work reflections, as it does
    without R_free, and not for those of the classes that only free reflections are in (they are calculated without A + iB): the stop, the count
    (two lines for each class with an inversion twin, the second component's first) and the names are shelxl's, and a file that lacks the lines of
    free reflections alone gives a complete run (docs/findings/rfree.md)."""
    from takanawa import reflections
    s = ab.synth("P 21 21 21", 20, anomalous=True, cell=None, d_min=1.3)
    extra = ["ABIN", "TWIN", "BASF 0.2"] if twin else ["ABIN"]
    ins, lines, fab = ab.case(s, ls=1, extra=extra, lists=("LIST 4",), noise=0.0, twin=0.3 if twin else 0.0)
    ins = rfree_of(ins, 10)
    complete = ab.run_both(tmp_path / "complete", ins, lines, fab)
    assert "TERMINATED" not in complete["shelxl"][0] and "TERMINATED" not in complete["takanawa"][0]
    rows = fcf_check.read((tmp_path / "complete" / "shelxl" / "cmp.fcf").read_text(encoding="latin-1")).rows
    sg = s.xs.space_group()
    classes = {}
    for row in rows:
        classes.setdefault(reflections.representative(row.hkl, sg, friedel=True), set()).add(row.status)
    alone = {c: kinds.pop() for c, kinds in classes.items() if len(kinds) == 1}
    wanted = {"free": ["x"], "work": ["o"], "free and work": ["x", "o"]}[which]
    dropped = {c for status in wanted for c in [c for c, k in sorted(alone.items(), key=lambda i: i[0][::-1]) if k == status][:3]}
    assert len(dropped) == 3 * len(wanted), "the data have too few classes of that kind"
    kept = [r for r in fab.splitlines()[:-1] if reflections.representative(tuple(int(v) for v in r.split()[:3]), sg, friedel=True) not in dropped]
    short = "\n".join(kept) + "\n0 0 0 0 0\n"
    out = ab.run_both(tmp_path / "short", ins, lines, short, shelxl_may_stop=which != "free")
    if which == "free":
        # no stop, and what the run gives is what it gave with the complete file (each program's own: R1, wR2, GooF, R1(Free) and Nfree)
        numbers = lambda text: [l for l in text.splitlines() if l.strip().startswith(("R1", "wR2", "GooF", "Nfree"))]
        for program in ("shelxl", "takanawa"):
            assert "TERMINATED" not in out[program][0] and numbers(out[program][1]) == numbers(complete[program][1]) != [], program
        return
    assert ab.stars_and_lines(out["shelxl"][0]) == ab.stars_and_lines(out["takanawa"][0])
    assert ab.stars_and_lines(out["shelxl"][1]) == ab.stars_and_lines(out["takanawa"][1])
    shown = ab.stars_and_lines(out["shelxl"][0])
    assert any("TERMINATED BECAUSE %d PARTIAL" % (3 * (2 if twin else 1)) in l for l in shown), shown
    report = lfc.check(out["shelxl"][0], out["shelxl"][1], out["takanawa"][0], out["takanawa"][1], "cmp")
    assert not [p for p in report.pairs if not p.ok], lfc.format_report(report)
    res_s, res_t = ((tmp_path / "short" / who / "cmp.res").read_text(encoding="latin-1").splitlines() for who in ("shelxl", "takanawa"))
    keep = lambda text: [l for l in text if not l.strip().startswith(("cmp.res", "created by"))]
    assert keep(res_s) == keep(res_t) != []


@slow
def test_a_general_twin_of_three_components_with_r_free(tmp_path):
    import probe_twin_three
    ins, hkl = probe_twin_three.make_input("plain")
    synthetic_free(tmp_path, ins, hkl.rstrip("\n").split("\n"))


@slow
def test_a_general_twin_of_two_components_with_r_free(tmp_path):
    """takanawa writes no Flack x for a general twin (a warning says so, 0.3.0), so the lines of the absolute structure are not compared."""
    import probe_twin_general_refine
    ins, hkl = probe_twin_general_refine.make_input("plain")
    synthetic_free(tmp_path, ins, hkl.rstrip("\n").split("\n"),
                   known_check={"Flack x": None, "Parsons x": None, "absolute structure block": None})


@slow
@pytest.mark.parametrize("name", ["pm1_three", "c2c_two", "p212121_neg4"])
def test_the_general_twins_of_0_4_0_with_r_free(tmp_path, name):
    """Three of the forms of tests/shelxl/test_general_twin.py (three components in P-1, two with the lines that the centring
    extinguishes in C2/c, four with the Friedel opposites in P2(1)2(1)2(1)): the free reflections are counted as shelxl counts them,
    and R1(Free), the sums and the .fcf (LIST 4: the free reflections are `x`) are shelxl's.  No Flack x is written for a twin."""
    import test_general_twin as gt
    symbol, law, n, seed, fractions = gt.LAWS[name]
    import twin_inputs as ti
    ins, hkl, _ = ti.make(symbol, seed, law, n, fractions=list(fractions), cycles=6)
    ins = ins.replace("HKLF 4", "LIST 4\nHKLF 4")
    synthetic_free(tmp_path, ins, hkl.rstrip("\n").split("\n"), known_check={"Flack x": None, "Parsons x": None,
                                                                              "absolute structure block": None})


@slow
def test_cgls_with_r_free(tmp_path):
    """CGLS 300: shelxl's conjugate gradients are not quite at the minimum, so five U of the micro structure differ by a unit of their
    last digit (docs/findings/lsx-nextra.md names the same with nextra)."""
    import probe_lsx_nextra as probe
    ins, hkl = probe.cases()["micro"]()
    ins = rfree_of(re.sub(r"(?m)^L\.S\. \d+", "CGLS 300", ins), 10)
    ab.agree(tmp_path, ins, hkl.rstrip("\n").split("\n"), None, name="x", check=False,
             known={r"^(C\d U(11|22|33|23|13|12))$": 1.1e-5})


@slow
@pytest.mark.parametrize("lines, free", [
    (("L.S. 3 -3", "L.S. 2"), False),                 # the last line has no nrf: none is kept from the line before
    (("L.S. 2", "L.S. 3 -3"), True),
    (("CGLS 300 -3", "L.S. 2"), False),
    (("L.S. 2", "CGLS 300 -3"), True),
    (("L.S. 3 -3 4", "L.S. 2 -3"), True),            # nor is the nextra
    (("L.S. 3 -3", "L.S."), False),                   # a bare line is L.S. 0 0 0
    (("L.S. 2", "CGLS"), False),
])
def test_the_last_l_s_or_cgls_line_decides_the_nrf_as_in_shelxl(tmp_path, lines, free):
    import probe_lsx_nextra as probe
    ins, hkl = probe.micro(dmin=1.6, relative=0.06, cycles=3)
    ins = ins.replace("L.S. 3\n", "\n".join(lines) + "\n")
    out = listing_check.run_both(ins, hkl, tmp_path, "x")
    counts = lambda text: re.findall(r"R1\(Free\) = \S+ for (\d+) Fo > 4sig\(Fo\) and \S+ for all (\d+) data", text)
    cycles = lambda text: len(re.findall(r"before cycle", text))
    final = lambda text: [float(v) for v in re.search(r"wR2 = (\S+), GooF = S = (\S+),", text).groups()]
    assert bool(counts(out["shelxl"][0])) == free
    assert counts(out["shelxl"][0]) == counts(out["takanawa"][0]) and cycles(out["shelxl"][0]) == cycles(out["takanawa"][0])
    assert final(out["shelxl"][0]) == pytest.approx(final(out["takanawa"][0]), abs=6e-4)


@slow
def test_hklf_5_data_with_r_free_are_named(tmp_path):
    ins, lines = cod_input("2243923", "L.S. 4 -10", nomap=True)
    (tmp_path / "x.ins").write_text(ins.replace("HKLF 4", "HKLF 5"))
    (tmp_path / "x.hkl").write_text("\n".join(lines) + "\n")
    import subprocess
    out = subprocess.run([sys.executable, "-m", "takanawa", "x"], cwd=tmp_path, capture_output=True, text=True,
                         env={**__import__("os").environ, "PYTHONPATH": str(ROOT / "src")}).stdout
    assert "nrf < 0 (R_free) with HKLF 5 data" in out


# ---- slow: the positive nrf (ANIS waits for nrf cycles) -----------------------------------------------------------------------------

def isotropic_ueq(ins):
    """The atoms of a deposited .ins with one U (their Ueq) and an ANIS line before the first."""
    from cctbx import adptbx, uctbx
    from takanawa.shelx import insfile, lexer
    cell = uctbx.unit_cell(insfile.read(ins).cell)
    out = []
    for record in lexer.lex(ins):
        if record.kind == lexer.ATOM and len(record.words) >= 11:
            w = record.words
            u11, u22, u33, u23, u13, u12 = (float(x) for x in w[5:11])
            ueq = adptbx.u_star_as_u_iso(cell, adptbx.u_cif_as_u_star(cell, (u11, u22, u33, u12, u13, u23)))
            if "ANIS" not in out:
                out.append("ANIS")
            out.append("%-4s %s %s %s %s %s %.5f" % (record.keyword, w[0], w[1], w[2], w[3], w[4], ueq))
        else:
            out.extend(record.lines)
    return "\n".join(out) + "\n"


@slow
@pytest.mark.parametrize("ls", ["L.S. 8 2", "L.S. 10 3", "L.S. 6 9"])
def test_anis_acts_after_nrf_cycles_as_in_shelxl(tmp_path, ls):
    """COD 1573263 with every atom isotropic (its Ueq) and ANIS: the parameters of every cycle (44 until nrf, then 94, and the final calculation
    anisotropic when the cycles reach nrf), the REM line and, after enough cycles, the final values.  nrf above the number of cycles leaves the atoms isotropic."""
    ins, lines = cod_input("1573263", ls, lst="LIST 4", nomap=True)
    ins = isotropic_ueq(ins)
    hkl = "\n".join(lines) + "\n"
    out = listing_check.run_both(ins, hkl, tmp_path, "x")
    counts = lambda text: re.findall(r"before cycle\s+\d+ for\s+\d+ data and\s+(\d+) /\s+(\d+) parameters", text)
    assert counts(out["shelxl"][1]) == counts(out["takanawa"][1])
    # 44 parameters until ANIS acts, then 94, and the final calculation (0 refined of them) with the last number
    assert len(set(counts(out["shelxl"][1]))) == (2 if ls == "L.S. 6 9" else 3)
    rem = lambda p: re.search(r"^REM (\d+) parameters", (tmp_path / p / "x.res").read_text(), re.M).group(1)
    assert rem("shelxl") == rem("takanawa")
    if ls != "L.S. 6 9":
        result = compare.compare(ins, hkl, tmp_path / "compare", name="x", mem="2g")
        assert not result.failures, compare.format_comparison(result)


# ---- slow: the hydrogen atoms of CH3 and OH groups, placed from the difference map of the reflections of the refinement --------------------

@slow
@pytest.mark.parametrize("name", ["2023085", "1571068", "2244206"])
def test_ch3_and_oh_groups_without_coordinates_are_placed_with_the_reflections_of_the_refinement(tmp_path, name):
    """HFIX 137 and 147 at L.S. 0 -10 (the torsion angle is searched in the difference map of the reflections that are not free; the
    criterion is that of test_hfix_cod, 0.1 A)."""
    import hinputs
    import test_hfix as th
    from test_hfix_cod import SEARCHED
    from test_stop_read import run_both
    ins, hkl, made = hinputs.stripped(name)
    r = run_both(tmp_path, ins.replace("L.S. 0", "L.S. 0 -10", 1), hkl)
    assert r["shelxl"]["res"], "shelxl stopped: %s" % r["shelxl"]["stars"]
    th.same_groups(r["shelxl"]["res"], r["takanawa"]["res"], searched=SEARCHED, cell=hinputs.cell_of(ins), allowed=None)
    th.same_atoms(r["shelxl"]["res"], r["takanawa"]["res"])
    assert th.stars(r, "takanawa") == th.stars(r, "shelxl")
