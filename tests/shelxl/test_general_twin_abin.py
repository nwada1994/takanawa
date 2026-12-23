"""ABIN with a general twin against shelxl (docs/findings/twin.md, `ABIN and general twins`).

Every component of a reflection takes A + iB at the index of its own line, carried from the class's row of name.fab by the rule of the
lines of HKLF 5 data (PartialFactors.at(lines=True)).  The rule was found on seeds 21 and 22 (16 inputs in 8 forms, with f'' in the model and
in name.fab, where the Friedel law of the part's A + iB is false and a reading as a data index differs); the seeds of these tests, 31 to 38
and 41 to 48, were not used for it.  The inputs are made by twin_inputs.abin_case (a model that lacks two atoms, name.fab that has their
A + iB, the data of the whole structure)."""
import io
import re
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts" / "dev"))
import twin_inputs as ti            # noqa: E402
from takanawa import fcf, job, native_rows
from takanawa.dev import compare, cifref, fcf_check, listing_check, shelxl
from takanawa.shelx import insfile

pytestmark = [pytest.mark.shelxl, pytest.mark.skipif(shelxl.find() is None, reason="shelxl not installed"),
              pytest.mark.skipif(native_rows.LIB is None, reason="the C++ kernel is not built")]

# name: (space group, law, n, fractions)
CASES = {
    "p212121_2fold": ("P 21 21 21", (0, 1, 0, 1, 0, 0, 0, 0, -1), 2, (0.6, 0.4)),
    "p212121_mirror": ("P 21 21 21", (0, 1, 0, 1, 0, 0, 0, 0, 1), 2, (0.6, 0.4)),       # a matrix with the determinant -1
    "p212121_neg4": ("P 21 21 21", (0, 1, 0, 1, 0, 0, 0, 0, -1), -4, (0.4, 0.25, 0.2, 0.15)),
    "p21_two": ("P 1 21 1", (1, 0, 0, 0, -1, 0, 0, 0, -1), 2, (0.6, 0.4)),
    "p21c_two": ("P 1 21/c 1", (1, 0, 1, 0, -1, 0, 0, 0, -1), 2, (0.6, 0.4)),
    "pm1_three": ("P -1", (0, -1, 0, 1, -1, 0, 0, 0, 1), 3, (0.45, 0.25, 0.3)),
    "c2c_two": ("C 1 2/c 1", (1, 0, 1, 0, -1, 0, 0, 0, -1), 2, (0.6, 0.4)),           # components that the centring extinguishes
    "p4_two": ("P 4", (0, 1, 0, 1, 0, 0, 0, 0, -1), 2, (0.6, 0.4)),
}
POLAR = {"p21_two": "y", "p4_two": "z"}
FAST = ["p21c_two"]


def params(names):
    return [pytest.param(n, marks=() if n in FAST else pytest.mark.slow) for n in names]


def case(name, seed, **kw):
    symbol, law, n, fractions = CASES[name]
    return ti.abin_case(symbol, seed, law, n, fractions, extra=("ABIN",) + tuple(kw.pop("extra", ())), **kw) + (law, n)


def write(directory, name, ins, hkl, fab):
    directory.mkdir(parents=True, exist_ok=True)
    (directory / (name + ".ins")).write_text(ins)
    (directory / (name + ".hkl")).write_text(hkl)
    (directory / (name + ".fab")).write_text(fab)


@pytest.mark.parametrize("name", params(CASES))
def test_the_lines_of_the_components_agree_with_shelxl_at_l_s_0(tmp_path, name):
    """L.S. 0, LIST 4, noise-free data, f'' in the model and in name.fab (BOTH_SIDES): Fc^2 of every reflection is shelxl's, and the
    reading of a component's line as a data index (native_rows.twin_partial changed) is not."""
    ins, hkl, fab, info, law, n = case(name, 31 + list(CASES).index(name), both_sides=True, noise=False, cycles=0)
    different, absent, count = ti.component_overlap(ins, hkl, law, n)
    assert different > 0.5
    write(tmp_path / "shelxl", "cmp", ins, hkl, fab)
    assert shelxl.run(tmp_path / "shelxl", "cmp", flags=("-t1",), mem="2g").returncode == 0
    reference = (tmp_path / "shelxl" / "cmp.fcf").read_text()
    write(tmp_path / "takanawa", "cmp", ins, hkl, fab)

    def fcf_text():
        refined = job.refine_files(tmp_path / "takanawa" / "cmp.ins", strict=True)
        return fcf.write(fcf.document(refined.refinement, insfile.read(ins), "cmp", 4))
    report = fcf_check.compare(reference, fcf_text())
    assert report.ok, fcf_check.format_report(report)
    real = native_rows.twin_partial
    detected = []
    # the readings that are not shelxl's: the line of a component as a data index, and (for the matrices with the inversion in them)
    # the conjugate of A + iB at the opposite index as a data index
    readings = {
        "data index": lambda partial, label, line, kind, general: np.where(
            np.asarray(kind) == 0, real(partial, label, line, kind, general), partial.at(np.asarray(line))),
        "conjugate at the opposite": lambda partial, label, line, kind, general: np.where(
            np.asarray(kind) == 0, real(partial, label, line, kind, general), np.conj(partial.at(-np.asarray(line)))),
    }
    for what, reading in readings.items():
        native_rows.twin_partial = reading
        try:
            wrong = fcf_check.compare(reference, fcf_text())
        finally:
            native_rows.twin_partial = real
        if not wrong.ok and wrong.fc2_over > 0:
            detected.append(what)
    assert detected, name


def _only_the_polar_axis(result, axis):
    rows = [row for row in result.failures if not (axis and re.match(r"^\S+ %s( su)?$" % axis, row.item))]
    shown = [row for row in rows if re.match(r"(\d+) digits", str(row.tolerance)) and abs(float(row.shelxl) - float(row.takanawa)) <= 1.5e-5]
    return [row for row in rows if row not in shown[:4]]


@pytest.mark.parametrize("name", params(CASES))
def test_the_refinement_with_abin_agrees_with_shelxl(tmp_path, name):
    """Noise (3 % and 2 counts), f'' in the model only (the part of a SQUEEZE has none, and the data are then consistent with the rule: shelxl's
    wR2 at the true BASF is 0.000), L.S. 10: R1, wR2, the parameters with su, BASF.  A polar group has its polar axis free (D-127, I-9)."""
    ins, hkl, fab, info, law, n = case(name, 41 + list(CASES).index(name), both_sides=False, anomalous=True, noise=True, cycles=10)
    result = compare.compare(ins, hkl, tmp_path, mem="2g", fab_text=fab)
    other = _only_the_polar_axis(result, POLAR.get(name))
    assert not other, compare.format_comparison(result)


@pytest.mark.slow
@pytest.mark.parametrize("name", ["p21c_two", "pm1_three", "p212121_neg4", "c2c_two"])
@pytest.mark.parametrize("extra, lists", [(("FMAP 2", "PLAN 10"), ("LIST 6",)), (("EXTI 0.002",), ("LIST 4",)), (("TWST 1",), ("LIST 4",))])
def test_the_sections_agree_with_shelxl(tmp_path, name, extra, lists):
    """LIST 6 with the difference map and its peaks, EXTI, and TWST (a positive n): the lines of name.lst and the terminal that the check
    pairs, the table of the most disagreeable reflections and the .fcf."""
    if extra == ("TWST 1",) and CASES[name][2] < 0:
        pytest.skip("TWST is not used with a negative n")
    ins, hkl, fab, info, law, n = case(name, 51 + list(CASES).index(name), extra=extra, lists=lists, anomalous=True, noise=True, cycles=6)
    out = listing_check.run_both(ins, hkl, tmp_path, "cmp", fab_text=fab)
    report = listing_check.check(out["shelxl"][0], out["shelxl"][1], out["takanawa"][0], out["takanawa"][1], name, symmetry=out["symmetry"],
                                 ties=out["ties"])
    bad = [p for p in report.pairs if not (p.layout_ok and p.values_ok is not False)]
    assert not bad and not report.missing and not report.extra, listing_check.format_report(report)
    assert all(row.ok for row in report.table)
    assert fcf_check.compare(out["shelxl_fcf"], out["takanawa_fcf"], name).ok


@pytest.mark.parametrize("name", [pytest.param("p21c_two"), pytest.param("p212121_neg4", marks=pytest.mark.slow),
                                  pytest.param("pm1_three", marks=pytest.mark.slow)])
def test_the_lines_that_name_fab_lacks_are_named_as_shelxl_names_them(tmp_path, name):
    """Three classes (and their Friedel opposites where the group has no centre) left out of name.fab: the lines named, in their order,
    with the number of the component, and the count are shelxl's (every component of every reflection is asked for; the reflections in
    the order of name.fcf, the components of one from the last to the first)."""
    import random
    ins, hkl, fab, info, law, n = case(name, 61 + list(CASES).index(name), both_sides=True, noise=False, cycles=0)
    rows = fab.splitlines()
    body, end = rows[:-1], rows[-1]
    keys = [tuple(int(v) for v in r.split()[:3]) for r in body]
    pick = random.Random(1).sample(range(len(body)), 3)
    gone = {i for i in pick} | {keys.index(tuple(-v for v in keys[i])) for i in pick if tuple(-v for v in keys[i]) in keys}
    short = "\n".join([r for i, r in enumerate(body) if i not in gone] + [end]) + "\n"
    write(tmp_path / "shelxl", "cmp", ins, hkl, short)
    write(tmp_path / "takanawa", "cmp", ins, hkl, short)
    mine = lambda text: [line for line in text.splitlines() if "artial" in line or "TERMINATED" in line]
    reference = mine(shelxl.run(tmp_path / "shelxl", "cmp", flags=("-t1",), mem="2g").stdout)
    assert reference and "TERMINATED" in reference[-1]
    out = io.StringIO()
    job.run(str(tmp_path / "takanawa" / "cmp"), threads=1, stream=out)
    assert mine(out.getvalue()) == reference


def with_free(ins, m):
    return re.sub(r"(?m)^L\.S\. (\d+).*$", lambda mo: "L.S. %s -%d" % (mo.group(1), m), ins, count=1)


@pytest.mark.parametrize("name", [pytest.param("p21c_two"), pytest.param("pm1_three", marks=pytest.mark.slow),
                                  pytest.param("p212121_neg4", marks=pytest.mark.slow), pytest.param("c2c_two", marks=pytest.mark.slow)])
def test_the_free_reflections_of_a_general_twin_have_no_a_plus_ib_as_in_shelxl(tmp_path, name):
    """ABIN, a general twin and `L.S. 6 -5`: R1(Free), Nfree, the lines of name.lst and the .fcf (the free reflections are calculated
    without A + iB, the components of them too) are shelxl's."""
    ins, hkl, fab, info, law, n = case(name, 71 + list(CASES).index(name), anomalous=True, noise=True, cycles=6, lists=("LIST 4",))
    ins = with_free(ins, 5)
    assert re.search(r"(?m)^L\.S\. 6 -5", ins)
    out = listing_check.run_both(ins, hkl, tmp_path, "cmp", fab_text=fab)
    report = listing_check.check(out["shelxl"][0], out["shelxl"][1], out["takanawa"][0], out["takanawa"][1], name, symmetry=out["symmetry"],
                                 ties=out["ties"])
    # (Sigma-A of a small reference set is within the limit of docs/findings/rfree.md, 1.8, but the check's own limit is tighter)
    bad = [p for p in report.pairs if not (p.layout_ok and p.values_ok is not False) and p.kind != "Sigma-A"]
    assert not bad and not report.missing and not report.extra, listing_check.format_report(report)
    sigma = [float(re.search(r"Sigma-A = ([\d.]+) for reference", t).group(1)) for t in (out["shelxl"][1], out["takanawa"][1])]
    assert abs(sigma[0] - sigma[1]) < 0.01, sigma
    assert "R1(Free)" in out["shelxl"][1] and "R1(Free)" in out["takanawa"][1]
    assert fcf_check.compare(out["shelxl_fcf"], out["takanawa_fcf"], name).ok


@pytest.mark.slow
@pytest.mark.parametrize("name", ["p21c_two", "p212121_neg4"])
def test_the_lines_that_only_free_reflections_need_are_not_asked_for(tmp_path, name):
    """Twelve classes (and their Friedel opposites) left out of name.fab with R_free: shelxl asks for the lines of the components of the
    reflections that the refinement keeps and not for those of the free ones; the count of the stop (every component of every work reflection)
    and the number of the lines named are takanawa's too.  The lines named are the first 20 in the order of the calculation, and that order is not: with R_free shelxl calculates the reflections in an order in which the
    work reflections at the end of the list stand in the places of the free ones (the same with no twin and with an inversion twin,
    docs/findings/twin.md, `ABIN and general twins`)."""
    import random
    ins, hkl, fab, info, law, n = case(name, 81 + list(CASES).index(name), both_sides=True, noise=False, cycles=0)
    ins = with_free(ins.replace("L.S. 0", "L.S. 1"), 4)
    rows = fab.splitlines()
    body, end = rows[:-1], rows[-1]
    keys = [tuple(int(v) for v in r.split()[:3]) for r in body]
    pick = random.Random(2).sample(range(len(body)), 12)
    gone = {i for i in pick} | {keys.index(tuple(-v for v in keys[i])) for i in pick if tuple(-v for v in keys[i]) in keys}
    short = "\n".join([r for i, r in enumerate(body) if i not in gone] + [end]) + "\n"
    write(tmp_path / "shelxl", "cmp", ins, hkl, short)
    write(tmp_path / "takanawa", "cmp", ins, hkl, short)
    mine = lambda text: [line for line in text.splitlines() if "artial" in line or "TERMINATED" in line]
    reference = mine(shelxl.run(tmp_path / "shelxl", "cmp", flags=("-t1",), mem="2g").stdout)
    assert reference and "TERMINATED" in reference[-1]
    out = io.StringIO()
    job.run(str(tmp_path / "takanawa" / "cmp"), threads=1, stream=out)
    named = mine(out.getvalue())
    assert named[-1] == reference[-1] and len(named) == len(reference)


COD = Path(__file__).resolve().parents[1] / "data" / "cod" / "twin"


@pytest.mark.slow
@pytest.mark.parametrize("cycles", [0, 8])
@pytest.mark.parametrize("cod", ["2108362", "2022987", "2312546"])
def test_cod_twins_with_their_hydrogen_atoms_in_name_fab_agree_with_shelxl(tmp_path, cod, cycles):
    """The deposited twins of tests/data/cod/twin with the hydrogen atoms (and their AFIX and HFIX) taken out of the model and put in name.fab
    as the part of a SQUEEZE: the data and the twin laws are the deposits' (P2(1)/c twice, P-1)."""
    deposit = cifref.read_deposit(COD / ("%s.cif" % cod))
    res, fab = ti.without_hydrogen(deposit.res_text, deposit.hkl_text)
    ins = shelxl.edited(res, drop={"ACTA", "LIST"}, ls_cycles=cycles, add=["ABIN", "LIST 4"])
    result = compare.compare(ins, deposit.hkl_text, tmp_path, name=cod, mem="2g", fab_text=fab)
    assert not result.failures, compare.format_comparison(result)


# ---- data with measurements whose first component is a systematic absence (docs/findings/twin.md, 0.4.0) ------------------------------------
#
# The first component of such a measurement has no A + iB (the symmetry extinguishes the index), and shelxl writes the measurement under the
# index of the first component that is present; the lines of the components and the names of the classes that name.fab lacks are the same as
# for data without them.

ABSENT_CASES = {
    "c2c_two": CASES["c2c_two"],
    "b21_three": ("Hall: B 2yb", (0, 0, 1, 0, 1, 0, -1, 0, -1), 3, (0.4, 0.25, 0.35)),       # B centring, three components, polar
    "rm3_two": ("R -3 :H", (-1, 0, 0, 0, -1, 0, 0, 0, 1), 2, (0.6, 0.4)),                    # R centring
}
ABSENT_POLAR = {"b21_three": "y"}
# (the seeds of the inputs: seed 72 of the B-centred one has a class of mixed intensity 0.017 and |F0|^2 of 80, so that Fo' = Fo^2 |F0|^2 / |F|^2 is
# 66940 with a sigma of 1.6 and the 5 digits of the intensity that the .fcf has are not enough for 0.05 sigma of it)
ABSENT_SEEDS = {"c2c_two": 77, "b21_three": 79, "rm3_two": 81}


def absent_case(name, seed, **kw):
    symbol, law, n, fractions = ABSENT_CASES[name]
    return ti.abin_case(symbol, seed, law, n, fractions, extra=("ABIN",) + tuple(kw.pop("extra", ())), absent=True, **kw) + (law, n)


@pytest.mark.parametrize("code", [4, 6])
@pytest.mark.parametrize("name", [pytest.param(n, marks=() if n == "c2c_two" else pytest.mark.slow) for n in ABSENT_CASES])
def test_the_lines_of_a_twin_with_absent_first_components_agree_with_shelxl_at_l_s_0(tmp_path, name, code):
    """L.S. 0, noise-free data, f'' in the model and in name.fab, LIST 4 or 6: Fc^2 (A + iB of the lines of the components, none for an index
    that is extinguished) or Fo'^2, |F0| and the phase (F0 + A + iB of the last member's line) are shelxl's, rows written under the indices of
    the components."""
    ins, hkl, fab, info, law, n = absent_case(name, ABSENT_SEEDS[name], both_sides=True, noise=False, cycles=0,
                                              lists=("LIST %d" % code,))
    from takanawa.shelx import build
    group = build.build(ins).xray_structure.space_group()
    assert sum(group.is_sys_absent(tuple(int(line[i:i + 4]) for i in (0, 4, 8))) for line in hkl.splitlines()[:-1]) > 50
    write(tmp_path / "shelxl", "cmp", ins, hkl, fab)
    assert shelxl.run(tmp_path / "shelxl", "cmp", flags=("-t1",), mem="2g").returncode == 0
    write(tmp_path / "takanawa", "cmp", ins, hkl, fab)
    refined = job.refine_files(tmp_path / "takanawa" / "cmp.ins", strict=True)
    report = fcf_check.compare((tmp_path / "shelxl" / "cmp.fcf").read_text(), fcf.write(fcf.document(refined.refinement, insfile.read(ins), "cmp", code)),
                               name, ties=True)
    assert report.ok, fcf_check.format_report(report)


@pytest.mark.slow
@pytest.mark.parametrize("name", list(ABSENT_CASES))
def test_the_refinement_with_abin_of_a_twin_with_absent_first_components_agrees_with_shelxl(tmp_path, name):
    ins, hkl, fab, info, law, n = absent_case(name, ABSENT_SEEDS[name], both_sides=False, anomalous=True, noise=True, cycles=10)
    result = compare.compare(ins, hkl, tmp_path, mem="2g", fab_text=fab)
    other = _only_the_polar_axis(result, ABSENT_POLAR.get(name))
    assert not other, compare.format_comparison(result)


@pytest.mark.parametrize("name", [pytest.param("c2c_two"), pytest.param("b21_three", marks=pytest.mark.slow), pytest.param("rm3_two", marks=pytest.mark.slow)])
def test_the_lines_that_name_fab_lacks_are_named_as_shelxl_names_them_with_absent_first_components(tmp_path, name):
    """Three classes left out of name.fab (and their Friedel opposites where the group has no centre): the lines named, with the number of the
    component, and the count are shelxl's; an index that the symmetry extinguishes asks for no class."""
    import random
    ins, hkl, fab, info, law, n = absent_case(name, ABSENT_SEEDS[name], both_sides=True, noise=False, cycles=0)
    rows = fab.splitlines()
    body, end = rows[:-1], rows[-1]
    keys = [tuple(int(v) for v in r.split()[:3]) for r in body]
    from takanawa.shelx import build
    group = build.build(ins).xray_structure.space_group()
    # (name.fab has the classes of every component, those of an index that the symmetry extinguishes too, and nothing asks for those)
    needed = [i for i, key in enumerate(keys) if not group.is_sys_absent(key)]
    pick = random.Random(1).sample(needed, 3)
    gone = {i for i in pick} | {keys.index(tuple(-v for v in keys[i])) for i in pick if tuple(-v for v in keys[i]) in keys}
    short = "\n".join([r for i, r in enumerate(body) if i not in gone] + [end]) + "\n"
    write(tmp_path / "shelxl", "cmp", ins, hkl, short)
    write(tmp_path / "takanawa", "cmp", ins, hkl, short)
    mine = lambda text: [line for line in text.splitlines() if "artial" in line or "TERMINATED" in line]
    reference = mine(shelxl.run(tmp_path / "shelxl", "cmp", flags=("-t1",), mem="2g").stdout)
    assert reference and "TERMINATED" in reference[-1]
    out = io.StringIO()
    job.run(str(tmp_path / "takanawa" / "cmp"), threads=1, stream=out)
    assert mine(out.getvalue()) == reference


@pytest.mark.slow
@pytest.mark.parametrize("extra, lists", [(("FMAP 2", "PLAN 10"), ("LIST 6",)), (("EXTI 0.002",), ("LIST 4",)), (("TWST 1",), ("LIST 4",))])
def test_the_sections_of_a_twin_with_absent_first_components_agree_with_shelxl(tmp_path, extra, lists):
    """C2/c (centrosymmetric: shelxl writes no Flack x): LIST 6 with the difference map and its peaks, EXTI, TWST: the lines of name.lst and the terminal, the
    table of the most disagreeable reflections and the .fcf."""
    ins, hkl, fab, info, law, n = absent_case("c2c_two", ABSENT_SEEDS["c2c_two"], extra=extra, lists=lists, anomalous=True, noise=True, cycles=6)
    out = listing_check.run_both(ins, hkl, tmp_path, "cmp", fab_text=fab)
    report = listing_check.check(out["shelxl"][0], out["shelxl"][1], out["takanawa"][0], out["takanawa"][1], "c2c_two", symmetry=out["symmetry"],
                                 ties=out["ties"])
    bad = [p for p in report.pairs if not (p.layout_ok and p.values_ok is not False)]
    assert not bad and not report.missing and not report.extra, listing_check.format_report(report)
    # (the table by the index as written: two measurements of one class can be written under indices that the symmetry makes equal, and the
    # check of the table pairs rows by the class)
    def table(text):
        rows = []
        for line in text[text.index("Most Disagreeable Reflections"):].splitlines():
            words = line.split()
            if len(words) == 8 and re.match(r"^-?\d+$", words[0]) and "." in words[3]:
                rows.append((tuple(int(w) for w in words[:3]), [float(w) for w in words[3:]]))
            elif rows and not words:
                break
        return rows
    shelxl_rows, takanawa_rows = table(out["shelxl"][1]), table(out["takanawa"][1])
    assert len(shelxl_rows) == len(takanawa_rows) > 40
    assert [r[0] for r in shelxl_rows] == [r[0] for r in takanawa_rows]
    assert all(abs(a[1][2] - b[1][2]) <= 0.02 and abs(a[1][4] - b[1][4]) <= 0.01 for a, b in zip(shelxl_rows, takanawa_rows))
    assert fcf_check.compare(out["shelxl_fcf"], out["takanawa_fcf"], "c2c_two", ties=True).ok
