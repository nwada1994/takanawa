"""takanawa's listing basics against shelxl (docs/findings/listing-basics.md): the echo of the input
and the cell summary, the memory and cycle headers, the parameter count, the FMAP and GRID lines
and the Electron density line, the rms lines of DFIX and DANG, and the systematic absences
(listing_basics_check.py).  The exceptions are listed in the findings.  Runs shelxl only where it
is installed.
"""

import re
from pathlib import Path

import pytest

from takanawa.dev import cifref, listing_basics_check as lbc, shelxl

import probe

COD = Path(__file__).parents[1] / "data" / "cod"
CCDC = Path(__file__).parents[1] / "data"

pytestmark = [
    pytest.mark.shelxl,
    pytest.mark.skipif(shelxl.find() is None, reason="shelxl not installed"),
]

# the drops of listing_check.py's inputs, without the lines that give the difference map
DROP = {"ACTA", "BOND", "CONF", "HTAB", "MORE", "LIST", "FMAP", "PLAN", "MERG", "EXTI"}


def assert_agrees(tmp_path, ins, hkl, name):
    out = lbc.run_both(ins, hkl, tmp_path, name, mem="2g")
    report = lbc.check(out["shelxl"][0], out["shelxl"][1],
                       out["takanawa"][0], out["takanawa"][1], name)
    print(lbc.format_report(report))
    assert report.failures == [], lbc.format_report(report)
    return report


def pair(report, kind):
    return next(p for p in report.pairs if p.kind == kind)


def negative_part_to_zero(ins):
    """The .ins with its PART lines of a negative part dropped (the atoms fall into the part before) and the
    hydrogen atoms (names H + a digit) inside a negative part dropped."""
    lines, negative = [], False
    for line in ins.split("\n"):
        words = line.split()
        if words and words[0].upper() == "PART":
            negative = len(words) > 1 and int(words[1]) < 0
            if negative:
                continue
        elif negative and words and re.match(r"H\d", words[0]):
            continue
        lines.append(line)
    return "\n".join(lines)


def probe_part_input(sign, target):
    """The probe at L.S. 0 with a C9 in the part of O2A (sign: 'PART 1' or 'PART -1'), 1.45 A from it,
    and a DFIX between them with the given target."""
    base = probe.ins_text(ls_cycles=0)
    c9 = probe._offset(probe.uctbx.unit_cell(probe.CELL), (0.62, 0.40, 0.10), (1.45, 0.0, 0.0))
    text = base.replace("PART 1\nO2A", sign + "\nO2A")
    text = text.replace("PART 2\nO2B", "C9 1 %.5f %.5f %.5f 11.0 0.030 0.030 0.030 0 0 0\nPART 2\nO2B" % c9)
    return shelxl.edited(text, add=["DFIX %s 0.02 O2A C9" % target]), probe.hkl_text(base)


def probe_d_input(ls_cycles, unit_d=None):
    """The probe with D in place of H, without DISP for D; unit_d sets the number of D in UNIT."""
    base = probe.ins_text(ls_cycles=ls_cycles)
    text = base.replace("SFAC C H N O CO", "SFAC C D N O CO").replace("DISP $H 0 0 0\n", "")
    if unit_d is not None:
        text = text.replace("UNIT 12 12 4 8 4", "UNIT 12 %d 4 8 4" % unit_d)
    return text, probe.hkl_text(base)


def test_probe_fmap_and_plan_agree(tmp_path):
    base = probe.ins_text(ls_cycles=10)
    ins = shelxl.edited(base, add=["FMAP 2", "PLAN 10"])
    report = assert_agrees(tmp_path, ins, probe.hkl_text(base), "probe_fmap")
    assert pair(report, "FMAP").shelxl == " FMAP   2   2  15"
    assert pair(report, "electron density").shelxl == "1"


def test_cod_restraint_rms_agree_without_refinement(tmp_path):
    d = cifref.read_deposit(COD / "1573263.cif")
    ins = shelxl.edited(d.res_text, drop=DROP, ls_cycles=0,
                        add=["DFIX 1.8 0.02 C1 C2", "DANG 2.5 0.04 C1 C3"])
    report = assert_agrees(tmp_path, ins, d.hkl_text, "1573263_rms")
    assert pair(report, "rms DANG (name.lst)").shelxl == "8.4"


def test_cod_more0_agrees(tmp_path):
    # MORE 0: no 'Least-squares cycle' line; the echo ends at the MORE 0 line
    d = cifref.read_deposit(COD / "1573263.cif")
    ins = shelxl.edited(d.res_text, drop=DROP, ls_cycles=3,
                        add=["MORE 0", "DFIX 1.8 0.02 C1 C2", "DANG 2.5 0.04 C1 C3"])
    report = assert_agrees(tmp_path, ins, d.hkl_text, "1573263_more0")
    assert pair(report, "cycle").shelxl == "0"


def test_more_minus_1_and_minus_2_keep_the_echo_and_the_cycles(tmp_path):
    # shelxl writes the echo up to HKLF and the cycle headers under MORE -1 and -2, as under MORE 1
    base = probe.ins_text(ls_cycles=3)
    for value in ("-1", "-2"):
        ins = shelxl.edited(base, add=["MORE " + value])
        report = assert_agrees(tmp_path, ins, probe.hkl_text(base), "probe_more" + value)
        assert pair(report, "cycle").shelxl != "0"


def test_explicit_grid_writes_no_grid_block(tmp_path):
    # FMAP 2 with an axis and a GRID: shelxl sets no grid, so no 'FMAP and GRID set by program' block
    base = probe.ins_text(ls_cycles=10)
    ins = shelxl.edited(base, add=["FMAP 2 3 4", "GRID 0 0 0 2 2 2"])
    report = assert_agrees(tmp_path, ins, probe.hkl_text(base), "probe_explicit_grid")
    assert pair(report, "FMAP").shelxl == "" and pair(report, "GRID").shelxl == ""
    assert pair(report, "electron density").shelxl == "1"


def test_fmap_axis_without_grid_writes_no_grid_block(tmp_path):
    base = probe.ins_text(ls_cycles=10)
    ins = shelxl.edited(base, add=["FMAP 2 3 53"])
    report = assert_agrees(tmp_path, ins, probe.hkl_text(base), "probe_axis_without_grid")
    assert pair(report, "FMAP").shelxl == ""


def test_negative_fmap_code_is_listed_with_its_sign(tmp_path):
    base = probe.ins_text(ls_cycles=10)
    ins = shelxl.edited(base, add=["FMAP -2", "PLAN 10"])
    report = assert_agrees(tmp_path, ins, probe.hkl_text(base), "probe_fmap_minus2")
    assert pair(report, "FMAP").shelxl == " FMAP  -2   2  15"


def test_grid_without_interior_node_writes_the_electron_density_line(tmp_path):
    base = probe.ins_text(ls_cycles=10)
    ins = shelxl.edited(base, add=["FMAP 2 3 -1", "GRID 0 0 0 2 2 2"])
    report = assert_agrees(tmp_path, ins, probe.hkl_text(base), "probe_no_interior")
    assert pair(report, "electron density").shelxl == "1"
    assert pair(report, "FMAP").shelxl == ""


def test_dfix_inside_one_part_is_written_as_shelxl_writes_it(tmp_path):
    # shelxl: 0.0500 A for the value 1.45 and the target 1.40, with PART 1 and with PART -1
    for sign in ("PART 1", "PART -1"):
        ins, hkl = probe_part_input(sign, 1.40)
        report = assert_agrees(tmp_path, ins, hkl, "probe_part_" + sign.replace(" ", ""))
        assert pair(report, "rms DFIX (name.lst)").shelxl == "0.05"


def test_dfix_between_two_parts_is_not_applied(tmp_path):
    # shelxl applies no restraint between PART 1 and PART 2: no rms line
    base = probe.ins_text(ls_cycles=0)
    report = assert_agrees(tmp_path, shelxl.edited(base, add=["DFIX 0.7 0.02 O2A O2B"]),
                           probe.hkl_text(base), "probe_part_cross")
    assert pair(report, "rms DFIX (name.lst)").shelxl == ""


def test_dang_1_3_row_beside_a_1_2_row_gives_the_1_3_value(tmp_path):
    d = cifref.read_deposit(COD / "1573263.cif")
    ins = shelxl.edited(d.res_text, drop=DROP, ls_cycles=0,
                        add=["DANG 2.5 0.04 C1 C3", "DANG 1.4 0.02 C1 C2"])
    report = assert_agrees(tmp_path, ins, d.hkl_text, "1573263_dang_mixed")
    assert pair(report, "rms DANG (name.lst)").shelxl == "8.4"


def test_d_gives_the_cell_summary_with_one_electron_each(tmp_path):
    ins, hkl = probe_d_input(0)
    report = assert_agrees(tmp_path, ins, hkl, "probe_dtest")
    assert pair(report, "cell summary").shelxl.split()[1] == "284"


def test_d_takes_the_absorption_of_hydrogen(tmp_path):
    # 10000 D without DISP: shelxl's Mu is 0.48 (the hydrogen value per atom), not 0.96 (the mass of D)
    ins, hkl = probe_d_input(0, unit_d=10000)
    report = assert_agrees(tmp_path, ins, hkl, "probe_dtest_mu")
    assert pair(report, "cell summary").shelxl.split()[2] == "0.48"


def cube_head(unit, sfac="C N O H"):
    """The head of a 10 A cube input (LATT 1, L.S. 0) with the given SFAC and UNIT."""
    return ("TITL t\nCELL 0.71073 10.0 10.0 10.0 90 90 90\nZERR 1 0.001 0.001 0.001 0 0 0\nLATT 1\n"
            "SFAC %s\nUNIT %s\nL.S. 0\n" % (sfac, unit))


WATER = ("O1W 3 0.6 0.6 0.6 11.0 0.03\n"
         "H1W 4 0.696 0.6 0.6 11.0 0.05\n"
         "H2W 4 0.57596 0.69294 0.6 11.0 0.05\n")
DFIX_WATER = "DFIX 0.84 O1W H1W O1W H2W\n"
C1 = "C1 1 0.45 0.30 0.30 11.0 0.03\n"
C2 = "C2 1 0.30 0.30 0.30 11.0 0.03\n"
C2B = "C2B 1 0.39727 0.46162 0.30 11.0 0.03\n"
C3 = "C3 1 0.2487 0.44095 0.30 11.0 0.03\n"
C3S = "C3 1 0.7513 0.55905 0.70 11.0 0.03\n"


def known_difference(tmp_path, ins, name, known):
    """The comparison of an input whose differences are known (findings section 3): exactly the pairs in
    known fail.  Returns the report and the outputs of both programs."""
    hkl = probe.hkl_text(ins)
    out = lbc.run_both(ins, hkl, tmp_path, name, mem="2g")
    report = lbc.check(out["shelxl"][0], out["shelxl"][1], out["takanawa"][0], out["takanawa"][1], name)
    print(lbc.format_report(report))
    assert {p.kind for p in report.failures} == set(known), lbc.format_report(report)
    return report, out


def test_centre_split_in_the_file_order_agrees(tmp_path):
    # C2 (PART 1) before C2B (PART 2): shelxl gives 2.89 deg., the value of C2 (findings section 3.2)
    ins = cube_head("3 1", "C N") + C1 + "PART 1\n" + C2 + "PART 2\n" + C2B + "PART 0\n" + C3 \
        + "DANG 2.5 0.04 C1 C3\nHKLF 4\n"
    report = assert_agrees(tmp_path, ins, probe.hkl_text(ins), "centre_split_dang")
    assert pair(report, "rms DANG (name.lst)").shelxl == "2.89"


def test_symmetric_end_agrees(tmp_path):
    # the end C3 is the image of C3S under EQIV $1 (findings section 3.2): 2.89 deg. in both
    ins = cube_head("3 1", "C N") + C1 + C2 + C3S + "EQIV $1 -X+1,-Y+1,-Z+1\nDANG 2.5 0.04 C1 C3_$1\nHKLF 4\n"
    report = assert_agrees(tmp_path, ins, probe.hkl_text(ins), "symmetric_end_dang")
    assert pair(report, "rms DANG (name.lst)").shelxl == "2.89"


def test_hydrogen_dfix_rows_alone_give_no_line_as_in_shelxl(tmp_path):
    # shelxl writes no rms line for the two DFIX rows of a water (its Summary gives 0.12 A), and takanawa writes
    # none either, with nothing named: a line needs a row without a hydrogen end (findings section 3.1).  The
    # DANG between the hydrogens gives no line in either
    ins = cube_head("0 0 1 2") + WATER + DFIX_WATER + "DANG 1.40 H1W H2W\nHKLF 4\n"
    report, out = known_difference(tmp_path, ins, "water_hydrogen_only", set())
    assert pair(report, "rms DFIX (name.lst)").shelxl == "" and pair(report, "rms DFIX (name.lst)").takanawa == ""
    assert "rms of the DFIX values" not in out["takanawa"][1]
    assert pair(report, "rms DANG (name.lst)").ok is True
    assert "rms of the DANG angles" not in out["takanawa"][1]


def test_centre_image_of_the_first_atom_is_named_where_shelxl_takes_c2(tmp_path):
    # DANG C1 C3 has two centres: C2, and the image of O1W (the first atom of the file, bonded to C1 and C3
    # by the inversion).  shelxl takes C2 (2.89 deg.), takanawa the first in the file (2.18 deg.), and the
    # row is named with that centre.  The hydrogen DANG beside it is left out and named (findings section 3.2),
    # and the two hydrogen DFIX rows of the water give no line in either (section 3.1)
    ins = cube_head("3 0 1 2") + WATER + C1 + C2 + C3 + DFIX_WATER + "DANG 1.40 H1W H2W\nDANG 2.5 0.04 C1 C3\nHKLF 4\n"
    report, out = known_difference(tmp_path, ins, "water_carbon_centre_image", {
        "rms DANG (standard output)", "rms DANG (name.lst)"})
    assert pair(report, "rms DANG (name.lst)").shelxl == "2.89"
    assert pair(report, "rms DANG (name.lst)").takanawa == "2.18"
    assert "centre O1W (op -x+1,-y+1,-z+1)" in out["takanawa"][1]
    assert "a hydrogen end: left out of the value" in out["takanawa"][1]


def test_centre_split_reversed_is_a_known_difference(tmp_path):
    # C2B (PART 2) before C2 (PART 1): shelxl still takes C2 (2.89 deg.), takanawa the first in the file, C2B
    # (2.42 deg.), and names the row (findings section 3.2)
    ins = cube_head("3 1", "C N") + C1 + "PART 2\n" + C2B + "PART 1\n" + C2 + "PART 0\n" + C3 \
        + "DANG 2.5 0.04 C1 C3\nHKLF 4\n"
    report, out = known_difference(tmp_path, ins, "centre_split_reversed",
                                   {"rms DANG (standard output)", "rms DANG (name.lst)"})
    assert pair(report, "rms DANG (name.lst)").shelxl == "2.89"
    assert pair(report, "rms DANG (name.lst)").takanawa == "2.42"
    assert "more than one central atom" in out["takanawa"][1]


def test_dfix_with_hydrogen_rows_beside_a_heavy_row_is_left_out_as_in_shelxl(tmp_path):
    # shelxl's DFIX line is the heavy row alone (0.1000 A); takanawa leaves the hydrogen rows out of its value
    # too, and names them (findings section 3.1).  No DANG here: the centre-image case has its own test above
    ins = cube_head("3 0 1 2") + WATER + C1 + C2 + C3 + DFIX_WATER + "DFIX 1.40 0.02 C1 C2\nHKLF 4\n"
    report, out = known_difference(tmp_path, ins, "water_carbon_dfix_mixed", set())
    assert pair(report, "rms DFIX (name.lst)").shelxl == "0.1"
    assert pair(report, "rms DFIX (name.lst)").takanawa == "0.1"
    assert "the rms of the DFIX values: a hydrogen end" in out["takanawa"][1]


@pytest.mark.slow
@pytest.mark.skipif(not (CCDC / "2506278.cif").exists(), reason="CCDC data not in tests/data")
def test_large_grid_has_negative_layer_count(tmp_path):
    # CCDC 2506278: shelxl sets 103 x 103 sections and writes the layer count negative.  The one known
    # difference is the layer start of the GRID line (one unit of its last digit, findings section 5)
    d = cifref.read_deposit(CCDC / "2506278.cif")
    ins = shelxl.edited(d.res_text, drop=DROP | {"ACTA"}, ls_cycles=0, add=["FMAP 2"])
    out = lbc.run_both(ins, d.hkl_text, tmp_path, "2506278_fmap2", mem="2g")
    report = lbc.check(out["shelxl"][0], out["shelxl"][1], out["takanawa"][0], out["takanawa"][1],
                       "2506278_fmap2")
    print(lbc.format_report(report))
    # (the x86_64 SHELXL writes the layer start as takanawa does: only the arm64 one is a unit of the last digit below it)
    assert [p.kind for p in report.failures] == ([] if shelxl.x86() else ["GRID"]), lbc.format_report(report)
    assert re.fullmatch(r" FMAP\s+2\s+3\s+-\d+", pair(report, "FMAP").shelxl)
    # the one known difference is the layer start (one unit of its last digit); the rest of the line, its
    # blanks included, is the same (findings section 5)
    assert lbc.allow_known_grid_difference(pair(report, "GRID").shelxl, pair(report, "GRID").takanawa) \
        == pair(report, "GRID").takanawa


@pytest.mark.slow
@pytest.mark.skipif(not (CCDC / "2333601.cif").exists(), reason="CCDC data not in tests/data")
def test_ccdc_2333601_agrees_except_the_four_known_rms_pairs(tmp_path):
    # CCDC 2333601 (ACTA dropped, MORE 3, L.S. 0; the AFIX groups and every H atom stay): the rms lines of shelxl
    # and takanawa differ (by less than 20 %), for the rows with PART -1 atoms (findings section 3.3).  Those four
    # pairs are the only ones that may differ; every other line is compared as usual.
    # (Until step R-1 takanawa refused a riding hydrogen atom of a PART -1 atom near the 2-fold axis with a fixed
    # occupancy below 1, and the test dropped AFIX and took the hydrogen atoms of the PART -1 atoms out of both
    # inputs.)
    d = cifref.read_deposit(CCDC / "2333601.cif")
    ins = shelxl.edited(d.res_text, drop=DROP, ls_cycles=0, add=["MORE 3"])
    out = lbc.run_both(ins, d.hkl_text, tmp_path, "2333601_more3", mem="2g")
    report = lbc.check(out["shelxl"][0], out["shelxl"][1], out["takanawa"][0], out["takanawa"][1],
                       "2333601_more3")
    print(lbc.format_report(report))
    known = ("rms DFIX (standard output)", "rms DFIX (name.lst)", "rms DANG (standard output)", "rms DANG (name.lst)")
    assert {p.kind for p in report.failures} == set(known), lbc.format_report(report)
    for kind in known:
        shelxl_value, takanawa_value = float(pair(report, kind).shelxl), float(pair(report, kind).takanawa)
        assert shelxl_value != takanawa_value and abs(shelxl_value - takanawa_value) < 0.2 * shelxl_value


@pytest.mark.slow
@pytest.mark.skipif(not (CCDC / "2333601.cif").exists(), reason="CCDC data not in tests/data")
def test_ccdc_2333601_rms_lines_agree_without_the_negative_part(tmp_path):
    # The same input with the PART -1 atoms in PART 0 (and AFIX and the hydrogen atoms of the PART -1 atoms out:
    # a PART 0 atom near the axis would be on a special position): shelxl's rms lines are then takanawa's.
    # So the difference of the test above comes with the PART -1 rows (step R-1; the rule was not found,
    # findings section 3.3)
    d = cifref.read_deposit(CCDC / "2333601.cif")
    ins = shelxl.edited(d.res_text, drop=DROP | {"AFIX"}, ls_cycles=0, add=["MORE 3"])
    ins = negative_part_to_zero(ins)
    out = lbc.run_both(ins, d.hkl_text, tmp_path, "2333601_part0", mem="2g")
    report = lbc.check(out["shelxl"][0], out["shelxl"][1], out["takanawa"][0], out["takanawa"][1],
                       "2333601_part0")
    print(lbc.format_report(report))
    assert report.failures == [], lbc.format_report(report)


@pytest.mark.slow
@pytest.mark.skipif(not COD.exists(), reason="COD structures not in tests/data/cod")
def test_cod_noncentrosymmetric_fmap_agrees(tmp_path):
    d = cifref.read_deposit(COD / "2244206.cif")
    ins = shelxl.edited(d.res_text, drop=DROP, ls_cycles=10, add=["FMAP 2", "PLAN 5"])
    report = assert_agrees(tmp_path, ins, d.hkl_text, "2244206_fmap")
    assert pair(report, "GRID").shelxl.split()[1:] == ["-1.042", "-2", "-2", "1.042", "2", "2"]
