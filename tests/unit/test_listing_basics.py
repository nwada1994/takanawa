"""The listing basics (docs/findings/listing-basics.md): the input echo, the cell summary, the
memory and cycle headers, the parameter count, the rms lines of DFIX and DANG, the FMAP and GRID
lines, and the systematic absence count.  The expected lines are shelxl 2025/1 output (the
survey inputs of the L-0 step); the .ins texts are small, made for the tests."""

import math
import sys

import pytest
from cctbx import sgtbx

from takanawa import cellsummary, job, listing, reflections, rms
from takanawa.dev import listing_basics_check as lbc
from takanawa.restraints import DisplayRow
from takanawa.shelx import build, insfile
from takanawa.shelx.restraints import IDENTITY, AtomRef

UPPU_HEAD = """TITL Uppu42 in P2(1)/c
CELL 0.56086 6.1616 22.3074 5.0396 90.000 99.356 90.000
ZERR 4.0 0.0003 0.0010 0.0002 0.000 0.001 0.000
LATT 1
SYMM -X, 1/2+Y, 1/2-Z
SFAC C H Cl N O
UNIT 20 8 12 4 4
L.S. 0
"""

# the atoms of Uppu42 that the rms tests need (C1 to C4 and their bonds), from its .res
UPPU_ATOMS = """FVAR 0.60537
C1    1    0.638505    0.581499    0.091037    11.00000    0.01120    0.00954 =
         0.01261   -0.00059    0.00255    0.00024
C2    1    0.721699    0.639356    0.154635    11.00000    0.01053    0.01026 =
         0.01187    0.00045    0.00229   -0.00076
C3    1    0.629417    0.674226    0.332007    11.00000    0.01243    0.00901 =
         0.01211   -0.00027    0.00172   -0.00109
C4    1    0.453733    0.651356    0.443068    11.00000    0.01157    0.00902 =
         0.01104   -0.00056    0.00222    0.00019
HKLF 4
"""


@pytest.mark.parametrize("line, expected", [
    (listing.cell_summary(683.4747, 392.0, 0.6419, 793.70, 1.928),
     " V =      683.47     F(000) =     392.0     Mu =   0.64 mm-1      Cell Wt =      793.70    Rho =  1.928"),
    (listing.cell_summary(17402.9188, 5896.0, 17.83, 12418.00, 1.402),
     " V =    17402.92     F(000) =    5896.0     Mu =  17.83 mm-1      Cell Wt =    12418.00    Rho =  1.402"),
    (listing.cell_summary(1299.9462, 284.0, 0.0, 575.98, 0.736),
     " V =     1299.95     F(000) =     284.0     Mu =   0.00 mm-1      Cell Wt =      575.98    Rho =  0.736"),
    (listing.final_parameters(94, 623, (21, 883, 29281)),
     " Total number of l.s. parameters =    94  Maximum vector length =  623   Memory required =     21 /    883 /    29281"),
    (listing.cycle_memory(1, 623, (21, 977, 151058)),
     " Least-squares cycle   1   Maximum vector length =  623   Memory required =     21 /    977 /   151058"),
    (listing.data_memory(757, 47739), " Maximum memory for data reduction =      757 /    47739"),
    (listing.absences(61, 0), " Systematic absence violations:   61    Bad equivalents:    0"),
    (listing.rms_bond_length(0.3936), " R.m.s. bond length deviation (from DFIX values)  0.3936 (A)"),
    (listing.rms_bond_length(3.2064), " R.m.s. bond length deviation (from DFIX values)  3.2064 (A)"),
    (listing.rms_bond_angle(8.40), " R.m.s. bond angle deviation (estimated from DANG)  8.40 (deg.)"),
    (listing.rms_bond_angle(2.71), " R.m.s. bond angle deviation (estimated from DANG)  2.71 (deg.)"),
    (listing.fmap_line(2, 2, 38), " FMAP   2   2  38"),
    (listing.fmap_line(2, 3, 27), " FMAP   2   3  27"),
    (listing.grid_line((-0.714, -2.0, -2.0), (0.714, 2.0, 2.0)),
     " GRID    -0.714  -2  -2     0.714   2   2"),
    (listing.grid_line((-1.042, -2.0, -2.0), (1.042, 2.0, 2.0)),
     " GRID    -1.042  -2  -2     1.042   2   2"),
    (listing.read_instructions(), " Read instructions and data"),
    (listing.ELECTRON_DENSITY, " Electron density synthesis with coefficients Fo-Fc"),
])
def test_lines_as_shelxl_writes_them(line, expected):
    assert line == expected


@pytest.mark.parametrize("text, expected", [
    ("", "  "),
    ("  ", "  "),
    ("TITL x", " TITL x"),
    ("REM a comment  ", " REM a comment"),
    ("  indented comment", "   indented comment"),
    ("WGHT 0.03 0.5   ", " WGHT 0.03 0.5"),
])
def test_echo_of_an_input_line(text, expected):
    assert listing.echo(text) == expected


def _ins(text):
    return insfile.read(text)


def test_cell_summary_from_the_input():
    summary = cellsummary.summary(_ins(UPPU_HEAD + "HKLF 4\n"))
    assert summary.volume == pytest.approx(683.4747, abs=1e-3)
    assert summary.f000 == pytest.approx(392.0)           # the electrons of UNIT, no anomalous part
    # cctbx's current weights, one table for every element: shelxl gives 793.70 for this input,
    # the difference of 0.03 is recorded in docs/findings/listing-basics.md, section 1.3
    assert summary.cell_wt == pytest.approx(793.732, abs=0.001)
    assert summary.rho == pytest.approx(1.928, abs=5e-4)
    assert summary.mu == pytest.approx(0.6419, abs=5e-4)  # NIST at Ag K-alpha, no DISP


def test_d_and_t_give_the_cell_summary_with_hydrogen_absorption():
    # Uppu42's 8 H as D (or T): the line is still written (it was not, before), F(000) and Mu are
    # those of hydrogen (shelxl takes the hydrogen value per atom for D), and only the Cell Wt
    # takes the mass of the isotope
    hydrogen = cellsummary.summary(_ins(UPPU_HEAD + "HKLF 4\n"))
    for symbol in ("D", "T"):
        text = UPPU_HEAD.replace("SFAC C H Cl N O", "SFAC C %s Cl N O" % symbol)
        summary = cellsummary.summary(_ins(text + "HKLF 4\n"))
        assert summary is not None
        assert summary.f000 == pytest.approx(hydrogen.f000)
        assert summary.mu == pytest.approx(hydrogen.mu, rel=1e-12)
    d = cellsummary.summary(_ins(UPPU_HEAD.replace("SFAC C H Cl N O", "SFAC C D Cl N O") + "HKLF 4\n"))
    # the mass of D is CODATA 2018's (cellsummary.ISOTOPES), not the value that fits shelxl's Cell Wt
    assert d.cell_wt == pytest.approx(hydrogen.cell_wt + 8 * (2.01410177812 - 1.008), abs=1e-6)


def test_isotope_masses_and_the_absorption_of_hydrogen():
    assert cellsummary.ISOTOPES["D"] == ("H", 2.01410177812)
    assert cellsummary.ISOTOPES["T"] == ("H", 3.01604928)
    assert cellsummary.weight("H") == pytest.approx(1.008, abs=1e-3)


def test_disp_mu_replaces_the_table_value_per_element():
    # DISP mu (the third number, per atom) replaces the table value of its element: 20 C at 10000
    # and 4 N at 100000 (Uppu42's contents), against the table values of the same elements at Ag K-alpha
    from cctbx.eltbx import attenuation_coefficient as ac

    text = UPPU_HEAD.replace("UNIT", "DISP $C 0.0033 0.0016 10000\nDISP $N 0.0061 0.0033 100000\nUNIT")
    with_disp = cellsummary.summary(_ins(text + "HKLF 4\n"))
    table = cellsummary.summary(_ins(UPPU_HEAD + "HKLF 4\n"))

    def table_part(symbol, n):
        mu_rho = ac.get_table(symbol).mu_rho_at_angstrom(0.56086)
        return n * mu_rho * cellsummary.weight(symbol) / cellsummary.AVOGADRO * 1e24

    expected = table.mu + (20 * 10000 - table_part("C", 20)) / (10.0 * with_disp.volume) \
        + (4 * 100000 - table_part("N", 4)) / (10.0 * with_disp.volume)
    assert with_disp.mu == pytest.approx(expected, rel=1e-9)


def test_no_summary_without_unit_for_each_sfac_entry():
    # insfile.read refuses the mismatch itself (shelxl's check), so the .ins is changed afterwards
    ins = _ins(UPPU_HEAD + "HKLF 4\n")
    ins.unit = ins.unit[:-1]
    assert cellsummary.summary(ins) is None


def test_input_echo_stops_at_hklf_and_places_the_cell_summary_after_unit():
    text = UPPU_HEAD.replace("L.S. 0\n", "") + "WGHT 0.03 0.5\nHKLF 4\nREM after HKLF\nEND\n"
    summary = cellsummary.summary(_ins(text))
    lines = job.input_echo(text, summary)
    assert lines[-1] == " HKLF 4"
    i = next(k for k, line in enumerate(lines) if line.startswith(" UNIT"))
    assert lines[i + 1:i + 4] == ["", listing.cell_summary(summary.volume, summary.f000, summary.mu,
                                                           summary.cell_wt, summary.rho), ""]
    assert not any("after HKLF" in line for line in lines)


def test_input_echo_ends_at_a_more_0_and_writes_it():
    text = UPPU_HEAD + "MORE 0\nFVAR 0.6\nC1 1 0.1 0.2 0.3 11.0 0.01\nHKLF 4\n"
    lines = job.input_echo(text, cellsummary.summary(_ins(text)))
    assert lines[-1] == " MORE 0"
    assert not any("HKLF" in line for line in lines)


def test_input_echo_ends_with_an_eqiv_that_defines_a_number_again():
    # shelxl stops reading there (`** EQIV $CODE ALREADY DEFINED **`), so its echo ends with that line (step L-6r)
    text = UPPU_HEAD + "EQIV $1 -x+1, -y+1, -z\nEQIV $2 x, y, z+1\nEQIV $1 -X, -Y, -Z\nBOND\nFVAR 0.6\nHKLF 4\n"
    lines = job.input_echo(text, None)
    assert lines[-1] == " EQIV $1 -X, -Y, -Z"
    assert lines.count(" EQIV $1 -x+1, -y+1, -z") == 1 and " EQIV $2 x, y, z+1" in lines
    assert not any("BOND" in line or "FVAR" in line for line in lines)
    # two numbers are not a redefinition
    text = UPPU_HEAD + "EQIV $1 -x+1, -y+1, -z\nEQIV $2 x, y, z+1\nHKLF 4\n"
    assert job.input_echo(text, None)[-1] == " HKLF 4"
    # the number is read as restraints.py reads it: $01 is $1, so $01 and $1 define the same number again
    text = UPPU_HEAD + "EQIV $01 -x+1, -y+1, -z\nEQIV $1 x, y, z+1\nHKLF 4\n"
    assert job.input_echo(text, None)[-1] == " EQIV $1 x, y, z+1"
    # the lines of a FRAG ... FEND block are not EQIV instructions for this
    text = UPPU_HEAD + "FRAG\nEQIV $1 x\nEQIV $1 y\nFEND\nEQIV $1 z\nHKLF 4\n"
    assert job.input_echo(text, None)[-1] == " HKLF 4"


def test_input_echo_keeps_comments_and_blank_lines_as_shelxl_does():
    text = UPPU_HEAD.replace("SFAC", "REM a comment\n\n  indented\n! bang\nSFAC") + "HKLF 4\n"
    lines = job.input_echo(text, None)
    assert " REM a comment" in lines and "  " in lines
    assert "   indented" in lines and " ! bang" in lines


def test_absence_violations_count_at_three_sigma_in_single_precision():
    from cctbx import crystal, miller
    from cctbx.array_family import flex

    cs = crystal.symmetry((10, 10, 10, 90, 90, 90), "P 21/c")
    # (0 1 0) and (0 3 0) are absent (0k0 with k odd, the 2_1 along b); (0 2 0) is not
    indices = flex.miller_index([(0, 1, 0), (0, 3, 0), (0, 2, 0)])
    data = flex.double([3.0, 2.9, 9.0])                 # 3.0 = 3 sigma counts; 2.9 does not
    sigmas = flex.double([1.0, 1.0, 1.0])
    array = miller.array(miller.set(cs, indices, anomalous_flag=False), data=data, sigmas=sigmas)
    assert reflections._absence_violations(array) == 1


def _dang_row(model, a, b, target):
    xs = model.xray_structure
    value = xs.unit_cell().distance(xs.scatterers()[a].site, xs.scatterers()[b].site)
    return DisplayRow("DANG", (AtomRef(a), AtomRef(b)), target, value, 0.04, None)


def _model_and_rows(extra=""):
    text = UPPU_HEAD + UPPU_ATOMS + extra
    model = build.build(text)
    ins = insfile.read(text)
    labels = [s.label for s in model.xray_structure.scatterers()]
    return model, ins, labels


def test_dang_angle_matches_the_shelxl_run_with_one_restraint():
    # DANG 2.5 C1 C3 (C2 is the central atom): shelxl gives 8.40 deg. on this geometry
    model, ins, labels = _model_and_rows()
    rows = [_dang_row(model, labels.index("C1"), labels.index("C3"), 2.5)]
    result = rms.dang_rms(rows, ins, model.xray_structure)
    assert result.value == pytest.approx(8.40, abs=0.005) and result.named == ()


def test_dang_angle_rms_over_two_restraints_matches_shelxl():
    # DANG 2.5 C1 C3 and DANG 2.45 C2 C4 (C3 central): shelxl gives 7.09 deg.
    model, ins, labels = _model_and_rows()
    i = {name: labels.index(name) for name in ("C1", "C2", "C3", "C4")}
    rows = [_dang_row(model, i["C1"], i["C3"], 2.5), _dang_row(model, i["C2"], i["C4"], 2.45)]
    assert rms.dang_rms(rows, ins, model.xray_structure).value == pytest.approx(7.09, abs=0.005)


def test_dang_rms_leaves_out_a_row_without_a_common_neighbour_as_shelxl_does():
    # shelxl: a 1,2 row beside a 1,3 row gives the 1,3 value (8.40 deg., shelxl run rmsmix)
    model, ins, labels = _model_and_rows()
    i = {name: labels.index(name) for name in ("C1", "C3", "C4")}     # C1 and C4 share no neighbour
    rows = [_dang_row(model, i["C1"], i["C3"], 2.5), _dang_row(model, i["C1"], i["C4"], 3.5)]
    result = rms.dang_rms(rows, ins, model.xray_structure)
    assert result.value == pytest.approx(8.40, abs=0.005) and result.named == ()


def test_dang_line_is_not_written_for_rows_without_a_common_neighbour():
    model, ins, labels = _model_and_rows()
    i = {name: labels.index(name) for name in ("C1", "C4")}     # C1 and C4 share no neighbour
    rows = [_dang_row(model, i["C1"], i["C4"], 3.5)]
    assert rms.dang_rms(rows, ins, model.xray_structure).value is None


# A 1,3 pair of carbons in a 10 A cube (fractional coordinates, LATT 1): C2 at the apex, C1 1.5 A from
# it along x and C3 1.5 A from it at 110 degrees.  C2B is another point bonded to both ends, 1.7 A from
# C1 and 1.5 A from C3 (not symmetric, so the choice of the centre shows in the value: 2.89 deg. for
# C2, 2.42 deg. for C2B); C3S is the inversion image of C3, so that
# EQIV $1 (-x+1, -y+1, -z+1) brings it back to C3's position; N2 is on the site of C2 (EXYZ).
CENTRE_HEAD = """TITL the centres of a 1,3 pair in a 10 A cube
CELL 0.71073 10.0 10.0 10.0 90 90 90
ZERR 1 0.001 0.001 0.001 0 0 0
LATT 1
SFAC C N
UNIT 3 1
L.S. 0
"""
C1, C2, C2B, C3 = (0.45, 0.30, 0.30), (0.30, 0.30, 0.30), (0.39727, 0.46162, 0.30), (0.2487, 0.44095, 0.30)
ATOM_C1 = "C1 1 0.45 0.30 0.30 11.0 0.03"
ATOM_C2 = "C2 1 0.30 0.30 0.30 11.0 0.03"
ATOM_C2B = "C2B 1 0.39727 0.46162 0.30 11.0 0.03"
ATOM_C3 = "C3 1 0.2487 0.44095 0.30 11.0 0.03"
ATOM_C3S = "C3 1 0.7513 0.55905 0.70 11.0 0.03"
ATOM_N2 = "N2 2 0.30 0.30 0.30 11.0 0.03"
RING = ((0.30, 0.30, 0.30), (0.45, 0.30, 0.30), (0.375, 0.42990, 0.30))     # three bonded carbons


def _centre_model(atoms, extra=""):
    text = CENTRE_HEAD + "".join(line + "\n" for line in atoms) + extra + "HKLF 4\n"
    model = build.build(text)
    return model, insfile.read(text), [s.label for s in model.xray_structure.scatterers()]


def _row(model, a, b, target, operation=IDENTITY):
    """A DANG row between atom a and atom b (under operation), at the distance the model gives."""
    xs = model.xray_structure
    sites = xs.sites_frac()
    value = xs.unit_cell().distance(sites[a], sgtbx.rt_mx(operation) * sites[b])
    return DisplayRow("DANG", (AtomRef(a), AtomRef(b, operation)), target, value, 0.04, None)


def _angle(d12, d23, d13):
    return math.degrees(math.acos((d12 * d12 + d23 * d23 - d13 * d13) / (2.0 * d12 * d23)))


def _deviation(cell, end1, centre, end2, target):
    """The deviation the DANG line takes for these positions (fractional): the angle at the centre at
    the distance of the ends minus the angle at the target, computed here from the positions alone."""
    d12, d23 = cell.distance(end1, centre), cell.distance(centre, end2)
    return _angle(d12, d23, cell.distance(end1, end2)) - _angle(d12, d23, target)


def test_dang_centre_split_between_two_parts_takes_the_first_centre_and_names_the_row():
    # C2 (PART 1) and C2B (PART 2) are both bonded to both ends: the first centre in the file (C2) is
    # taken, and the row is named for the choice (listing-basics.md, section 3.2).  C2 is a PART atom,
    # so the row is named for its centre too
    model, ins, labels = _centre_model([ATOM_C1, "PART 1", ATOM_C2, "PART 2", ATOM_C2B, "PART 0", ATOM_C3])
    cell = model.xray_structure.unit_cell()
    rows = [_row(model, labels.index("C1"), labels.index("C3"), 2.5)]
    result = rms.dang_rms(rows, ins, model.xray_structure)
    expected = abs(_deviation(cell, C1, C2, C3, 2.5))     # one row: the rms is its absolute deviation
    assert result.value == pytest.approx(expected, abs=1e-9)
    assert _named_rows(result) == (rows, {rms.SEVERAL_CENTRES, rms.PART_ATOM})
    assert {item.centre.index for item in result.named} == {labels.index("C2")}
    assert abs(abs(_deviation(cell, C1, C2B, C3, 2.5)) - expected) > 0.3    # C2B alone gives 2.42 deg.


def test_dang_centres_on_one_site_count_once_and_name_the_row():
    # EXYZ puts N2 on the site of C2: both are bonded to the ends, but they are one site, so the value
    # is the one of C2 and the row is named
    model, ins, labels = _centre_model([ATOM_C1, ATOM_C2, ATOM_C3, ATOM_N2], "EXYZ C2 N2\nEADP C2 N2\n")
    base, base_ins, base_labels = _centre_model([ATOM_C1, ATOM_C2, ATOM_C3])
    result = rms.dang_rms([_row(model, labels.index("C1"), labels.index("C3"), 2.5)], ins, model.xray_structure)
    base_result = rms.dang_rms([_row(base, base_labels.index("C1"), base_labels.index("C3"), 2.5)],
                               base_ins, base.xray_structure)
    assert result.value == pytest.approx(base_result.value, abs=1e-9)
    assert {item.reason for item in result.named} == {rms.ONE_SITE}


def test_dang_with_a_symmetric_end_takes_the_operation_and_names_the_row():
    # C3 is the image of C3S under EQIV $1: its position is bonded to C2 (identity), so the 1,3 pair
    # exists only with the operation
    op = sgtbx.rt_mx("-x+1,-y+1,-z+1").as_xyz()
    model, ins, labels = _centre_model([ATOM_C1, ATOM_C2, ATOM_C3S], "EQIV $1 -X+1,-Y+1,-Z+1\n")
    rows = [_row(model, labels.index("C1"), labels.index("C3"), 2.5, operation=op)]
    result = rms.dang_rms(rows, ins, model.xray_structure)
    image = sgtbx.rt_mx(op) * model.xray_structure.sites_frac()[labels.index("C3")]
    assert result.value == pytest.approx(abs(_deviation(model.xray_structure.unit_cell(), C1, C2, image, 2.5)),
                                         abs=1e-9)
    assert _named_rows(result) == (rows, {rms.SYMMETRY})


def test_dang_between_bonded_ends_of_a_three_membered_ring_takes_the_value_and_names_it():
    model, ins, labels = _centre_model(["C1 1 %.4f %.4f %.4f 11.0 0.03" % RING[0],
                                        "C2 1 %.4f %.4f %.4f 11.0 0.03" % RING[1],
                                        "C3 1 %.4f %.4f %.4f 11.0 0.03" % RING[2]])
    rows = [_row(model, 0, 2, 1.4)]
    result = rms.dang_rms(rows, ins, model.xray_structure)
    cell = model.xray_structure.unit_cell()
    assert result.value == pytest.approx(abs(_deviation(cell, RING[0], RING[1], RING[2], 1.4)), abs=1e-9)
    assert _named_rows(result) == (rows, {rms.BONDED_ENDS})


def test_dang_target_beyond_the_two_bonds_is_rounded_and_named():
    # the target 3.5 A is longer than the two bonds together: the cosine at the target is below -1, and
    # the angle at the target is taken as 180 deg.; the value is 110 deg., so the deviation is -70 deg.
    model, ins, labels = _centre_model([ATOM_C1, ATOM_C2, ATOM_C3])
    rows = [_row(model, 0, 2, 3.5)]
    result = rms.dang_rms(rows, ins, model.xray_structure)
    cell = model.xray_structure.unit_cell()
    d12, d23 = cell.distance(C1, C2), cell.distance(C2, C3)
    assert result.value == pytest.approx(abs(_angle(d12, d23, cell.distance(C1, C3)) - 180.0), abs=1e-9)
    assert result.value == pytest.approx(70.0, abs=0.01)
    assert _named_rows(result) == (rows, {rms.ROUNDED})


def test_dang_row_with_both_ends_at_one_point_gives_zero_and_is_named():
    # no angle can be made of one point: the line is written as 0 (D-89), and the row is named
    model, ins, labels = _centre_model([ATOM_C1, ATOM_C2, ATOM_C3])
    rows = [_row(model, 0, 0, 2.5)]
    result = rms.dang_rms(rows, ins, model.xray_structure)
    assert result.value == 0.0 and _named_rows(result) == (rows, {rms.NOT_EVALUATED})


def test_rms_warnings_name_three_rows_and_count_the_rest():
    # five rows named alike, each with its central atom C2: the first three are named with [row n] (the
    # restraint table's rule), the count of the rest follows, and the centre is named in each
    model, ins, labels = _centre_model([ATOM_C1, ATOM_C2, ATOM_C3])
    rows = [_row(model, 0, 2, 2.5) for _ in range(5)]
    named = tuple(rms.Named(rms.PART_ATOM, row, AtomRef(labels.index("C2"))) for row in rows)
    message, = job._named_rows(named, ins)
    assert message.endswith(", +2 more")
    assert message.count("DANG C1 C3 centre C2 (value=") == 3
    assert "[row 1]" in message and "[row 3]" in message and "[row 4]" not in message


def test_a_central_atom_image_is_named_with_its_operation():
    # the operation is written after the name when it is not the identity (no EQIV number for a centre)
    model, ins, _ = _centre_model([ATOM_C1, ATOM_C2, ATOM_C3])
    assert job._centre_name(AtomRef(1), ins) == "C2"
    assert job._centre_name(AtomRef(1, "-x+1,-y+1,-z+1"), ins) == "C2 (op -x+1,-y+1,-z+1)"


RMS_INS = """TITL rms warnings
CELL 0.71073 10.0 10.0 10.0 90 90 90
ZERR 1 0.001 0.001 0.001 0 0 0
LATT 1
SFAC C
UNIT 3
L.S. 0
C1 1 0.45 0.30 0.30 11.0 0.03
PART 1
C2 1 0.30 0.30 0.30 11.0 0.03
C3 1 0.2487 0.44095 0.30 11.0 0.03
PART 0
DFIX 1.40 0.02 C2 C3
DANG 2.50 0.04 C1 C3
HKLF 4
"""


def test_rms_warnings_come_after_both_rms_lines_on_the_standard_output_and_in_name_lst(tmp_path):
    # DFIX 1.40 between two atoms of PART 1 (value 1.5) and DANG 2.5 from C1 (PART 0) to C3 (PART 1):
    # the two rms lines, then one warning for each rms, on both outputs
    import io
    import probe
    (tmp_path / "x.ins").write_text(RMS_INS)
    (tmp_path / "x.hkl").write_text(probe.hkl_text(RMS_INS))
    stream = io.StringIO()
    job.run(str(tmp_path / "x"), threads=1, stream=stream)
    for lines in (stream.getvalue().splitlines(), (tmp_path / "x.lst").read_text().splitlines()):
        i = next(k for k, line in enumerate(lines) if "R.m.s. bond length deviation" in line)
        assert "R.m.s. bond angle deviation" in lines[i + 1]
        assert lines[i + 2].startswith(" ** Warning: the rms of the DFIX values: a PART atom")
        assert lines[i + 3].startswith(" ** Warning: the rms of the DANG angles: a PART atom")


def test_dfix_rms_over_the_rows_and_names_only_rows_mixing_parts():
    rows = [DisplayRow("DFIX", (AtomRef(0), AtomRef(1)), 1.8, 1.4064, 0.02, None),
            DisplayRow("DFIX", (AtomRef(1), AtomRef(2)), 1.4, 1.3757, 0.02, None)]
    expected = math.sqrt(((1.4064 - 1.8) ** 2 + (1.3757 - 1.4) ** 2) / 2)
    ins = _ins(UPPU_HEAD + UPPU_ATOMS)
    result = rms.dfix_rms(rows, ins)
    assert result.value == pytest.approx(expected) and result.named == ()
    assert rms.dfix_rms([], ins).value is None


def _named_rows(result):
    """(the rows named, each once, and the reasons they are named for) of an rms result."""
    rows = []
    for item in result.named:
        if all(item.row is not row for row in rows):
            rows.append(item.row)
    return rows, {item.reason for item in result.named}


def test_dfix_inside_one_part_is_counted_and_named():
    # DFIX 1.40 between two atoms of PART 1 (or of PART -1): shelxl gives 0.0500 A for the value 1.45,
    # but every row with a PART atom is named (CCDC 2333601 differs for PART -1 rows)
    ins = _ins(UPPU_HEAD + UPPU_ATOMS)
    rows = [DisplayRow("DFIX", (AtomRef(0, part=1), AtomRef(1, part=1)), 1.40, 1.45, 0.02, None)]
    result = rms.dfix_rms(rows, ins)
    assert result.value == pytest.approx(0.05) and _named_rows(result) == (rows, {rms.PART_ATOM})
    rows = [DisplayRow("DFIX", (AtomRef(0, part=-1), AtomRef(1, part=-1)), 1.40, 1.45, 0.02, None)]
    result = rms.dfix_rms(rows, ins)
    assert result.value == pytest.approx(0.05) and _named_rows(result) == (rows, {rms.PART_ATOM})


def test_dfix_rows_mixing_a_part_with_another_are_counted_and_named():
    rows = [DisplayRow("DFIX", (AtomRef(0), AtomRef(1, part=1)), 1.8, 1.4064, 0.02, None)]
    result = rms.dfix_rms(rows, _ins(UPPU_HEAD + UPPU_ATOMS))
    assert result.value == pytest.approx(abs(1.4064 - 1.8)) and _named_rows(result) == (rows, {rms.PART_ATOM})


# A hydrogen (type 3 of SFAC C N H) next to the carbons of the 1,3 pair: its bonds are not in the
# connectivity (shelxl's table has none either), so a DANG with it is left out and named
CENTRE_H_HEAD = CENTRE_HEAD.replace("SFAC C N\nUNIT 3 1", "SFAC C N H\nUNIT 3 1 1")
H1 = "H1 3 0.70 0.70 0.70 11.0 0.05"            # far from the carbons: no bond to any of them
H2 = "H2 3 0.70 0.70 0.80 11.0 0.05"           # 1 A from H1 (no bond in the connectivity either)
H2_ON_C2 = "H2 3 0.30 0.202 0.30 11.0 0.05"    # 0.98 A from C2 (the centre of C1 and C3)


def _h_model(atoms, extra=""):
    text = CENTRE_H_HEAD + "".join(line + "\n" for line in atoms) + extra + "HKLF 4\n"
    model = build.build(text)
    return model, insfile.read(text), [s.label for s in model.xray_structure.scatterers()]


def test_dang_with_a_hydrogen_end_is_left_out_and_named_and_the_heavy_row_is_taken():
    # the heavy 1,3 pair gives the value (2.89 deg., as shelxl); the hydrogen row is not a 1,3 pair here
    # and is named, and it does not count in the value
    model, ins, labels = _h_model([ATOM_C1, ATOM_C2, ATOM_C3, H1, H2])
    heavy = _row(model, labels.index("C1"), labels.index("C3"), 2.5)
    hydrogen = _row(model, labels.index("H1"), labels.index("H2"), 1.40)
    alone = rms.dang_rms([heavy], ins, model.xray_structure)
    both = rms.dang_rms([heavy, hydrogen], ins, model.xray_structure)
    assert both.value == pytest.approx(alone.value, abs=1e-12)
    assert _named_rows(both) == ([hydrogen], {rms.HYDROGEN_DANG})


def test_dang_with_a_hydrogen_end_on_a_centre_is_left_out_and_named():
    # DANG C1 H2 with H2 on C2: the carbon C2 is bonded to H2, but hydrogen is not in the connectivity
    model, ins, labels = _h_model([ATOM_C1, ATOM_C2, ATOM_C3, H2_ON_C2])
    heavy = _row(model, labels.index("C1"), labels.index("C3"), 2.5)
    hydrogen = _row(model, labels.index("C1"), labels.index("H2"), 2.0)
    both = rms.dang_rms([heavy, hydrogen], ins, model.xray_structure)
    assert both.value == pytest.approx(rms.dang_rms([heavy], ins, model.xray_structure).value, abs=1e-12)
    assert _named_rows(both) == ([hydrogen], {rms.HYDROGEN_DANG})


def test_dang_with_a_hydrogen_end_alone_gives_no_line_and_no_warning():
    # shelxl writes no DANG line for a hydrogen row alone (the water of findings section 3.2), so nothing is named
    model, ins, labels = _h_model([ATOM_C1, ATOM_C2, ATOM_C3, H1, H2])
    result = rms.dang_rms([_row(model, labels.index("H1"), labels.index("H2"), 1.40)], ins, model.xray_structure)
    assert result.value is None and result.named == ()


def test_dfix_with_a_hydrogen_end_beside_a_heavy_row_is_left_out_and_named():
    # shelxl's value is the heavy row alone (0.1000 A, findings section 3.1): the hydrogen row is left out
    # of takanawa's value too, and named for that reason
    model, ins, labels = _h_model([ATOM_C1, ATOM_C2, ATOM_C3, H1])
    heavy = DisplayRow("DFIX", (AtomRef(labels.index("C1")), AtomRef(labels.index("C2"))), 1.40, 1.50, 0.02, None)
    hydrogen = DisplayRow("DFIX", (AtomRef(labels.index("C1")), AtomRef(labels.index("H1"))), 0.96, 1.45, 0.02, None)
    alone = rms.dfix_rms([heavy], ins)
    both = rms.dfix_rms([heavy, hydrogen], ins)
    assert alone.value == pytest.approx(0.1) and both.value == pytest.approx(alone.value, abs=1e-12)
    assert _named_rows(both) == ([hydrogen], {rms.HYDROGEN_DFIX})


def test_dfix_rows_with_hydrogen_ends_alone_give_no_line_and_no_warning():
    # shelxl writes no DFIX line for rows that each have a hydrogen end (the two rows of a water, section 3.1)
    model, ins, labels = _h_model([ATOM_C1, ATOM_C2, ATOM_C3, H1, H2])
    rows = [DisplayRow("DFIX", (AtomRef(labels.index("C1")), AtomRef(labels.index("H1"))), 0.96, 1.45, 0.02, None),
            DisplayRow("DFIX", (AtomRef(labels.index("C2")), AtomRef(labels.index("H2"))), 0.96, 1.20, 0.02, None)]
    result = rms.dfix_rms(rows, ins)
    assert result.value is None and result.named == ()


def test_dfix_hydrogen_row_with_a_part_atom_is_named_for_the_hydrogen_end_only():
    # the row is not in the value, so the PART reason ("the value is taken") does not apply to it
    model, ins, labels = _h_model([ATOM_C1, ATOM_C2, ATOM_C3, H1, H2])
    heavy = DisplayRow("DFIX", (AtomRef(labels.index("C1")), AtomRef(labels.index("C2"))), 1.40, 1.50, 0.02, None)
    hydrogen = DisplayRow("DFIX", (AtomRef(labels.index("C1")), AtomRef(labels.index("H1"), part=1)),
                          0.96, 1.45, 0.02, None)
    result = rms.dfix_rms([heavy, hydrogen], ins)
    assert result.value == pytest.approx(0.1) and _named_rows(result) == ([hydrogen], {rms.HYDROGEN_DFIX})


def test_dang_with_a_part_centre_is_named_with_the_row():
    # the centre C2 is PART 1, the ends are PART 0: the row is named as a PART atom row
    model, ins, labels = _centre_model([ATOM_C1, "PART 1", ATOM_C2, "PART 0", ATOM_C3])
    rows = [_row(model, labels.index("C1"), labels.index("C3"), 2.5)]
    result = rms.dang_rms(rows, ins, model.xray_structure)
    assert result.value == pytest.approx(abs(_deviation(model.xray_structure.unit_cell(), C1, C2, C3, 2.5)),
                                         abs=1e-9)
    assert _named_rows(result) == (rows, {rms.PART_ATOM})


SAME_ATOM_HEAD = """TITL the two images of one N as the centre
CELL 0.71073 2.8 10.0 10.0 90 90 90
ZERR 1 0.001 0.001 0.001 0 0 0
LATT -1
SFAC C N
UNIT 2 1
L.S. 0
"""


def test_dang_centre_of_two_images_of_one_atom_takes_the_identity_image():
    # N1 at x = 0 and its image at x = 1 are both bonded to C1 and C2 (the input of the review): the
    # identity N1 is the centre, and no symmetry reason is named (SEVERAL_CENTRES: two sites)
    text = SAME_ATOM_HEAD + "N1 2 0 0.5 0.5 11.0 0.03\nC1 1 0.48 0.62 0.5 11.0 0.03\n" \
                            "C2 1 0.55 0.40 0.55 11.0 0.03\nHKLF 4\n"
    model = build.build(text)
    ins = insfile.read(text)
    labels = [s.label for s in model.xray_structure.scatterers()]
    rows = [_row(model, labels.index("C1"), labels.index("C2"), 2.3)]
    result = rms.dang_rms(rows, ins, model.xray_structure)
    cell = model.xray_structure.unit_cell()
    identity = (0.0, 0.5, 0.5)
    expected = abs(_deviation(cell, (0.48, 0.62, 0.5), identity, (0.55, 0.40, 0.55), 2.3))
    assert result.value == pytest.approx(expected, abs=1e-9)
    assert {item.reason for item in result.named} == {rms.SEVERAL_CENTRES}
    assert all(item.centre.operation == IDENTITY for item in result.named)


def test_settings_read_the_sign_and_the_axis_of_fmap():
    from takanawa import fourier
    s = fourier.settings(_ins(UPPU_HEAD + "FMAP -2 3 27\nHKLF 4\n"))
    assert s.code == 2 and s.signed and s.axis == 3 and s.explicit is None
    s = fourier.settings(_ins(UPPU_HEAD + "FMAP 2\nHKLF 4\n"))
    assert s.code == 2 and not s.signed and s.axis == 0


def test_the_measured_memory_is_in_kilobytes_on_linux_and_divided_from_bytes_on_macos(monkeypatch):
    from types import SimpleNamespace
    # a stand-in for the resource module, so that the test runs where it is missing (Windows)
    resource = SimpleNamespace(RUSAGE_SELF=0)
    monkeypatch.setitem(sys.modules, "resource", resource)
    resource.getrusage = lambda who: SimpleNamespace(ru_maxrss=5120 * 1024)
    monkeypatch.setattr(sys, "platform", "darwin")         # ru_maxrss is in bytes on macOS
    assert job.peak_memory_kb() == 5120
    resource.getrusage = lambda who: SimpleNamespace(ru_maxrss=5120)
    monkeypatch.setattr(sys, "platform", "linux")          # and in kB on Linux
    assert job.peak_memory_kb() == 5120
    assert job._memory_figures() == (0, 5120, 0)           # the measured figure is the second one


def test_the_measured_memory_is_zero_without_the_resource_module(monkeypatch):
    monkeypatch.setitem(sys.modules, "resource", None)     # import resource then fails (Windows)
    assert job.peak_memory_kb() == 0


def test_a_memory_figure_wider_than_its_field_is_written_in_full():
    # 123456789 kB is wider than the %8d of the field: the field widens, the figure is not cut
    assert listing.data_memory(123456789, 0) == " Maximum memory for data reduction = 123456789 /        0"


FMAP_INS = """TITL the FMAP block
CELL 0.71073 10.0 10.0 10.0 90 90 90
ZERR 1 0.001 0.001 0.001 0 0 0
LATT 1
SFAC C
UNIT 3
L.S. 0
C1 1 0.45 0.30 0.30 11.0 0.03
C2 1 0.30 0.30 0.30 11.0 0.03
C3 1 0.2487 0.44095 0.30 11.0 0.03
FMAP 2
PLAN 5
HKLF 4
"""


def test_the_fmap_line_is_found_with_its_layer_count_stuck_to_the_axis():
    assert lbc.FMAP.search(" FMAP   2   3-103") and lbc.FMAP.search(" FMAP   2   3 -87")
    assert lbc.FMAP.search(" FMAP  -2   2  15") and lbc.FMAP.search(" FMAP   2   2  38")


def test_the_fmap_blocks_and_the_electron_density_lines_are_compared_in_number_and_order(tmp_path):
    # the comparison of a listing with itself passes; the copy of it with a doubled block, with the
    # heading taken out, or with a doubled Electron density line fails (the saved listing is changed)
    import io
    import probe
    (tmp_path / "x.ins").write_text(FMAP_INS)
    (tmp_path / "x.hkl").write_text(probe.hkl_text(FMAP_INS))
    stream = io.StringIO()
    job.run(str(tmp_path / "x"), threads=1, stream=stream)
    out, lst = stream.getvalue(), (tmp_path / "x.lst").read_text()
    assert lbc.check(out, lst, out, lst).failures == []
    lines = lst.split("\n")
    i = lines.index(listing.FMAP_HEADER)              # the heading, a blank, FMAP, GRID, a blank
    assert [line.strip()[:4] for line in lines[i:i + 5]] == ["FMAP", "", "FMAP", "GRID", ""]
    doubled = "\n".join(lines[:i + 5] + lines[i:i + 5] + lines[i + 5:])
    headless = "\n".join(lines[:i] + lines[i + 1:])
    j = next(k for k, line in enumerate(lines) if line == listing.ELECTRON_DENSITY)
    twice = "\n".join(lines[:j + 1] + lines[j:j + 1] + lines[j + 1:])
    for changed, kind in ((doubled, "FMAP and GRID block"), (headless, "FMAP and GRID block"),
                          (twice, "electron density")):
        assert kind in [p.kind for p in lbc.check(out, lst, out, changed).failures]


def test_the_known_grid_difference_is_allowed_for_its_layer_start_only():
    # the known difference of the GRID line of a large grid (findings section 5): the layer start is one unit of
    # its last printed digit off, the rest of the line the same.  The compare test allows that one number
    # (listing_basics_check) and compares the whole line (blanks included); a takanawa line that differs in any
    # other digit or blank, or by more than one unit, must not pass
    shelxl = " GRID    -0.123  -1  -1     0.321   1   1"
    takanawa = " GRID    -0.124  -1  -1     0.321   1   1"
    assert lbc.allow_known_grid_difference(shelxl, takanawa) == takanawa
    assert lbc.allow_known_grid_difference(shelxl, shelxl) == shelxl
    for other in (takanawa.replace("0.321   1   1", "0.322   1   1"),     # another digit
                  takanawa.replace("-0.124  -1", "-0.124 -1"),           # another blank
                  takanawa.replace("-1  -1", "-2  -1"),                  # another increment
                  takanawa.replace("-0.124", "-0.125")):                 # a start two units off
        assert lbc.allow_known_grid_difference(shelxl, other) == shelxl != other
