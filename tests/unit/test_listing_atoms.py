"""The table of the atoms, the parameter table of the cycles and the correlation table (step L-6c,
docs/findings/listing-atoms.md): the lines of the listing module (expected lines are short examples
of shelxl 2025/1 output for COD 1573263 and made-up structures), the rules of cycle_tables, the esds of
atom_listing, and a run of takanawa on a made-up structure."""

import io
import math
import os
import re

import numpy as np
import pytest

import probe
from cctbx import uctbx
from takanawa import atom_listing, cycle_tables, job, listing
from takanawa.dev import listing_atoms_check as lac


# ---- the lines -----------------------------------------------------------------------------------

def test_the_title_line_is_two_blanks_and_the_title_filled_to_77_characters():
    line = listing.atom_title("Uppu42 in P2(1)/c")
    assert line == "  Uppu42 in P2(1)/c" + " " * (77 - 19)
    assert len(line) == 77


def test_a_row_of_an_atom_with_a_tensor_and_the_row_of_its_esds():
    row = listing.atom_row("Cl1", (0.93128, 0.66668, 0.00185), 1.0,
                           (0.01297, 0.01471, 0.01651, 0.00075, 0.00528, -0.00232), 0.01441)
    assert row == (" Cl1         0.93128  0.66668  0.00185    1.00000    0.01297  0.01471  0.01651  0.00075"
                   "  0.00528 -0.00232   0.01441")
    su = listing.atom_su_row(0.00042, (0.00004, 0.00002, 0.00005), 0.0,
                             (0.00008, 0.00008, 0.00009, 0.00006, 0.00006, 0.00006), 0.00004)
    assert su == ("   0.00042   0.00004  0.00002  0.00005    0.00000    0.00008  0.00008  0.00009  0.00006"
                  "  0.00006  0.00006   0.00004")
    assert len(row) == len(su)


def test_the_rows_of_an_isotropic_atom_and_of_a_riding_atom():
    row = listing.atom_row("H1", (0.6606, 0.51672, -0.11151), 1.0, (0.02332,))
    assert row == " H1          0.66060  0.51672 -0.11151    1.00000    0.02332"
    assert listing.atom_su_row(0.03515, (0.00303, 0.00086, 0.00379), 0.0, (0.0,)) == (
        "   0.03515   0.00303  0.00086  0.00379    0.00000    0.00000")
    # a riding atom has no esds of its coordinates and no first column: 38 blanks
    riding = listing.atom_su_row(0.0, (0.0, 0.0, 0.0), 0.0, (0.0,), riding=True)
    assert riding == " " * 42 + "0.00000    0.00000"


def test_the_names_of_long_atoms_keep_their_columns():
    assert listing.atom_row("C123_9999", (0.1, 0.2, 0.12), 1.0, (0.035,) + (0.03,) * 5, 0.03254)[:21] == (
        " C123_9999   0.10000 ")


@pytest.mark.parametrize("values, label, atom, expected", [
    ((3, 0.62569, 0.00023, -0.148), "x", "N1", "     3     0.62569     0.00023    -0.148     x  N1"),
    ((6, 0.03275, 0.00105, 0.193), "U11", "N1", "     6     0.03275     0.00105     0.193    U11 N1"),
    ((20, -0.00097, 0.00247, 0.638), "U12", "C2A^a", "    20    -0.00097     0.00247     0.638    U12 C2A^a"),
    ((128, -0.00005, 0.02391, -0.002), "tors", "H9A", "   128    -0.00005     0.02391    -0.002   tors H9A"),
])
def test_a_row_of_the_parameter_table(values, label, atom, expected):
    assert listing.atom_parameter(*values, label, atom) == expected


def test_the_rows_of_osf_and_a_free_variable():
    assert listing.osf_parameter(1, 0.60537, 0.00061, -0.004) == "     1     0.60537     0.00061    -0.004    OSF"
    assert listing.free_variable_parameter(2, 0.60079, 0.00847, 0.094, 2) == (
        "     2     0.60079     0.00847     0.094   FVAR  2 ")
    assert listing.free_variable_parameter(11, 0.5, 9.99999, 0.0, 11).endswith("   FVAR 11 ")


def test_the_correlation_table_of_shelxl_in_the_order_of_its_columns():
    # 8 elements make 3 rows of three columns, filled downwards: 3, 3, 2
    elements = [(0.9 - 0.1 * i, "A%d" % i, "OSF ") for i in range(8)]
    lines = listing.correlation_lines(elements)
    assert len(lines) == 3
    assert lines[0].startswith("     0.900 A0 / OSF ")
    assert lines[0][40:50] == "     0.600" and lines[0][80:90] == "     0.300"
    assert lines[2][40:50] == "     0.400" and len(lines[2]) == 40 + len("     0.400 A5 / OSF ")
    # the second name keeps the blank at the end of OSF and EXTI, the first one loses it
    assert listing.correlation_lines([(0.813, "EXTI ", "OSF ")]) == ["     0.813 EXTI / OSF "]
    assert listing.correlation_lines([(0.997, "SWAT 2", "SWAT 1")]) == ["     0.997 SWAT 2 / SWAT 1"]


def test_no_correlation_line():
    assert listing.no_correlation(0.5) == " No correlation matrix elements larger than  0.500"


# ---- the rules of the tables ------------------------------------------------------------------------

def rows(*items):
    return [cycle_tables.ListedParameter(n, label, atom, 0.0, 0.1, shift)
            for n, (label, atom, shift) in enumerate(items, 1)]


PARAMETERS = rows(("OSF", "", 0.2), ("FVAR", "2", 0.1), ("x", "C1", 0.5), ("y", "C1", 1.5), ("z", "C1", 3.5),
                  ("U11", "C1", -0.2))


@pytest.mark.parametrize("more, last, expected", [
    (3, False, [1, 2, 3, 4, 5, 6]),
    (4, True, [1, 2, 3, 4, 5, 6]),
    # a row is written when |shift/esd| is above 3 ** (2 - MORE) in a cycle that is not the last one and
    # above a third of that in the last cycle: x 0.5, y 1.5, z 3.5, U11 -0.2
    (2, False, [1, 2, 4, 5]),
    (2, True, [1, 2, 3, 4, 5]),
    (1, False, [1, 2, 5]),
    (1, True, [1, 2, 4, 5]),
    (1.0, False, [1, 2, 5]),
    (-1, False, [1, 2, 5]),
    (-1, True, [1, 2, 4, 5]),
    (-2, False, [1, 2, 4, 5]),
    (-2, True, [1, 2, 3, 4, 5]),
    (0, False, []),
    (0, True, [1, 2, 5]),
    # SHELXL reads a MORE that is not an integer as its integer part
    (2.5, False, [1, 2, 4, 5]),
    (2.5, True, [1, 2, 3, 4, 5]),
    (3.5, False, [1, 2, 3, 4, 5, 6]),
    (float("nan"), False, [1, 2, 5]),
])
def test_the_rows_that_shelxl_writes_follow_more_and_the_place_of_the_cycle(more, last, expected):
    shown = cycle_tables.shown_parameters(PARAMETERS, more, last)
    assert [p.number for p in shown] == expected


def listed(name_shifts):
    """ListedParameter rows of (name, shift/esd) pairs as the table writes the names."""
    out = []
    for number, (name, shift) in enumerate(name_shifts, 1):
        label, _, atom = name.partition(" ")
        out.append(cycle_tables.ListedParameter(number, label, atom, 0.0, 0.1, shift))
    return out


# The rows of SHELXL 2025/1's tables of two cycles of a made-up structure (the restraint framework survey: C6 in a
# 14 x 15 x 16 orthorhombic cell, L.S. 2): the rows of MORE 3 whose |shift/esd| is 0.25 or more, then the
# names of the rows that MORE 2 wrote (the same input, the same cycles).  MORE 1, -1 and 0 wrote OSF only.
FRAMEWORK_MORE_3 = [
    [("OSF", 77.321), ("x C1", -0.255), ("y C1", 0.371), ("z C1", 0.931), ("U11 C1", -1.356), ("U22 C1", 0.61),
     ("U33 C1", 0.252), ("U23 C1", -0.399), ("x C2", -0.289), ("U11 C2", 1.153), ("U33 C2", 0.38),
     ("U23 C2", -0.334), ("U12 C2", 1.472), ("y C3", -1.407), ("z C3", 0.378), ("U11 C3", -0.404),
     ("U33 C3", 1.388), ("U13 C3", -1.034), ("x C4", 0.366), ("z C4", 0.511), ("U22 C4", -1.02),
     ("U33 C4", 0.724), ("U23 C4", 0.709), ("U13 C4", 0.86), ("U12 C4", -0.712), ("x C5", 0.369),
     ("y C5", 0.673), ("U11 C5", -0.255), ("U33 C5", 0.923), ("U23 C5", 0.587), ("U13 C5", -0.495),
     ("U11 C6", -0.732), ("U22 C6", 0.334), ("U33 C6", 0.299), ("U23 C6", 1.318), ("U13 C6", -0.806),
     ("U12 C6", -1.341)],
    [("OSF", 0.2), ("z C1", 0.398), ("U11 C1", -0.431), ("U11 C2", 0.423), ("U12 C2", 0.527), ("y C3", -0.465),
     ("U33 C3", 0.561), ("U33 C4", 0.254), ("U13 C4", 0.385), ("U33 C5", 0.299), ("U23 C5", 0.313),
     ("U23 C6", 0.416), ("U12 C6", -0.506)],
]
FRAMEWORK_MORE_2 = [
    ["OSF", "U11 C1", "U11 C2", "U12 C2", "y C3", "U33 C3", "U13 C3", "U22 C4", "U23 C6", "U12 C6"],
    ["OSF", "z C1", "U11 C1", "U11 C2", "U12 C2", "y C3", "U33 C3", "U13 C4", "U23 C6", "U12 C6"],
]

# the same for COD 1573263 with its atoms moved by about 0.01 A (L.S. 2, 94 parameters; |shift/esd| 0.25 or more)
MOVED_MORE_3 = [
    [("OSF", -1.925), ("x Cl1", 3.378), ("y Cl1", 11.25), ("z Cl1", -1.598), ("U22 Cl1", 0.713),
     ("U12 Cl1", 0.379), ("x Cl2", 6.212), ("y Cl2", 1.367), ("z Cl2", 5.165), ("U13 Cl2", 0.332),
     ("x Cl3", -3.267), ("y Cl3", -2.264), ("z Cl3", -3.083), ("U22 Cl3", -0.341), ("x O1", 0.314),
     ("y O1", -1.253), ("x N1", 0.558), ("y N1", -0.455), ("z N1", 0.875), ("y C1", -2.575), ("x C2", 0.352),
     ("y C2", -5.554), ("U22 C2", 0.841), ("x C3", 0.329), ("y C3", -0.347), ("z C3", 0.321), ("x C4", 0.287),
     ("y C4", 0.774), ("z C4", -1.265), ("y C5", -0.401), ("z C5", -0.473)],
    [("OSF", 1.406), ("x Cl1", 4.362), ("y Cl1", 15.0), ("z Cl1", -2.031), ("U22 Cl1", 0.401),
     ("x Cl2", 8.089), ("y Cl2", 1.882), ("z Cl2", 6.779), ("x Cl3", -4.217), ("y Cl3", -2.904),
     ("z Cl3", -4.033), ("x O1", 0.479), ("y O1", -1.654), ("x N1", 0.766), ("y N1", -0.604), ("z N1", 1.134),
     ("x C1", 0.257), ("y C1", -2.973), ("x C2", 0.432), ("y C2", -7.653), ("U22 C2", 0.486), ("x C3", 0.502),
     ("y C3", -0.544), ("z C3", 0.421), ("x C4", 0.35), ("y C4", 1.148), ("z C4", -1.669), ("y C5", -0.606),
     ("z C5", -0.607)],
]
MOVED_MORE_2 = [        # MORE 2 and MORE -2 wrote the same rows (MORE 2.5 too)
    ["OSF", "x Cl1", "y Cl1", "z Cl1", "x Cl2", "y Cl2", "z Cl2", "x Cl3", "y Cl3", "z Cl3", "y O1", "y C1",
     "y C2", "z C4"],
    ["OSF", "x Cl1", "y Cl1", "z Cl1", "U22 Cl1", "x Cl2", "y Cl2", "z Cl2", "x Cl3", "y Cl3", "z Cl3", "x O1",
     "y O1", "x N1", "y N1", "z N1", "y C1", "x C2", "y C2", "U22 C2", "x C3", "y C3", "z C3", "x C4", "y C4",
     "z C4", "y C5", "z C5"],
]
MOVED_MORE_0 = ["OSF", "x Cl1", "y Cl1", "x Cl2", "z Cl2", "x Cl3", "z Cl3", "y C2"]     # the last cycle only


@pytest.mark.parametrize("more", [2, -2, 2.5])
@pytest.mark.parametrize("full, expected", [(FRAMEWORK_MORE_3, FRAMEWORK_MORE_2), (MOVED_MORE_3, MOVED_MORE_2)])
def test_a_middle_cycle_of_more_2_writes_the_rows_above_1_and_the_last_cycle_those_above_a_third(
        more, full, expected):
    # the rows SHELXL wrote in the first (not the last) cycle have |shift/esd| above 1, which 0.5 and 0.9 are not;
    # the rows of the last cycle are those above 1/3 (a row of 0.313 and one of 0.334 are on its two sides)
    for k, last in ((0, False), (1, True)):
        shown = cycle_tables.shown_parameters(listed(full[k]), more, last)
        assert [p.name.strip() for p in shown] == expected[k]


def test_more_1_and_0_write_the_rows_above_3_in_the_middle_cycles_and_above_1_in_the_last_cycle():
    # MORE 1, -1 and 0 of the framework wrote OSF only (no |shift/esd| above 1 in its last cycle, none above 3 in
    # the first one); MORE 0 of the moved structure wrote one table, of its last cycle, with the rows above 3
    def names(full, more, last):
        return [p.name.strip() for p in cycle_tables.shown_parameters(listed(full), more, last)]
    assert names(FRAMEWORK_MORE_3[0], 1, False) == ["OSF"] and names(FRAMEWORK_MORE_3[1], -1, True) == ["OSF"]
    assert names(FRAMEWORK_MORE_3[1], 0, True) == ["OSF"]
    assert names(MOVED_MORE_3[0], 0, False) == []
    assert names(MOVED_MORE_3[1], 0, True) == MOVED_MORE_0
    # the rule on the other side of the 3 and the 1 (MORE 1 of the moved structure was not run)
    assert names(MOVED_MORE_3[0], 1, False) == ["OSF", "x Cl1", "y Cl1", "x Cl2", "z Cl2", "x Cl3", "z Cl3", "y C2"]
    assert "y Cl2" in names(MOVED_MORE_3[0], 1, True) and "x O1" not in names(MOVED_MORE_3[0], 1, True)


def test_the_extra_parameters_are_always_listed_and_a_small_shift_is_not():
    parameters = rows(("OSF", "", 0.0), ("BASF", "1", 0.0), ("EXTI", "", 0.0), ("SWAT", "1", 0.0),
                      ("x", "C1", 0.0))
    assert [p.label for p in cycle_tables.shown_parameters(parameters, 1, False)] == [
        "OSF", "BASF", "EXTI", "SWAT"]


@pytest.mark.parametrize("more, rule", [
    (3, (0.1, None)), (5, (0.1, None)), (2, (0.25, 24)), (-2, (0.25, 24)), (1, (0.5, 24)),
    (1.0, (0.5, 24)), (-1, (0.5, 24)), (0, None)])
def test_the_correlation_rule(more, rule):
    assert cycle_tables.correlation_rule(more) == rule


def test_the_selection_of_correlations_takes_the_largest_up_to_the_limit_and_names_the_later_first():
    # parameters 1 (OSF), 2 (x C1), 3 (y C1): r(2, 1) = 0.6, r(3, 1) = -0.7, r(3, 2) = 0.3, with the cross terms
    # of the scale factor in `cross`
    sd = np.array([1.0, 1.0])
    dense = np.array([[1.0, 0.3], [0.3, 1.0]])
    cross = np.array([0.6, -0.7])
    parameters = (cycle_tables.ListedParameter(1, "OSF", "", 1.0, 0.1, 0.0),
                  cycle_tables.ListedParameter(2, "x", "C1", 1.0, 0.1, 0.0),
                  cycle_tables.ListedParameter(3, "y", "C1", 1.0, 0.1, 0.0))
    correlation = cycle_tables._correlation(dense, sd, cross, 1.0, {0: 2, 1: 3}, parameters, (0.25, 24))
    assert correlation.elements == (
        (-0.7, "y C1", "OSF "), (0.6, "x C1", "OSF "), (0.3, "y C1", "x C1"))
    only = cycle_tables._correlation(dense, sd, cross, 1.0, {0: 2, 1: 3}, parameters, (0.5, 24))
    assert [e[0] for e in only.elements] == [-0.7, 0.6]
    assert cycle_tables._correlation(dense, sd, cross, 1.0, {0: 2, 1: 3}, parameters, (0.5, 1)).elements == (
        (-0.7, "y C1", "OSF "),)


# ---- the esds of the table of the atoms ------------------------------------------------------------

def test_the_positional_esd_is_the_root_of_the_sum_of_squares_in_an_orthogonal_cell():
    cell = uctbx.unit_cell((8.0, 9.0, 22.0, 90, 90, 90))
    assert atom_listing.positional_esd(cell, (0.0001, 0.0002, 0.00003)) == pytest.approx(
        math.sqrt((8 * 0.0001) ** 2 + (9 * 0.0002) ** 2 + (22 * 0.00003) ** 2))


def test_the_positional_esd_of_an_oblique_cell_grows_with_an_obtuse_angle():
    # the form that fitted SHELXL's first column in P2(1)/c: the sum of the squares in Angstrom plus
    # 2 a c |cos beta| s_x s_z for an obtuse beta (it is the minus of the pair terms of the metric matrix)
    cell = uctbx.unit_cell((6.1616, 22.3074, 5.0396, 90, 99.356, 90))
    sx, sy, sz = 0.00303, 0.00086, 0.00379
    expected = math.sqrt((6.1616 * sx) ** 2 + (22.3074 * sy) ** 2 + (5.0396 * sz) ** 2
                         + 2 * 6.1616 * 5.0396 * abs(math.cos(math.radians(99.356))) * sx * sz)
    assert atom_listing.positional_esd(cell, (sx, sy, sz)) == pytest.approx(expected, rel=1e-9)
    assert 0.0345 < expected < 0.0348        # from the rounded esds; SHELXL's first column is 0.03515


# ---- the reader of the check ------------------------------------------------------------------------

SHELXL_FRAGMENT = """\

  Uppu42 in P2(1)/c

 ATOM           x        y        z         sof        U11      U22      U33      U23      U13      U12       Ueq

 Cl1         0.93128  0.66668  0.00185    1.00000    0.01297  0.01471  0.01651  0.00075  0.00528 -0.00232   0.01441
   0.00042   0.00004  0.00002  0.00005    0.00000    0.00008  0.00008  0.00009  0.00006  0.00006  0.00006   0.00004

 H3          0.68454  0.71328  0.37809    1.00000    0.01345
                                          0.00000    0.00000



 Final Structure Factor Calculation for  Uppu42 in P2(1)/c
"""


def test_the_reader_takes_the_atoms_and_their_esds_out_of_a_listing():
    table = lac.read_atom_table(SHELXL_FRAGMENT)
    assert [a.name for a in table.atoms] == ["Cl1", "H3"]
    assert table.atoms[0].su[:4] == [0.00042, 0.00004, 0.00002, 0.00005]
    assert table.atoms[1].su[:4] == [None, None, None, None] and table.atoms[1].su[4:] == [0.0, 0.0]
    assert lac.atom_differences(table, table)[0] == []


def test_the_reader_takes_the_parameter_and_correlation_tables_out_of_a_listing():
    text = ("     N      value        esd    shift/esd  parameter\n\n"
            "     1     0.60537     0.00061    -0.004    OSF\n"
            "     2     0.60079     0.00847     0.094   FVAR  2 \n"
            "     3     0.62569     0.00023    -0.148     x  N1\n\n"
            " Mean shift/esd =   0.030  Maximum =    -0.528 for   y  C1       \n\n\n"
            " Largest correlation matrix elements\n\n"
            "     0.361 U13 O1 / U33 O1                   0.343 U22 Cl3 / OSF                    -0.245 U33 C1 / U22 C1\n"
            "     0.813 EXTI / OSF \n")
    tables = lac.read_parameter_tables(text)
    assert [row[4] for row in tables[0]] == ["OSF", "FVAR  2", "x  N1"]
    ((elements, _),) = lac.read_correlations(text)
    assert [(r, a, b) for r, a, b in elements][:3] == [
        (0.361, "U13 O1", "U33 O1"), (0.343, "U22 Cl3", "OSF"), (-0.245, "U33 C1", "U22 C1")]
    assert elements[3][1:] == ("EXTI", "OSF")


# ---- a run ----------------------------------------------------------------------------------------

def run(tmp_path, ins, hkl_ins, name="t", flags=None):
    (tmp_path / (name + ".ins")).write_text(ins)
    (tmp_path / (name + ".hkl")).write_text(probe.hkl_text(hkl_ins))
    stream = io.StringIO()
    old = os.getcwd()
    os.chdir(tmp_path)
    try:
        rc = job.run(name, threads=1, stream=stream, flags=dict(flags or {}, t=1))
        assert rc == 0
    finally:
        os.chdir(old)
    return (tmp_path / (name + ".lst")).read_text(), stream.getvalue()


def with_more(more, cycles=3):
    base = probe.ins_text(ls_cycles=cycles)
    return base, (base if more is None else base.replace("HKLF 4", "MORE %s\nHKLF 4" % more))


def test_a_run_with_more_3_lists_every_parameter_in_shelxls_order(tmp_path):
    base, ins = with_more(3)
    lst, out = run(tmp_path, ins, base)
    tables = lac.read_parameter_tables(lst)
    assert len(tables) == 3
    names = [row[4] for row in tables[-1]]
    # OSF, the free variable, then the atoms in the order of the atom list: Co1 x y z U11 ..., an isotropic
    # atom's U is U11, the riding hydrogens have no rows and the torsion of the group stands after C3
    assert names[:2] == ["OSF", "FVAR  2"]
    assert names[2:11] == ["x  Co1", "y  Co1", "z  Co1", "U11 Co1", "U22 Co1", "U33 Co1", "U23 Co1", "U13 Co1",
                           "U12 Co1"]
    assert "tors H3A" in names and not any("H3B" in n or "H3C" in n for n in names)
    assert names.index("tors H3A") > names.index("U12 C3")
    assert names[-8:] == ["x  O2A^a", "y  O2A^a", "z  O2A^a", "U11 O2A^a", "x  O2B^b", "y  O2B^b", "z  O2B^b",
                          "U11 O2B^b"]
    assert [row[0] for row in tables[-1]] == list(range(1, len(names) + 1))
    # the correlation table of every cycle, the later parameter first
    assert lst.count(" Largest correlation matrix elements") + lst.count(" No correlation matrix") == 3


def test_a_run_with_more_1_lists_osf_and_the_free_variable_and_the_correlations_of_the_last_cycle(tmp_path):
    base, ins = with_more(None)
    lst, out = run(tmp_path, ins, base)
    tables = lac.read_parameter_tables(lst)
    assert len(tables) == 3
    assert all([row[4] for row in table][:2] == ["OSF", "FVAR  2"] for table in tables)
    assert lst.count(" Largest correlation matrix elements") + lst.count(" No correlation matrix") == 1
    # after the Max. shift line of the last cycle, before the table of the atoms
    assert lst.index(" Max. shift") < max(lst.rfind(" Largest correlation"), lst.rfind(" No correlation"))
    assert max(lst.rfind(" Largest correlation"), lst.rfind(" No correlation")) < lst.index(" ATOM ")


def test_a_run_with_more_0_writes_one_parameter_table_and_no_correlations_or_atoms(tmp_path):
    base, ins = with_more(0)
    lst, out = run(tmp_path, ins, base)
    assert len(lac.read_parameter_tables(lst)) == 1
    assert "correlation matrix" not in lst and " ATOM " not in lst


def test_the_table_of_the_atoms_has_esds_after_a_cycle_and_none_at_ls_0(tmp_path):
    base = probe.ins_text(ls_cycles=2)
    lst, out = run(tmp_path, base, base)
    table = lac.read_atom_table(lst)
    assert [a.name for a in table.atoms] == ["Co1", "O1", "N1", "C1", "C2", "C3", "H3A", "H3B", "H3C",
                                             "O2A^a", "O2B^b"]
    riding = [a for a in table.atoms if a.name.startswith("H3")]
    assert all(a.su_row is not None and not a.su_row[:38].strip() and a.su[4:] == [0.0, 0.0] for a in riding)
    isotropic = [a for a in table.atoms if a.name.startswith("O2")]
    assert all(len(a.values) == 5 and len(a.su) == 6 for a in isotropic)
    # the two disordered atoms of one free variable have one esd of the sof (and of its complement)
    assert isotropic[0].su[4] == isotropic[1].su[4] > 0
    # SHELXL's blank lines: three before the title, one after it and after the header, one after each atom
    lines = lst.split("\n")
    k = next(i for i, line in enumerate(lines) if line.startswith(" ATOM "))
    assert lines[k - 1] == "" and lines[k - 2].startswith("  probe") and lines[k - 3] == ""
    assert lines[k + 1] == "" and lines[k + 2].startswith(" Co1") and lines[k + 4] == ""
    ls0, _ = run(tmp_path, probe.ins_text(ls_cycles=0), probe.ins_text(ls_cycles=0), name="ls0")
    table0 = lac.read_atom_table(ls0)
    assert all(a.su_row is None for a in table0.atoms)
    lines0 = ls0.split("\n")
    k = next(i for i, line in enumerate(lines0) if line.startswith(" ATOM "))
    assert lines0[k + 2].startswith(" Co1") and lines0[k + 3].startswith(" O1")       # no blank between
    assert "correlation matrix" not in ls0 and "shift/esd  parameter" not in ls0


def test_the_first_column_is_named_as_an_estimate(tmp_path):
    base = probe.ins_text(ls_cycles=1)
    lst, out = run(tmp_path, base, base)
    assert "first column of the esds" in lst and "first column of the esds" in out


def test_osf_is_the_first_row_with_an_esd_and_the_free_variable_the_second(tmp_path):
    base, ins = with_more(3, cycles=6)
    lst, out = run(tmp_path, ins, base)
    last = lac.read_parameter_tables(lst)[-1]
    number, value, esd, shift, name = last[0]
    assert (number, name) == (1, "OSF") and esd > 0 and abs(shift) < 0.05
    assert 0.3 < value < 0.5


def test_a_group_that_refines_its_bond_length_has_esds_for_its_coordinates(tmp_path):
    # AFIX 138 refines the C-H distance: SHELXL lists esds for the coordinates of its atoms (the esds of the
    # sof and of U stay 0); AFIX 137 does not
    base = probe.ins_text(ls_cycles=2)
    lst, _ = run(tmp_path, base.replace("AFIX 137", "AFIX 138"), base)
    atoms = {a.name: a for a in lac.read_atom_table(lst).atoms}
    assert atoms["H3A"].su[:4] != [None] * 4 and atoms["H3A"].su[1] > 0 and atoms["H3A"].su[4:] == [0.0, 0.0]


def test_cgls_has_no_esds_no_parameter_table_and_no_correlations(tmp_path):
    # SHELXL's conjugate gradients give no esds: the table of the atoms has no esd rows (and so no blank
    # lines between the atoms), and the listing has no parameter table and no correlation table
    base = probe.ins_text(ls_cycles=2)
    lst, _ = run(tmp_path, base.replace("L.S. 2", "CGLS 2"), base)
    table = lac.read_atom_table(lst)
    assert table is not None and all(a.su_row is None for a in table.atoms)
    assert "shift/esd  parameter" not in lst and "correlation matrix" not in lst
    lines = lst.split("\n")
    k = next(i for i, line in enumerate(lines) if line.startswith(" ATOM "))
    assert lines[k + 2].startswith(" Co1") and lines[k + 3].startswith(" O1")


@pytest.mark.parametrize("method", ["L.S. 0", "CGLS 0"])
def test_without_esds_the_title_of_the_atoms_has_three_blank_lines_before_it(tmp_path, method):
    # no warning stands under the table of the atoms when there are no esds, so no blank line goes before the
    # title: SHELXL writes three (a blank line is added only before the warnings that follow the table)
    base = probe.ins_text(ls_cycles=0)
    ins = base if method == "L.S. 0" else base.replace("L.S. 0", "CGLS 0")
    lst, _ = run(tmp_path, ins, base)
    lines = lst.split("\n")
    k = next(i for i, line in enumerate(lines) if line.startswith(" ATOM "))
    title = k - 2
    assert lines[title].startswith("  probe") and lines[title + 1] == ""
    before = 0
    while lines[title - 1 - before] == "":
        before += 1
    assert before == 3 and lines[title - 1 - before].strip() != ""


def test_the_sign_of_a_number_does_not_count_in_the_form_of_a_row_but_its_width_does():
    assert lac.layout(" C1  -0.00000  0.10000") == lac.layout(" C1   0.00000  0.10000")
    assert lac.layout(" C1  -0.00010  0.10000") == lac.layout(" C1   0.00010  0.10000")
    assert lac.layout(" C1  -0.00010  0.10000") != lac.layout(" C1  0.000100  0.10000")


def test_a_partly_fixed_u_has_no_row_for_the_fixed_value_and_the_table_is_still_written(tmp_path):
    # coded U values (a fixed U11 of the first atom, EADP with the second): the solver works on reduced
    # parameters then (linear_constraints.py); the table lists the kept ones with the esds of the reduced
    # covariance matrix
    import sys
    from pathlib import Path
    sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts" / "dev"))
    import compare_eadp_exyz as cases
    ins, hkl = cases.CASES["t_fixed_first"][1]()
    (tmp_path / "t.ins").write_text(ins.replace("HKLF 4", "MORE 3\nHKLF 4"))
    (tmp_path / "t.hkl").write_text(hkl)
    old = os.getcwd()
    os.chdir(tmp_path)
    try:
        assert job.run("t", threads=1, stream=io.StringIO(), flags={"t": 1}) == 0
    finally:
        os.chdir(old)
    lst = (tmp_path / "t.lst").read_text()
    tables = lac.read_parameter_tables(lst)
    assert tables and "could not be made" not in lst
    names = [row[4] for row in tables[-1]]
    assert names[0] == "OSF" and "U11 C1" not in names and "U22 C1" in names
    assert [row[0] for row in tables[-1]] == list(range(1, len(names) + 1))
    assert all(row[2] > 0 for row in tables[-1])


def test_the_cycles_report_an_error_in_the_tables_and_go_on(tmp_path, monkeypatch):
    def broken(*args, **kwargs):
        raise ValueError("no table")
    monkeypatch.setattr(cycle_tables, "cycle_tables", broken)
    base = probe.ins_text(ls_cycles=2)
    lst, out = run(tmp_path, base, base)
    assert "could not be made: ValueError: no table" in lst and "Final Structure Factor" in lst
    assert out.count("could not be made") == 1          # named once, not for every cycle


@pytest.mark.parametrize("flags, length", [(None, 623), ({"c": 624}, 623), ({"c": 1000}, 999)])
def test_the_vector_length_of_the_cycle_lines_is_the_command_lines_c_less_one(tmp_path, flags, length):
    # SHELXL's `Maximum vector length` was 623 with -c624 (the default) and 999 with -c1000, in the lines of the
    # cycles and in the final structure factor calculation; the standard output has no such line
    base = probe.ins_text(ls_cycles=2)
    lst, out = run(tmp_path, base, base, flags=flags)
    lengths = [int(line.split("Maximum vector length =")[1].split()[0]) for line in lst.split("\n")
               if "Maximum vector length" in line]
    assert lengths == [length] * 3
    assert "vector length" not in out


def test_the_correlation_table_of_more_3_holds_the_vector_length_less_two_elements(tmp_path):
    # SHELXL's table was cut at 622 elements with -c624 and at 998 with -c1000 (docs/findings/listing-atoms.md)
    elements = tuple((0.9 - i * 1e-4, "x A%d" % i, "OSF ") for i in range(1200))
    correlation = cycle_tables.Correlation(elements, 0.1)
    for vector_length, held in ((624, 622), (1000, 998), (None, 622)):
        out = job.Listing(tmp_path / "x.lst", stream=io.StringIO())
        tables = type("T", (), {})()
        if vector_length is not None:
            tables.vector_length = vector_length
        job._correlation_block(out, correlation, job._correlation_cap(tables, 3))
        out.close()
        rows = [line for line in (tmp_path / "x.lst").read_text().split("\n") if " / " in line]
        assert sum(line.count(" / ") for line in rows) == held
    assert job._correlation_cap(type("T", (), {})(), 2) is None


def test_the_hydrogen_atoms_of_a_rigid_group_have_no_esds_for_their_coordinates(tmp_path):
    # SHELXL writes no coordinate esds for the H atoms of an AFIX 6 group (the other atoms of the group have them)
    base = probe.ins_text(ls_cycles=2)
    lst, _ = run(tmp_path, base, base)
    from takanawa.shelx import build
    model = build.build(base)
    assert atom_listing.riding_atoms(model) == {6, 7, 8}       # the three H of the CH3 group
    rigid = base.replace("AFIX 137", "AFIX 6")
    model = build.build(rigid)
    assert {model.ins.atoms[i].name for i in atom_listing.riding_atoms(model)} == {"H3A", "H3B", "H3C"}


class _SingularNormalMatrix:
    """The least-squares object of the final structure, whose normal matrix scitbx cannot factorise: what a
    structure with a negative principal U gives (docs/findings/listing-atoms.md, section 3)."""

    def __init__(self, ls, message):
        self._ls = ls
        self._message = message

    def covariance_matrix(self, *args, **kwargs):
        raise RuntimeError(self._message)

    def __getattr__(self, name):
        return getattr(self._ls, name)


CHOLESKY = "scitbx Error: normal_equations.h(161): SCITBX_ASSERT(!cholesky.failure) failure in index: 9"


def _bond_input():
    return probe.ins_text(ls_cycles=2).replace("HKLF 4", "BOND\nHKLF 4")


def _singular_final_matrix(monkeypatch, message=CHOLESKY):
    from takanawa import refine
    original = refine.Refinement.covariance_ls
    monkeypatch.setattr(refine.Refinement, "covariance_ls",
                        lambda self: _SingularNormalMatrix(original(self), message))


def _free_variable_su(lst):
    # the free variables are a warning of takanawa's own (step L-6r): `FVAR 2 value su`
    return float(re.search(r"FVAR 2 (\S+) ([^\s;]+)", lst).group(2))


def test_the_esds_come_from_the_last_cycle_when_the_matrix_of_the_final_structure_is_singular(
        tmp_path, monkeypatch):
    # the factorisation of the final structure's normal matrix fails (covariance_matrix of the least-squares object);
    # SHELXL's esds are those of its last cycle: the table of the atoms, the BOND tables and the free variables take
    # the matrix of the last cycle, and one warning names it
    base = _bond_input()
    (tmp_path / "ok").mkdir()
    (tmp_path / "singular").mkdir()
    ok_lst, ok_out = run(tmp_path / "ok", base, base)
    _singular_final_matrix(monkeypatch)
    lst, out = run(tmp_path / "singular", base, base)
    assert "RuntimeError" not in lst and "RuntimeError" not in out
    assert lst.count(job.LAST_CYCLE_COVARIANCE_WARNING) == 1 and out.count(job.LAST_CYCLE_COVARIANCE_WARNING) == 1
    assert job.LAST_CYCLE_COVARIANCE_WARNING not in ok_lst
    # the warning stands before the table of the atoms
    assert lst.index(job.LAST_CYCLE_COVARIANCE_WARNING) < lst.index(" ATOM ")
    # the esds of the last cycle are close to those of the final structure (the cycles had nearly converged)
    for a, b in zip(lac.read_atom_table(ok_lst).atoms, lac.read_atom_table(lst).atoms):
        assert (a.su is None) == (b.su is None)
        if a.su is not None and a.su[1] is not None:
            assert b.su[1] > 0 and b.su[1] == pytest.approx(a.su[1], rel=0.2)
    assert [line for line in lst.split("\n") if "(" in line and "BOND" not in line and "C1" in line]
    assert _free_variable_su(lst) > 0 and _free_variable_su(lst) == pytest.approx(_free_variable_su(ok_lst), rel=0.2)


def test_the_free_variable_su_of_a_singular_run_takes_the_scale_of_the_last_cycle_as_the_esds_do(
        tmp_path, monkeypatch):
    # full_covariance takes the last cycle's matrix with that cycle's su scale; free_variable_su must do the same.
    # A scale that only free_variable_su asks for (the final structure's, here times 3) must not change the FVAR su
    import sys
    from takanawa import refine
    base = _bond_input()
    _singular_final_matrix(monkeypatch)
    (tmp_path / "plain").mkdir()
    (tmp_path / "scaled").mkdir()
    plain, _ = run(tmp_path / "plain", base, base)
    original = refine.Refinement.su_scale

    def scale(self):
        factor = 3.0 if sys._getframe(1).f_code.co_name == "free_variable_su" else 1.0
        return factor * original(self)
    monkeypatch.setattr(refine.Refinement, "su_scale", scale)
    scaled, _ = run(tmp_path / "scaled", base, base)
    assert _free_variable_su(scaled) == _free_variable_su(plain) > 0


def test_the_bond_tables_take_the_matrix_of_the_last_cycle_too(tmp_path, monkeypatch):
    base = _bond_input()
    ok = tmp_path / "ok"
    ok.mkdir()
    ok_lst, _ = run(ok, base, base)
    (tmp_path / "singular").mkdir()
    _singular_final_matrix(monkeypatch)
    lst, _ = run(tmp_path / "singular", base, base)
    heading = "Bond lengths and angles"
    assert heading in lst and heading in ok_lst
    bonds = lambda text: [line for line in text.split("\n") if "(" in line and ")" in line and "..." not in line]
    assert len(bonds(lst)) == len(bonds(ok_lst)) > 0           # the su of the BOND rows are there, as without the failure
    assert "covariance" not in lst.lower().replace("the normal matrix", "")


def test_a_failure_of_the_matrix_that_is_not_the_factorisation_is_not_hidden(tmp_path, monkeypatch):
    # only scitbx's Cholesky failure takes the last cycle's matrix; another error is the error it is
    _singular_final_matrix(monkeypatch, message="something else broke")
    base = probe.ins_text(ls_cycles=2)
    lst, out = run(tmp_path, base, base)
    assert "RuntimeError: something else broke" in out
    assert job.LAST_CYCLE_COVARIANCE_WARNING not in lst


# ---- the mean and the largest shift/esd of the cycle include OSF, as SHELXL's do ---------------------------------

SHIFT_LINE = re.compile(r"^ Mean shift/esd = *(-?\d+\.\d+)  Maximum = *(-?\d+\.\d+) for (.*?) *(at \d\d:\d\d:\d\d)?$", re.M)


def _check_the_shift_lines_against_the_tables(lst, out):
    """SHELXL's `Mean shift/esd` is the mean of |shift/esd| over the rows of the table (OSF, every free variable,
    BASF, EXTI, SWAT and the atoms' parameters) and its `Maximum` the largest of them, with the name of its row: held
    by 55741 of 55750 MORE 3 tables of SHELXL's past listings (probe_listing_atoms_rules.py)."""
    tables = lac.read_parameter_tables(lst)
    lines = SHIFT_LINE.findall(lst)
    assert len(tables) == len(lines) >= 2
    for rows, (mean, maximum, name, _) in zip(tables, lines):
        shifts = [abs(row[3]) for row in rows]
        assert float(mean) == pytest.approx(sum(shifts) / len(shifts), abs=0.0011)
        best = max(rows, key=lambda row: abs(row[3]))
        assert float(maximum) == pytest.approx(best[3], abs=0.0011)
        assert " ".join(name.split()) == " ".join(best[4].split())
    assert [line[:3] for line in SHIFT_LINE.findall(out)] == [line[:3] for line in lines]


def test_the_mean_and_the_largest_shift_include_osf_and_follow_the_table(tmp_path):
    base, ins = with_more(3, cycles=3)
    lst, out = run(tmp_path, ins, base)
    _check_the_shift_lines_against_the_tables(lst, out)


def test_the_largest_shift_is_named_osf_with_the_blanks_of_shelxls_line(tmp_path):
    # a start whose scale is far off: OSF has the largest shift/esd of the first cycle (SHELXL: `Maximum = 30.396 for
    # OSF` followed by blanks to 65 characters in name.lst, by 12 blanks and the clock in the standard output)
    base = probe.ins_text(ls_cycles=2)
    ins = base.replace("FVAR 1.0 0.6", "FVAR 0.5 0.6").replace("HKLF 4", "MORE 3\nHKLF 4")
    lst, out = run(tmp_path, ins, base)
    first = next(line for line in lst.split("\n") if line.startswith(" Mean shift/esd"))
    assert " for  OSF" in first and first == first.rstrip().ljust(65) and len(first) == 65
    stdout_line = next(line for line in out.split("\n") if line.startswith(" Mean shift/esd"))
    assert re.search(r" for  OSF {12}at \d\d:\d\d:\d\d$", stdout_line), stdout_line
    _check_the_shift_lines_against_the_tables(lst, out)


def test_the_shift_lines_of_the_reduced_parameters_follow_the_applied_step_with_limse_in_force(tmp_path):
    # a partly fixed U (the solver works on reduced parameters), atoms moved from the structure of the data
    # and DAMP 0.7 1.5 (limse 1.5 scales the first cycles): the table's shift/esd, `Maximum` and the OSF row are
    # those of the shifts that were applied
    import sys
    from pathlib import Path
    sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts" / "dev"))
    import compare_eadp_exyz as cases
    ins, hkl = cases.CASES["t_fixed_first"][1]()
    moved = re.sub(r"^([CNO]\d) +(\d) +(\d\.\d+)", lambda m: "%s %s %.5f" % (m.group(1), m.group(2), float(m.group(3)) + 0.004),
                   ins, flags=re.M)
    assert moved != ins
    ins = re.sub(r"^L\.S\. \d+", "L.S. 3", moved, flags=re.M).replace("HKLF 4", "MORE 3\nDAMP 0.7 1.5\nHKLF 4")
    (tmp_path / "t.ins").write_text(ins)
    (tmp_path / "t.hkl").write_text(hkl)
    stream = io.StringIO()
    old = os.getcwd()
    os.chdir(tmp_path)
    try:
        assert job.run("t", threads=1, stream=stream, flags={"t": 1}) == 0
    finally:
        os.chdir(old)
    lst = (tmp_path / "t.lst").read_text()
    assert "could not be made" not in lst
    _check_the_shift_lines_against_the_tables(lst, stream.getvalue())
    # limse 1.5 held the shifts: no atom's row is above it in the first cycle (OSF is not scaled)
    first = lac.read_parameter_tables(lst)[0]
    assert max(abs(row[3]) for row in first if row[4] != "OSF") == pytest.approx(1.5, abs=0.02)


# ---- the parameters that turn and size a group ------------------------------------------------------------------

# A made-up structure of P2(1)/c (10 x 11 x 12 A, beta 100) with the groups that SHELXL names in its table of the
# parameters: AFIX 6 and AFIX 9 (m = 0) groups of four carbon atoms with their own U, a hydroxyl group AFIX 7 and
# one AFIX 8 (m = 0) whose H atoms have their own U.  The data are those of the structure RIGID_TRUE; the start
# RIGID_START has group A turned and moved, group B 2 per cent too large and the H atoms turned.
RIGID_HEAD = """TITL rigid groups
CELL 0.71073 10.0000 11.0000 12.0000 90.000 100.000 90.000
ZERR 4 0.001 0.001 0.001 0 0.01 0
LATT 1
SYMM -X,0.5+Y,0.5-Z
SFAC C H O
DISP $C 0.0033 0.0016 0
DISP $H 0 0 0
DISP $O 0.0106 0.0060 0
UNIT 52 24 8
L.S. 3
WGHT 0.03 0.5
MORE 3
FVAR 1.0
"""
RIGID_TRUE = """AFIX 6
C1 1 0.27958 0.45928 0.54723 11.0 0.04
C2 1 0.41592 0.44590 0.62133 11.0 0.04
C3 1 0.44925 0.55220 0.69951 11.0 0.04
C4 1 0.58558 0.53882 0.77360 11.0 0.04
AFIX 0
AFIX 9
C11 1 0.51887 0.78993 0.45098 11.0 0.045
C12 1 0.46817 0.83362 0.55450 11.0 0.045
C13 1 0.51690 0.75487 0.65544 11.0 0.045
C14 1 0.46620 0.79857 0.75896 11.0 0.045
AFIX 0
C7 1 0.16709 0.88925 0.88353 11.0 0.030 0.034 0.032 0.002 0.004 0.001
O1 3 0.05418 0.85422 0.93490 11.0 0.035 0.040 0.038 0.003 0.006 -0.002
AFIX 7
H1 2 -0.01470 0.88819 0.90248 11.0 0.05
AFIX 0
C8 1 0.77246 0.72874 0.62235 11.0 0.032 0.033 0.031 0.001 0.005 0.002
O2 3 0.81317 0.81230 0.71320 11.0 0.036 0.041 0.037 0.002 0.007 -0.001
AFIX 8
H2 2 0.81485 0.88138 0.68780 11.0 0.055
AFIX 0
"""
RIGID_START = """AFIX 6
C1 1 0.28821 0.44809 0.54667 11.0 0.04
C2 1 0.42288 0.44312 0.62438 11.0 0.04
C3 1 0.44681 0.55316 0.69900 11.0 0.04
C4 1 0.58148 0.54819 0.77670 11.0 0.04
AFIX 0
AFIX 9
C11 1 0.51790 0.79075 0.44790 11.0 0.045
C12 1 0.46619 0.83532 0.55349 11.0 0.045
C13 1 0.51589 0.75500 0.65645 11.0 0.045
C14 1 0.46417 0.79956 0.76204 11.0 0.045
AFIX 0
C7 1 0.16709 0.88925 0.88353 11.0 0.030 0.034 0.032 0.002 0.004 0.001
O1 3 0.05418 0.85422 0.93490 11.0 0.035 0.040 0.038 0.003 0.006 -0.002
AFIX 7
H1 2 -0.01676 0.87281 0.89318 11.0 0.05
AFIX 0
C8 1 0.77246 0.72874 0.62235 11.0 0.032 0.033 0.031 0.001 0.005 0.002
O2 3 0.81317 0.81230 0.71320 11.0 0.036 0.041 0.037 0.002 0.007 -0.001
AFIX 8
H2 2 0.80162 0.88383 0.68892 11.0 0.055
AFIX 0
"""

# SHELXL 2025/1's table of the first cycle of RIGID_START (the number, the name): the parameters of a group stand
# before the rows of its first atom, the torsion ahead of the U of the H
RIGID_NAMES = ["OSF", "rotX C1", "rotY C1", "rotZ C1", "x  C1", "y  C1", "z  C1", "U11 C1", "U11 C2", "U11 C3",
               "U11 C4", "size C11", "rotX C11", "rotY C11", "rotZ C11", "x  C11", "y  C11", "z  C11", "U11 C11",
               "U11 C12", "U11 C13", "U11 C14", "x  C7", "y  C7", "z  C7", "U11 C7", "U22 C7", "U33 C7", "U23 C7",
               "U13 C7", "U12 C7", "x  O1", "y  O1", "z  O1", "U11 O1", "U22 O1", "U33 O1", "U23 O1", "U13 O1",
               "U12 O1", "tors H1", "U11 H1", "x  C8", "y  C8", "z  C8", "U11 C8", "U22 C8", "U33 C8", "U23 C8",
               "U13 C8", "U12 C8", "x  O2", "y  O2", "z  O2", "U11 O2", "U22 O2", "U33 O2", "U23 O2", "U13 O2",
               "U12 O2", "tors H2", "dist H2", "U11 H2"]
RIGID_ESDS = {"rotX C1": 0.00406, "rotY C1": 0.00275, "rotZ C1": 0.00485, "size C11": 0.00172, "rotX C11": 0.00252,
              "rotY C11": 0.00176, "rotZ C11": 0.00668, "tors H1": 0.05695, "tors H2": 0.05704, "dist H2": 0.07196}
# the correlations of the first cycle in SHELXL's table
RIGID_CORRELATIONS = {("rotX C1", "rotZ C1"): 0.846, ("size C11", "z C11"): -0.759, ("rotY C1", "z C1"): 0.522,
                      ("rotY C11", "x C11"): -0.793, ("OSF", "dist H2"): 0.249}


def _rigid_run(tmp_path):
    true = RIGID_HEAD.replace("L.S. 3", "L.S. 2") + RIGID_TRUE + "HKLF 4\nEND\n"
    ins = RIGID_HEAD + RIGID_START + "HKLF 4\nEND\n"
    return run(tmp_path, ins, true)


def test_the_parameters_of_rigid_and_rotating_groups_have_shelxls_names_and_places(tmp_path):
    lst, out = _rigid_run(tmp_path)
    tables = lac.read_parameter_tables(lst)
    assert len(tables) == 3
    for rows in tables:
        assert [(row[0], row[4]) for row in rows] == [(n, name) for n, name in enumerate(RIGID_NAMES, 1)]
    # the esds of the first cycle, which SHELXL and takanawa get from the same start (the units: the angles in
    # radians, the size without a unit, the torsion as the length of the path of the group's first atom)
    first = {row[4]: row for row in tables[0]}
    for name, esd in RIGID_ESDS.items():
        assert first[name][2] == pytest.approx(esd, rel=0.02), name
    assert "orient a rigid group" not in lst and "orient a rigid group" not in out


def test_the_listed_parameters_of_a_constraint_are_dropped_with_it():
    # the registry is keyed weakly, so a constraint that is gone leaves no entry (a plain object stands in for
    # smtbx's constraint here; the rigid groups' entries are read back in the tests above)
    import gc
    from takanawa.shelx import constraints
    gc.collect()
    before = len(constraints._LISTED)

    class Group:
        pass
    group = Group()
    constraints._keep_listed(group, {"size": object()})
    assert constraints.listed_parameters(group) is not None
    del group
    gc.collect()
    assert len(constraints._LISTED) == before


def test_the_correlations_of_the_group_parameters_have_shelxls_signs(tmp_path):
    # the three rotations of a rigid group are listed with the sign of smtbx's reversed: every correlation of
    # rotX, rotY and rotZ with another parameter had the other sign in SHELXL's listings
    lst, _ = _rigid_run(tmp_path)
    ((elements, _),) = lac.read_correlations(lst)[:1]
    found = {frozenset((a.strip(), b.strip())): r for r, a, b in elements}
    for (a, b), r in RIGID_CORRELATIONS.items():
        assert found[frozenset((a.strip(), b.strip()))] == pytest.approx(r, abs=0.03), (a, b)


def test_the_shift_lines_of_a_run_with_groups_follow_the_table_with_the_sign_of_the_rotations(tmp_path):
    lst, out = _rigid_run(tmp_path)
    _check_the_shift_lines_against_the_tables(lst, out)


# the methyl group of the probe with its C-H distance refined (AFIX 138) and its H atoms at 0.96 A: SHELXL's table
# of the first cycle has `tors H3A` ahead of `dist H3A`, with the esds below (the distance is listed relative to itself)
RIDING_DISTANCE_H = """H3A 2 0.63951 0.42965 0.61647 11.0 -1.5
H3B 2 0.62016 0.32411 0.52770 11.0 -1.5
H3C 2 0.64808 0.29690 0.65766 11.0 -1.5
"""


def test_a_riding_group_that_refines_its_distance_has_tors_and_dist_rows(tmp_path):
    base = probe.ins_text(ls_cycles=2)
    old = "".join(line + "\n" for line in base.split("\n") if line.startswith(("H3A ", "H3B ", "H3C ")))
    true = base.replace(old, RIDING_DISTANCE_H)
    ins = true.replace("AFIX 137", "AFIX 138").replace("HKLF 4", "MORE 3\nHKLF 4")
    lst, out = run(tmp_path, ins, true)
    first = lac.read_parameter_tables(lst)[0]
    rows = {row[4]: row for row in first}
    names = [row[4] for row in first]
    assert names.index("dist H3A") == names.index("tors H3A") + 1
    assert rows["tors H3A"][2] == pytest.approx(0.02052, rel=0.02)
    assert rows["dist H3A"][2] == pytest.approx(0.01748, rel=0.02)


def test_the_warnings_under_the_tables_are_set_off_by_a_blank_line_from_the_last_row(tmp_path):
    # the warning of the first column of the esds stood right under the last row of the correlation table (or the
    # `No correlation` line) when no other line came between: a blank line goes before it, as before the other warnings
    base = probe.ins_text(ls_cycles=2)
    for name, ins in (("more1", base), ("more3", base.replace("HKLF 4", "MORE 3\nHKLF 4"))):
        (tmp_path / name).mkdir()
        lst, _ = run(tmp_path / name, ins, base)
        lines = lst.split("\n")
        k = next(i for i, line in enumerate(lines) if "first column of the esds" in line)
        assert lines[k - 1] == "" and lines[k - 2].strip() != "", (name, lines[k - 3:k + 1])
        # and three blank lines after the warnings, before the title of the table of the atoms
        assert lines[k + 1:k + 4] == ["", "", ""] and lines[k + 4].startswith("  probe")


@pytest.mark.parametrize("more, named", [("1.5", "1.5"), ("-3", "-3"), ("4", "4"), ("2.5", None),
                                         ("-2", None), ("3", None), ("2", None)])
def test_a_more_that_is_not_checked_against_shelxl_is_named_once(tmp_path, more, named):
    # the table of the parameters and the correlation matrix are written for these MORE values, but takanawa has
    # not checked them against SHELXL: 1.5, 0.5 and the negative non-integers, -3 and below, and 4 and above;
    # 2.5 is read as 2
    base = probe.ins_text(ls_cycles=2)
    lst, out = run(tmp_path, base.replace("HKLF 4", "MORE %s\nHKLF 4" % more), base)
    text = "the parameter table and the correlation matrix for MORE %s are not verified" % named
    assert lst.count(text) == (1 if named else 0) and out.count(text) == (1 if named else 0), more
    if named:
        assert "shift/esd  parameter" in lst and "TypeError" not in lst


@pytest.mark.parametrize("afix, named", [("134", True), ("138", False)])
def test_the_dist_row_of_an_afix_n_4_group_is_named_once(tmp_path, afix, named):
    # the X-H distance of a riding group with AFIX n = 4 is not verified (only AFIX 138 is); the group of AFIX 138
    # (n = 8) writes the same dist row without the warning
    base = probe.ins_text(ls_cycles=2)
    old = "".join(line + "\n" for line in base.split("\n") if line.startswith(("H3A ", "H3B ", "H3C ")))
    true = base.replace(old, RIDING_DISTANCE_H)
    ins = true.replace("AFIX 137", "AFIX " + afix).replace("HKLF 4", "MORE 3\nHKLF 4")
    lst, out = run(tmp_path, ins, true)
    text = "the dist rows of the riding groups with AFIX n = 4 (the X-H distance refined) are not verified"
    assert "dist H3A" in lst
    assert lst.count(text) == (1 if named else 0) and out.count(text) == (1 if named else 0)


def test_the_atoms_of_an_afix_n_1_group_are_named_once_in_the_table_of_the_atoms(tmp_path):
    base = probe.ins_text(ls_cycles=2)
    c2 = next(line for line in base.split("\n") if line.startswith("C2 "))
    fixed = base.replace(c2, "AFIX 1\n" + c2 + "\nAFIX 0")
    lst, out = run(tmp_path, fixed, base)
    assert lst.count("of an AFIX n = 1 or 2 group and of the placed atoms in the table of the atoms") == 1
    assert out.count("of an AFIX n = 1 or 2 group and of the placed atoms in the table of the atoms") == 1
    lst2, out2 = run(tmp_path, base, base, name="plain")
    assert "AFIX n = 1 or 2 group" not in lst2 and "AFIX n = 1 or 2 group" not in out2
