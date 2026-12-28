"""The tables of the geometry of the listing (step L-6d, docs/findings/listing-geometry.md): the selection and the
order of the torsion angles of CONF, the rows of RTAB, the planes of MPLA, the search and the table of HTAB, the lines
of the .res, and the blank lines (expected lines are the forms of shelxl 2025/1 output on made-up structures)."""

import io
import math

import numpy as np
import pytest

from takanawa import bond_listing, geometry_listing as gl, job
from takanawa.dev import listing_geometry_check as lgc
from takanawa.shelx import build


def structure(atoms, extra="", symm="", cell="20 20 20 90 90 90", latt=-1, sfac="C H O", unit="8 8 8"):
    """The graph of a made-up structure: the atoms as (name, sfac number, x, y, z in angstrom [, part])."""
    edge = float(cell.split()[0])
    lines = ["TITL geometry", "CELL .71073 " + cell, "LATT %d" % latt, symm, "SFAC " + sfac, "UNIT " + unit, "FVAR 1", extra]
    for atom in atoms:
        name, sfac_number, x, y, z = atom[:5]
        part = atom[5] if len(atom) > 5 else 0
        if part:
            lines.append("PART %d" % part)
        lines.append("%s %d %.6f %.6f %.6f 11 .03" % (name, sfac_number, x / edge, y / edge, z / edge))
        if part:
            lines.append("PART 0")
    lines += ["HKLF 4", "END"]
    return build.build("\n".join(line for line in lines if line is not None)).bond_table()


def conf_names(graph, max_bond=gl.CONF_BOND):
    operators = bond_listing.Operators(graph.ins)
    return [" - ".join(operators.name(r) for r in refs) for refs in gl.conf_torsions(graph, max_bond)]


ZIGZAG = [("C1", 1, 0.0, 0.0, 0.0), ("C2", 1, 1.26, 0.73, 0.0), ("C3", 1, 2.52, 0.0, 0.0),
          ("C4", 1, 3.78, 0.73, 0.0)]


# ---- the selection and the order of CONF --------------------------------------------------------------

def test_conf_lists_a_torsion_angle_about_a_bond_to_an_earlier_atom():
    assert conf_names(structure(ZIGZAG)) == ["C1 - C2 - C3 - C4"]


def test_conf_takes_the_atoms_d_before_a_and_each_in_the_order_of_the_connectivity_table():
    # C5 hangs on C2 and is nearer to it than C1 is: A is C5 first; the torsion about C2-C3 for each of C5 and C1
    atoms = ZIGZAG + [("C5", 1, 1.26, 0.73, 1.40)]
    assert conf_names(structure(atoms)) == ["C5 - C2 - C3 - C4", "C1 - C2 - C3 - C4"]


def test_conf_goes_by_the_later_atom_of_the_bond_not_by_the_earlier_one():
    # the bond C2-C3 is listed under C3: its rows come before those of the bond C3-C4 (under C4), whatever the
    # distances of the other bonds
    atoms = [("C1", 1, 0.0, 0.0, 0.0), ("C2", 1, 1.26, 0.73, 0.0), ("C3", 1, 2.52, 0.0, 0.0),
             ("C4", 1, 3.78, 0.73, 0.0), ("C5", 1, 5.04, 0.0, 0.0)]
    assert conf_names(structure(atoms)) == ["C1 - C2 - C3 - C4", "C2 - C3 - C4 - C5"]


def test_conf_leaves_out_a_torsion_angle_when_one_of_the_angles_is_nearly_straight():
    atoms = [("C1", 1, 0.0, 0.0, 0.0), ("C2", 1, 1.4, 0.0, 0.0), ("C3", 1, 2.8, 0.0, 0.0),
             ("C4", 1, 3.5, 1.2, 0.0)]
    assert conf_names(structure(atoms)) == []
    bent = [("C1", 1, 0.0, 0.0, 0.0), ("C2", 1, 1.4, 0.0, 0.0), ("C3", 1, 2.8, 0.5, 0.0), ("C4", 1, 3.5, 1.7, 0.0)]
    assert conf_names(structure(bent)) == ["C1 - C2 - C3 - C4"]


def test_the_limit_of_the_straight_angle_is_between_165_and_170_degrees():
    # the largest angle SHELXL listed was 165.2 degrees, the smallest one it left out 170.3
    assert 165.2 < gl.LINEAR_ANGLE < 170.3


def test_conf_leaves_out_a_torsion_angle_with_one_atom_as_a_and_d():
    # a three-membered ring: the atom bonded to both ends of the bond is A and D at once
    ring = [("C1", 1, 0.0, 0.0, 0.0), ("C2", 1, 1.5, 0.0, 0.0), ("C3", 1, 0.75, 1.3, 0.0)]
    assert conf_names(structure(ring)) == []


def test_conf_goes_only_about_bonds_shorter_than_1_9_angstrom_and_the_number_after_conf_is_the_limit():
    atoms = [("C1", 1, 0.0, 0.0, 0.0), ("C2", 1, 1.4, 0.8, 0.0), ("C3", 1, 3.3, 0.8, 0.0),
             ("C4", 1, 4.7, 0.0, 0.0)]
    graph = structure(atoms)
    assert conf_names(graph) == []
    assert conf_names(graph, 2.0) == ["C1 - C2 - C3 - C4"]


def test_conf_leaves_out_the_atoms_of_two_parts_in_one_torsion_angle():
    atoms = [("C1", 1, 0.0, 0.0, 0.0, 1), ("C2", 1, 1.26, 0.73, 0.0), ("C3", 1, 2.52, 0.0, 0.0),
             ("C4", 1, 3.78, 0.73, 0.0, 2)]
    assert conf_names(structure(atoms)) == []
    same = [("C1", 1, 0.0, 0.0, 0.0, 1), ("C2", 1, 1.26, 0.73, 0.0), ("C3", 1, 2.52, 0.0, 0.0),
            ("C4", 1, 3.78, 0.73, 0.0, 1)]
    assert conf_names(structure(same)) == ["C1^a - C2 - C3 - C4^a"]


def test_conf_goes_about_bonds_of_the_asymmetric_unit_only():
    # C1 is bonded to its own image: no bond is a central one, and the atoms A and D may be images
    atoms = [("C1", 1, 0.0, 0.0, 0.0), ("C2", 1, 1.3, 0.8, 0.0), ("C3", 1, 2.6, 0.0, 0.0)]
    graph = structure(atoms, latt=1)
    assert all(not any(r.operation != "x,y,z" for r in refs[1:3]) for refs in gl.conf_torsions(graph))


def test_hydrogen_atoms_are_not_in_the_torsion_angles_of_conf():
    atoms = ZIGZAG + [("H1", 2, 0.0, -0.9, 0.0)]
    assert conf_names(structure(atoms)) == ["C1 - C2 - C3 - C4"]


# ---- the rows --------------------------------------------------------------------------------------

def test_the_rows_of_conf_and_of_rtab_with_and_without_su():
    assert gl.angle_row(-47.74, 0.22, "O8 - S1 - O6 - C12") == "   -47.74 ( 0.22)  O8 - S1 - O6 - C12"
    assert gl.angle_row(179.27, None, "O7 - S1 - O6 - C12") == "   179.27  O7 - S1 - O6 - C12"
    assert gl.angle_row(178.62, 0.17, "C2 - C1 - C12 - O6", " ") == "   178.62 ( 0.17)  C2 - C1 - C12 - O6 "
    assert gl.distance_row(3.5977, 0.0006, "Br1 - Br6_$5", " ") == "    3.5977 (0.0006)  Br1 - Br6_$5 "
    assert gl.distance_row(3.5977, None, "Br1 - Br6_$5", " ") == "    3.5977  Br1 - Br6_$5 "


def test_the_headings_of_the_tables_of_rtab():
    assert gl.RTAB_HEADINGS == {"DIST": " Distance DIST  ", "CONT": " Distance CONT  ", "ANGL": " Angle ANGL  ",
                                "TORS": " Dihedral angle TORS  "}


def test_a_su_in_the_style_of_a_cif():
    assert gl.cif_number(3.3674, 0.0016, 3) == "3.3674(16)"       # a su that begins with 1 has two digits
    assert gl.cif_number(3.755, 0.0046, 3) == "3.755(5)"
    assert gl.cif_number(164.3, 4.2, 1) == "164(4)"
    assert gl.cif_number(0.875, 0.0143, 2) == "0.875(14)"
    assert gl.cif_number(0.873, 0.0199, 2) == "0.87(2)"           # 19.9 is 2 of the digit before
    assert gl.cif_number(2.0, 0.0099, 2) == "2.00(1)"
    assert gl.cif_number(2.8, None, 2) == "2.80"


# ---- the tables of RTAB, CONF with names and HTAB as the instructions ----------------------------------------

def read(text):
    return build.build(text).ins


def test_rtab_makes_a_table_for_each_code_in_the_order_the_codes_first_appear():
    ins = structure(ZIGZAG, extra="RTAB DIST C1 C2\nRTAB ANGL C1 C2 C3\nRTAB DIST C2 C3\nRTAB TORS C1 C2 C3 C4").ins
    names = gl.Names(ins)
    tables = gl.read_rtab(ins, names, {})
    assert list(tables) == ["DIST", "ANGL", "TORS"]
    assert [len(rows) for rows in tables.values()] == [2, 1, 1]


def test_an_rtab_with_the_wrong_number_of_atoms_or_an_unknown_code_is_named_and_not_written():
    ins = structure(ZIGZAG, extra="RTAB DIST C1\nRTAB ANGL C1 C2 C3\nRTAB XXXX C1 C2").ins
    notes = {}
    tables = gl.read_rtab(ins, gl.Names(ins), notes)
    assert list(tables) == ["ANGL"]
    assert len(notes["code or number of atoms not verified, not written"]) == 2


def test_conf_with_a_number_is_the_limit_and_with_four_names_one_torsion_angle():
    ins = structure(ZIGZAG, extra="CONF 2.45").ins
    assert gl.read_conf(ins, gl.Names(ins), {})[0] == 2.45
    ins = structure(ZIGZAG, extra="CONF").ins
    assert gl.read_conf(ins, gl.Names(ins), {})[0] == gl.CONF_BOND
    ins = structure(ZIGZAG, extra="CONF C4 C3 C2 C1").ins
    limit, explicit, listed = gl.read_conf(ins, gl.Names(ins), {})
    assert not listed and [r.index for r in explicit[0]] == [3, 2, 1, 0]


def test_an_unknown_form_of_conf_is_named():
    ins = structure(ZIGZAG, extra="CONF C1 C2").ins
    notes = {}
    assert gl.read_conf(ins, gl.Names(ins), notes)[1:] == ([], False)
    assert "form not verified, not written" in notes


def test_htab_without_names_is_the_search_and_with_two_names_a_specified_bond():
    ins = structure(ZIGZAG, extra="HTAB\nHTAB C1 C2\nHTAB 2.0").ins
    search, named, odd = gl.htab_requests(ins)
    assert search and len(named) == 1 and odd == []
    ins = structure(ZIGZAG, extra="HTAB 2.5").ins
    assert gl.htab_requests(ins)[2] == ["HTAB 2.5"]


# ---- MPLA -------------------------------------------------------------------------------------------

def measure_of(graph):
    return gl.Measure(graph, bond_listing.Operators(graph.ins), None, False)


PLANE_ATOMS = [("C1", 1, 1.0, 1.0, 6.0), ("C2", 1, 3.0, 1.0, 6.0), ("C3", 1, 3.0, 3.0, 6.0), ("C4", 1, 1.0, 3.0, 6.0),
               ("C5", 1, 2.0, 2.0, 7.0)]


def test_the_plane_of_atoms_at_one_height_in_crystal_coordinates_without_su():
    graph = structure(PLANE_ATOMS, extra="MPLA 4 C1 C2 C3 C4 C5")
    planes = gl.read_mpla(graph.ins, gl.Names(graph.ins), {})
    lines = gl.mpla_lines(measure_of(graph), planes)
    assert lines[:3] == [gl.MPLA_HEADING, gl.MPLA_NOTE, ""]
    # the unit normal is along z: r = 20 (the edge), s = the height 6
    assert lines[3] == "  0.0000 x +  0.0000 y +  20.0000 z =  6.0000 "
    assert lines[5:10] == [" *  0.0000  C1", " *  0.0000  C2", " *  0.0000  C3", " *  0.0000  C4",
                           "    1.0000  C5"]
    assert lines[11] == " Rms deviation of fitted atoms =   0.0000"
    assert lines[4] == "" and lines[10] == ""


def test_the_sign_of_the_normal_makes_the_distance_from_the_origin_positive():
    atoms = [("C1", 1, 1.0, 1.0, 6.0), ("C2", 1, 3.0, 5.0, 6.0), ("C3", 1, 3.0, 1.0, 8.0), ("C4", 1, 1.0, 5.0, 8.0)]
    graph = structure(atoms, extra="MPLA C1 C2 C3 C4")
    lines = gl.mpla_lines(measure_of(graph), gl.read_mpla(graph.ins, gl.Names(graph.ins), {}))
    equation = lines[3]
    assert equation.endswith(" ") and "=  " in equation
    assert float(equation.split("=")[1]) > 0
    # a negative first coefficient has the minus sign and a blank before the digits, a positive one two blanks
    assert equation.startswith(" - ") or equation.startswith("  ")


def test_the_second_plane_has_the_angle_to_the_first_one_and_two_blank_lines_before_it():
    atoms = PLANE_ATOMS + [("C6", 1, 1.0, 7.0, 1.0), ("C7", 1, 3.0, 7.0, 1.0), ("C8", 1, 3.0, 7.0, 5.0),
                           ("C9", 1, 1.0, 7.0, 5.0)]
    graph = structure(atoms, extra="MPLA C1 C2 C3 C4\nMPLA C6 C7 C8 C9")
    lines = gl.mpla_lines(measure_of(graph), gl.read_mpla(graph.ins, gl.Names(graph.ins), {}))
    angle = [i for i, line in enumerate(lines) if line.startswith(" Angle to previous plane")]
    assert len(angle) == 1
    assert lines[angle[0]] == " Angle to previous plane = 90.00"
    assert lines[angle[0] - 1] == "" and lines[angle[0] - 2].endswith(" ") and lines[angle[0] - 3] == ""
    assert lines[angle[0] - 4] == "" and lines[angle[0] - 5].startswith(" Rms deviation")


def test_a_plane_of_one_atom_is_written_as_nan_and_one_of_two_is_named():
    graph = structure(PLANE_ATOMS, extra="MPLA C1\nMPLA C1 C2")
    notes = {}
    planes = gl.read_mpla(graph.ins, gl.Names(graph.ins), notes)
    assert len(planes) == 1 and "fewer than three atoms define the plane, not written" in notes
    lines = gl.mpla_lines(measure_of(graph), planes)
    assert lines[3:] == [" - NaN x -  NaN y -  NaN z =  NaN ", "", " *     NaN  C1", "",
                         " Rms deviation of fitted atoms =      NaN"]


def test_a_range_of_atom_names_in_mpla_is_expanded_without_the_hydrogen_atoms():
    atoms = PLANE_ATOMS + [("H3", 2, 3.0, 3.0, 6.9)]
    graph = structure(atoms, extra="MPLA C1 > C5")
    planes = gl.read_mpla(graph.ins, gl.Names(graph.ins), {})
    assert [r.index for r in planes[0].refs] == [0, 1, 2, 3, 4]


def test_the_plane_is_the_unweighted_least_squares_plane():
    points = np.array([[0, 0, 0.1], [1, 0, -0.1], [1, 1, 0.1], [0, 1, -0.1]], float) + [0, 0, 5]
    normal, distance = gl.fit_plane(points)
    assert abs(abs(normal[2]) - 1) < 0.02 and abs(distance - 5) < 0.1 and distance > 0
    # the same plane the other way up: the distance stays positive and the normal turns
    normal2, distance2 = gl.fit_plane(points * [1, 1, -1])
    assert abs(distance2 - 5) < 0.1 and normal2[2] < 0 < normal[2]


# ---- HTAB ------------------------------------------------------------------------------------------

WATER = [("O1", 3, 5.0, 5.0, 5.0), ("H1", 2, 5.96, 5.0, 5.0), ("O2", 3, 7.8, 5.2, 5.0)]


def test_the_search_finds_a_hydrogen_bond_and_the_table_has_the_columns_of_shelxl():
    graph = structure(WATER, extra="HTAB", sfac="C H O", unit="8 8 8")
    bonds, near = gl.find_hydrogen_bonds(graph)
    assert len(bonds) == 1 and bonds[0].acceptor.operation == "x,y,z"
    lines = gl.htab_table_lines(bond_listing.Operators(graph.ins), bonds)
    assert lines[:4] == [gl.HTAB_HEADING, gl.HTAB_NOTE, "", gl.HTAB_COLUMNS]
    assert lines[4] == " O1-H1                   0.960    1.851   173.80    2.807    O2 "
    assert len(lines) == 5


def test_a_contact_that_fails_the_angle_or_the_reach_or_the_element_is_not_a_hydrogen_bond():
    angle = [("O1", 3, 5.0, 5.0, 5.0), ("H1", 2, 5.96, 5.0, 5.0), ("O2", 3, 5.6, 6.4, 5.0)]
    assert gl.find_hydrogen_bonds(structure(angle))[0] == []
    far = [("O1", 3, 5.0, 5.0, 5.0), ("H1", 2, 5.96, 5.0, 5.0), ("O2", 3, 8.9, 5.0, 5.0)]
    assert gl.find_hydrogen_bonds(structure(far))[0] == []
    carbon = [("O1", 3, 5.0, 5.0, 5.0), ("H1", 2, 5.96, 5.0, 5.0), ("C1", 1, 7.8, 5.2, 5.0)]
    assert gl.find_hydrogen_bonds(structure(carbon))[0] == []


def test_the_reach_of_the_search_uses_the_radii_that_shelxl_prints_for_the_acceptors():
    # H...F = 2.60 A: inside r(F) + 2.0 = 2.64 (SHELXL's 0.64), outside it with the radius 0.57 of cctbx
    inside = [("O1", 3, 5.0, 5.0, 5.0), ("H1", 2, 5.96, 5.0, 5.0), ("F1", 4, 8.56, 5.1, 5.0)]
    graph = structure(inside, sfac="C H O F", unit="8 8 8 8")
    assert len(gl.find_hydrogen_bonds(graph)[0]) == 1
    outside = [("O1", 3, 5.0, 5.0, 5.0), ("H1", 2, 5.96, 5.0, 5.0), ("F1", 4, 8.62, 5.1, 5.0)]
    bonds, near = gl.find_hydrogen_bonds(structure(outside, sfac="C H O F", unit="8 8 8 8"))
    assert bonds == [] and near == []


def test_a_hydrogen_bond_to_a_symmetry_equivalent_has_the_operation_in_the_row_and_an_eqiv_in_the_res():
    atoms = [("O1", 3, 12.0, 10.0, 10.0), ("H1", 2, 12.96, 10.0, 10.0), ("O2", 3, 5.2, 10.0, 10.0)]
    graph = structure(atoms, latt=1)
    bonds, near = gl.find_hydrogen_bonds(graph)
    assert len(bonds) == 1
    row = gl.htab_table_lines(bond_listing.Operators(graph.ins), bonds)[4]
    assert row.endswith("O2 [ -x+1, -y+1, -z+1 ]")
    assert gl.res_htab_lines(graph, bonds, gl.Names(graph.ins)) == [
        "", gl.RES_HTAB_REM, "EQIV $1 -x+1, -y+1, -z+1", "HTAB O1 O2_$1"]


def test_an_acceptor_on_a_special_position_is_named_because_its_operation_is_not_known():
    # O2 on the two-fold axis along b: its site has two operations, SHELXL's choice of the one it writes is not known
    atoms = [("O1", 3, 3.0, 8.0, 0.8), ("H1", 2, 2.2, 8.0, 0.4), ("O2", 3, 0.0, 8.0, 0.0)]
    graph = structure(atoms, symm="SYMM -x, y, -z", latt=-1)
    bonds, near = gl.find_hydrogen_bonds(graph)
    assert len(bonds) >= 1
    notes = gl.htab_notes(bond_listing.Operators(graph.ins), near, [], graph, bonds)
    assert any("special position" in reason for reason in notes), (notes, bonds)


def test_the_res_reuses_the_eqiv_of_the_ins_and_numbers_a_new_one_after_it():
    atoms = [("O1", 3, 12.0, 10.0, 10.0), ("H1", 2, 12.96, 10.0, 10.0), ("O2", 3, 5.2, 10.0, 10.0)]
    graph = structure(atoms, extra="EQIV $1 -x+1, -y+1, -z+1\nEQIV $2 x, y, z+1", latt=1)
    bonds, near = gl.find_hydrogen_bonds(graph)
    assert gl.res_htab_lines(graph, bonds, gl.Names(graph.ins)) == ["", gl.RES_HTAB_REM, "HTAB O1 O2_$1"]
    graph = structure(atoms, extra="EQIV $1 x, y, z+1", latt=1)
    assert gl.res_htab_lines(graph, bonds, gl.Names(graph.ins))[2] == "EQIV $2 -x+1, -y+1, -z+1"


def test_a_specified_bond_takes_the_hydrogen_atom_nearest_to_the_acceptor():
    atoms = [("O1", 3, 5.0, 5.0, 5.0), ("H1", 2, 5.96, 5.0, 5.0), ("H2", 2, 4.5, 5.8, 5.0), ("O2", 3, 7.8, 5.2, 5.0)]
    graph = structure(atoms, extra="HTAB O1 O2")
    measure = measure_of(graph)
    record = gl.instructions(graph.ins, "HTAB")[0]
    row, message = gl.specified_row(measure, graph, graph.ins, record, gl.Names(graph.ins), {},
                                    gl.hydrogen_donors(graph))
    assert message is None
    cells = row.split()
    assert cells[-1] == "O1-H1...O2" and cells[0] == "0.96" and cells[1] == "1.85" and cells[2].startswith("2.8")


def test_a_donor_without_a_hydrogen_atom_gives_the_warning_line_of_shelxl():
    atoms = [("O1", 3, 5.0, 5.0, 5.0), ("O2", 3, 7.8, 5.2, 5.0)]
    graph = structure(atoms, extra="HTAB O1 O2")
    measure = measure_of(graph)
    row, message = gl.specified_row(measure, graph, graph.ins, gl.instructions(graph.ins, "HTAB")[0],
                                    gl.Names(graph.ins), {}, gl.hydrogen_donors(graph))
    # without a su (here: no cycle) the distance has 3 decimals, as in SHELXL's CGLS runs of step L-6r
    assert row is None and message == " ** No suitable H-bond found for O1...O2 = 2.807 A **"


# ---- the blank lines ----------------------------------------------------------------------------------

def test_the_listing_adds_the_extra_blank_line_to_the_gap_of_the_next_heading(tmp_path):
    out = job.Listing(tmp_path / "t.lst", stream=io.StringIO())
    out.lst_only(" first")
    out.gap(2)
    out.lst_only(" heading")
    out.extra_blank()
    out.lst_only(" row")
    out.extra_blank()          # a table that ends with a blank line of its own
    out.gap(2)
    out.lst_only(" next")
    out.close()
    assert (tmp_path / "t.lst").read_text().split("\n") == [" first", "", "", " heading", "", " row", "", "", "", " next", ""]


# ---- the su of the torsion angles and the planes (the second review of L-6d) ------------------------

class _Block:
    def __init__(self, block):
        self.block = block

    def matrix_packed_u_as_symmetric(self):
        return self

    def as_numpy_array(self):
        return self.block


class _Covariance:
    """A stand-in for the covariance of the sites of the atoms of `indices`: the same block for any atoms."""

    def __init__(self, block):
        self.block = block

    def sites_covariance(self, indices):
        return _Block(self.block)

    def refined(self, indices):
        return True

    def variants(self):
        return (self,)


def correlated_block(n, seed, scale=1e-3):
    """A positive definite covariance of n sites (3n x 3n) with correlations between all of them."""
    rng = np.random.default_rng(seed)
    a = rng.normal(size=(3 * n, 3 * n)) * scale
    return a @ a.T + 1e-6 * scale * np.eye(3 * n)


def torsion_gradient(x):
    """The gradient of the torsion angle A-B-C-D (radians per angstrom, the sign of cctbx's dihedral) of four points,
    by the formulas of Blondel and Karplus (1996), checked against the numerical gradient of the angle."""
    r1, r2, r3, r4 = x
    F, G, H = r1 - r2, r2 - r3, r4 - r3
    A, B = np.cross(F, G), np.cross(H, G)
    fg, hg = (F @ G) / (G @ G), (H @ G) / (G @ G)
    ga = -np.linalg.norm(G) * A / (A @ A)
    gd = np.linalg.norm(G) * B / (B @ B)
    return np.array([ga, -(1 + fg) * ga - hg * gd, fg * ga + (hg - 1) * gd, gd])


TORSION_ATOMS = [("C1", 1, 2.0, 1.0, 1.0), ("C2", 1, 3.2, 1.8, 1.5), ("C3", 1, 4.1, 1.1, 2.9),
                 ("C4", 1, 5.3, 2.2, 3.1)]


def test_the_torsion_su_by_numerical_propagation_agrees_with_blondel_karplus_for_correlated_atoms():
    graph = structure(TORSION_ATOMS, extra="", latt=1)
    measure = measure_of(graph)
    measure.source = _Covariance(correlated_block(4, seed=3))
    refs = [gl.AtomRef(i) for i in range(4)]
    x0 = np.array([c for r in refs for c in measure.cartesian(r)])
    g = torsion_gradient(x0.reshape(4, 3)).reshape(12)
    expected = (180 / math.pi) ** 2 * g @ measure.source.block @ g
    assert measure._torsion_variance(refs) == pytest.approx(expected, rel=1e-6)


def test_the_torsion_su_of_symmetry_equivalents_is_that_of_the_atoms_turned_by_the_operation():
    # the 2-fold axis along z (-x, -y, z) in a cubic cell: a rotation, so the torsion angle and its su do not change
    graph = structure(TORSION_ATOMS, extra="", symm="SYMM -X, -Y, Z", latt=1)
    measure = measure_of(graph)
    measure.source = _Covariance(correlated_block(4, seed=4))
    own = [gl.AtomRef(i) for i in range(4)]
    turned = [gl.AtomRef(i, "-x,-y,z") for i in range(4)]
    assert measure._torsion_variance(turned) == pytest.approx(measure._torsion_variance(own), rel=1e-6)


PLANE_SYMMETRY_ATOMS = [("C1", 1, 3.0, 4.0, 6.0), ("C2", 1, 7.0, 2.0, 8.0), ("C3", 1, 10.0, 9.0, 7.0),
                        ("C4", 1, 5.0, 11.0, 9.0)]


@pytest.mark.parametrize("cell_su", [None, (0.02, 0.02, 0.02, 0, 0, 0)])
def test_the_su_of_a_plane_of_symmetry_equivalents_is_that_of_the_atoms_turned_by_the_operation(cell_su):
    graph = structure(PLANE_SYMMETRY_ATOMS, extra="", symm="SYMM -X, -Y, Z", latt=1)
    graph.ins.cell_su = cell_su
    measure = measure_of(graph)
    measure.source = _Covariance(correlated_block(4, seed=5))
    M = np.array(measure.uc.orthogonalization_matrix()).reshape(3, 3)
    own = [gl.AtomRef(i) for i in range(4)]
    turned = [gl.AtomRef(i, "-x,-y,z") for i in range(4)]
    x_own = np.array([c for r in own for c in measure.cartesian(r)])
    x_turned = np.array([c for r in turned for c in measure.cartesian(r)])
    plane_own, dev_own, _ = gl._plane_su(measure, own, 4, x_own, M)
    plane_turned, dev_turned, _ = gl._plane_su(measure, turned, 4, x_turned, M)
    assert plane_turned == pytest.approx(plane_own, rel=1e-6) and dev_turned == pytest.approx(dev_own, rel=1e-6)


def test_a_torsion_angle_of_0_or_180_with_an_atom_on_a_special_position_is_named():
    graph = structure([("C1", 1, 0.0, 5.0, 0.0), ("C2", 1, 6.5, 2.0, 4.0), ("C3", 1, 8.0, 1.0, 5.5),
                       ("C4", 1, 9.5, 2.5, 4.0), ("C5", 1, 7.0, 6.0, 9.0)], symm="SYMM -X, Y, -Z", latt=1)
    special = [gl.AtomRef(i) for i in (0, 1, 2, 3)]      # C1 is on the 2-fold axis (0, y, 0)
    general = [gl.AtomRef(i) for i in (1, 2, 3, 4)]
    assert gl.fixed_by_symmetry(graph, special, 180.0) and gl.fixed_by_symmetry(graph, special, -179.999)
    assert gl.fixed_by_symmetry(graph, special, 0.001)
    assert not gl.fixed_by_symmetry(graph, special, 179.99)       # 0.01 away from 180: not fixed
    assert not gl.fixed_by_symmetry(graph, special, 90.0)
    assert not gl.fixed_by_symmetry(graph, general, 180.0)        # no atom on a special position


RESIDUES = """TITL residues
CELL .71073 20 20 20 90 90 90
LATT 1
SFAC C H O
UNIT 8 8 8
FVAR 1
RESI 1 PH
C1 1 0.15 0.20 0.30 11 .03
C2 1 0.35 0.25 0.30 11 .03
C3 1 0.40 0.45 0.35 11 .03
C4 1 0.20 0.50 0.30 11 .03
O1 3 0.60 0.30 0.30 11 .03
O2 3 0.45 0.10 0.50 11 .03
RESI 2 PH
C1 1 0.55 0.10 0.60 11 .03
C2 1 0.75 0.15 0.60 11 .03
C3 1 0.80 0.35 0.65 11 .03
C4 1 0.60 0.40 0.60 11 .03
O1 3 0.90 0.20 0.60 11 .03
O2 3 0.75 0.00 0.80 11 .03
RESI 3 LIG
C5 1 0.10 0.70 0.10 11 .03
HKLF 4
END
"""


def residue_graph(extra):
    return build.build(RESIDUES.replace("HKLF 4", extra + "\nHKLF 4")).bond_table()


def test_mpla_with_a_residue_suffix_gives_a_plane_for_each_residue_and_names_it_once():
    graph = residue_graph("MPLA_PH C1 C2 C3 C4")
    notes = {}
    planes = gl.read_mpla(graph.ins, gl.Names(graph.ins), notes)
    assert [[r.index for r in plane.refs] for plane in planes] == [[0, 1, 2, 3], [6, 7, 8, 9]]
    assert list(notes) == ["residue suffix: one plane for each residue, the form not verified"]
    assert notes[list(notes)[0]] == ["MPLA_PH C1 C2 C3 C4"]


def test_mpla_without_a_suffix_is_one_plane_in_the_residue_in_force_and_is_not_named():
    graph = residue_graph("RESI 2 PH\nMPLA C1 C2 C3 C4")
    notes = {}
    planes = gl.read_mpla(graph.ins, gl.Names(graph.ins), notes)
    assert [[r.index for r in plane.refs] for plane in planes] == [[6, 7, 8, 9]] and notes == {}


def test_htab_with_a_class_without_residue_is_named():
    graph = residue_graph("HTAB_XY O1 O2")
    notes = {}
    assert gl.specified_row(measure_of(graph), graph, graph.ins, gl.instructions(graph.ins, "HTAB")[0],
                            gl.Names(graph.ins), notes, gl.hydrogen_donors(graph)) == (None, None)
    assert notes == {"residue not found, no row written": ["HTAB_XY O1 O2"]}


def specified_line(text, command="HTAB_PH O1 O2"):
    """(the row, the message, the notes) of the HTAB line of the .ins `text`."""
    graph = build.build(text.replace("HKLF 4", command + "\nHKLF 4")).bond_table()
    notes = {}
    row, message = gl.specified_row(measure_of(graph), graph, graph.ins, gl.instructions(graph.ins, "HTAB")[0],
                                    gl.Names(graph.ins), notes, gl.hydrogen_donors(graph))
    return row, message, notes, graph


def distance(graph, i, j):
    uc = graph.structure.unit_cell()
    return uc.distance(graph.sites[i], graph.sites[j])


def test_htab_of_a_class_with_the_atoms_in_several_residues_gives_no_row_but_one_line_and_a_warning():
    row, message, notes, graph = specified_line(RESIDUES)
    # the names of the first residue, the distance from D to A of the second (no residue has an H atom); the atoms of
    # residue 1 are 0 to 5, those of residue 2 are 6 to 11
    assert row is None and message == " ** No suitable H-bond found for O1_1...O2_1 = %.3f A **" % distance(graph, 10, 11)
    (reason, rows), = notes.items()
    assert reason.startswith("several residues have both atoms: no row is written") and rows == ["HTAB_PH O1 O2 (line 23)"]


def with_hydrogen(text, *residues):
    """RESIDUES with an H atom next to O1 of the residues `residues`."""
    at = {1: "O1 3 0.60 0.30 0.30 11 .03\n", 2: "O1 3 0.90 0.20 0.60 11 .03\n"}
    near = {1: "H1 2 0.565 0.265 0.33 11 .04\n", 2: "H1 2 0.865 0.165 0.63 11 .04\n"}
    for residue in residues:
        text = text.replace(at[residue], at[residue] + near[residue])
    return text


@pytest.mark.parametrize("residues,hydrogen", [((1, 2), 2), ((1,), 1), ((2,), 2)])
def test_htab_line_of_several_residues_is_from_the_last_hydrogen_atom_to_the_last_acceptor(residues, hydrogen):
    row, message, notes, graph = specified_line(with_hydrogen(RESIDUES, *residues))
    atoms = [(a.name, a.residue_number) for a in graph.ins.atoms]
    value = distance(graph, atoms.index(("H1", hydrogen)), atoms.index(("O2", 2)))
    assert row is None and message == " ** No suitable H-bond found for O1_1...O2_1 = %.3f A **" % value


@pytest.mark.parametrize("lacking,residue", [("O1 3 0.90", 1), ("O2 3 0.45", 2)])
def test_htab_of_a_class_with_the_atoms_in_one_residue_is_the_line_of_that_residue(lacking, residue):
    # without O1 of residue 2 or O2 of residue 1 the other residue alone has both; its H atom is far from its O2, so
    # SHELXL's line for one residue (the distance from D to A) is what is written
    text = "".join(line for line in with_hydrogen(RESIDUES, 1, 2).splitlines(True) if not line.startswith(lacking))
    row, message, notes, graph = specified_line(text)
    atoms = [(a.name, a.residue_number) for a in graph.ins.atoms]
    value = distance(graph, atoms.index(("O1", residue)), atoms.index(("O2", residue)))
    assert row is None and message == " ** No suitable H-bond found for O1_%d...O2_%d = %.3f A **" % (
        residue, residue, value)
    assert not any(reason.startswith("several residues") for reason in notes)


def test_a_new_eqiv_of_res_takes_the_lowest_number_the_ins_does_not_use():
    # SHELXL filled the gap of an .ins with EQIV $1 and $3: the new operations of its .res were $2 and $4 (step L-6r)
    atoms = [("O1", 3, 12.0, 10.0, 10.0), ("H1", 2, 12.96, 10.0, 10.0), ("O2", 3, 5.2, 10.0, 10.0)]
    graph = structure(atoms, extra="EQIV $1 x, y, z+1\nEQIV $3 x, y, z+2", latt=1)
    bonds, near = gl.find_hydrogen_bonds(graph)
    assert gl.res_htab_lines(graph, bonds, gl.Names(graph.ins))[2] == "EQIV $2 -x+1, -y+1, -z+1"
    graph = structure(atoms, extra="EQIV $2 x, y, z+1\nEQIV $3 x, y, z+2", latt=1)
    assert gl.res_htab_lines(graph, bonds, gl.Names(graph.ins))[2] == "EQIV $1 -x+1, -y+1, -z+1"
    graph = structure(atoms, extra="EQIV $1 x, y, z+1\nEQIV $2 x, y, z+2", latt=1)
    assert gl.res_htab_lines(graph, bonds, gl.Names(graph.ins))[2] == "EQIV $3 -x+1, -y+1, -z+1"


def test_a_hydrogen_atom_without_a_parent_is_left_out_and_named_once():
    atoms = [("O1", 3, 5.0, 5.0, 5.0), ("H1", 2, 5.96, 5.0, 5.0), ("H9", 2, 15.0, 15.0, 15.0)]
    graph = structure(atoms, extra="")
    notes = {}
    donors = gl.hydrogen_donors(graph, notes)
    assert donors == {1: 0}
    assert list(notes.values()) == [["H9"]]


def test_the_blank_lines_in_front_of_a_heading_are_compared_and_a_warning_line_does_not_count():
    listing = "row\n\n\n ** Warning: x **\n\n Selected torsion angles\n\n   1.00  A - B - C - D\n"
    assert lgc.blanks_before(listing) == {"conf": 3}
    shelxl = "row\n\n\n Selected torsion angles\n\n   1.00  A - B - C - D\n"
    takanawa = "row\n\n\n\n Selected torsion angles\n\n   1.00  A - B - C - D\n"
    assert [d for d in lgc.differences(shelxl, takanawa)[0] if d[1] == "blank lines before the heading"] == [
        ("conf", "blank lines before the heading", 2, 3)]
    assert [d for d in lgc.differences(shelxl, shelxl)[0] if d[1] == "blank lines before the heading"] == []


# ---- `HTAB D A` and CONF in the runs of step L-6r ------------------------------------------------------

@pytest.mark.parametrize("d_ha, angle, suitable, between", [
    # the pairs of SHELXL's runs of step L-6r (docs/findings/output-review.md, section 11): a row
    (2.66, 106.9, True, False), (2.67, 95.3, True, False), (2.72, 98.1, True, False), (2.96, 173.2, True, False),
    (3.38, 153.6, True, False), (3.42, 110.4, True, False),
    # none: the angle at most 68.8 degrees, the distance from 3.73 A
    (2.55, 68.8, False, False), (2.56, 64.1, False, False), (3.40, 65.4, False, False), (3.22, 34.5, False, False),
    (3.73, 116.5, False, False), (3.77, 104.3, False, False), (3.97, 139.5, False, False),
    (4.81, 114.0, False, False), (5.14, 95.2, False, False),
    # in between: written by the limits 3.5 A and 90 degrees, and named
    (3.64, 78.5, False, True), (3.45, 120.0, True, True), (3.55, 120.0, False, True), (2.60, 85.0, False, True),
    (2.60, 92.0, True, True)])
def test_the_rule_of_a_specified_hydrogen_bond_is_that_of_the_runs_of_shelxl(d_ha, angle, suitable, between):
    assert gl.specified_suitable(d_ha, angle) == (suitable, between)


def hydrogen_bond_structure(h_a, angle, extra="HTAB O1 O2"):
    """O1-H1...O2 with H...A = h_a and the angle D-H...A: O1 at the origin, H1 0.96 A along x, O2 at the angle."""
    o1 = (5.0, 5.0, 5.0)
    h1 = (5.96, 5.0, 5.0)
    o2 = (h1[0] + h_a * math.cos(math.radians(180 - angle)), h1[1] + h_a * math.sin(math.radians(180 - angle)), 5.0)
    return structure([("O1", 3, *o1), ("H1", 2, *h1), ("O2", 3, *o2)], extra=extra)


SFAC_NUMBER = {'C': 1, 'H': 2, 'N': 3, 'O': 4, 'S': 5, 'CL': 6}


def pair(donor, acceptor, h_a, angle):
    """hydrogen_bond_structure with the elements of D and A (C, N, O, S or CL): `HTAB D1 A2`, the H of D on the x axis."""
    o1 = (5.0, 5.0, 5.0)
    h1 = (5.96, 5.0, 5.0)
    a = (h1[0] + h_a * math.cos(math.radians(180 - angle)), h1[1] + h_a * math.sin(math.radians(180 - angle)), 5.0)
    atoms = [(donor + "1", SFAC_NUMBER[donor], *o1), ("H1", 2, *h1), (acceptor + "2", SFAC_NUMBER[acceptor], *a)]
    return structure(atoms, extra="HTAB %s1 %s2" % (donor, acceptor), sfac="C H N O S CL", unit="8 8 8 8 8 8")


def specified(graph, notes=None):
    record = gl.instructions(graph.ins, "HTAB")[0]
    return gl.specified_row(measure_of(graph), graph, graph.ins, record, gl.Names(graph.ins),
                            {} if notes is None else notes, gl.hydrogen_donors(graph))


def test_a_far_hydrogen_atom_gives_no_row_but_the_warning_line_of_shelxl():
    # `HTAB C3 O1` of the probe: the H...A of 4.7 A is far, and SHELXL wrote ` ** No suitable H-bond found for ... **`
    row, message = specified(hydrogen_bond_structure(4.7, 150.0))
    assert row is None and message == " ** No suitable H-bond found for O1...O2 = 5.552 A **"
    # an angle of 60 degrees is no hydrogen bond either, at 2.5 A
    row, message = specified(hydrogen_bond_structure(2.5, 60.0))
    assert row is None and message.startswith(" ** No suitable H-bond found for O1...O2 = ")


def test_a_near_hydrogen_atom_with_a_good_angle_gives_the_row_and_no_note():
    # a C donor and an O acceptor: the pairs that the rule was seen for
    notes = {}
    row, message = specified(pair("C", "O", 2.2, 160.0), notes)
    assert message is None and row.endswith("C1-H1...O2") and notes == {}


@pytest.mark.parametrize("donor, acceptor, named", [
    ("C", "N", False), ("C", "O", False),               # the pairs the rule was seen for: nothing named
    ("O", "O", True), ("N", "O", True), ("C", "S", True), ("C", "CL", True), ("O", "S", True)])
def test_a_pair_of_another_donor_or_acceptor_is_written_by_the_rule_and_named(donor, acceptor, named):
    for h_a, angle in ((2.2, 160.0), (4.0, 150.0)):       # a row, and a no-row line
        notes = {}
        row, message = specified(pair(donor, acceptor, h_a, angle), notes)
        assert (message is None) == (h_a < 3.0) and (row is None) == (message is not None)
        assert bool(notes) == named, (donor, acceptor, notes)
        if named:
            [reason] = notes
            assert "seen for a C donor and an N or O acceptor only" in reason
            [item] = notes[reason]
            assert item.endswith(": row" if message is None else ": no row")


def test_a_pair_between_the_distances_and_angles_seen_is_written_by_the_limits_and_named():
    notes = {}
    row, message = specified(hydrogen_bond_structure(3.6, 150.0), notes)
    assert row is None and message.startswith(" ** No suitable H-bond found")
    assert any("was not found between" in reason for reason in notes), notes
    notes = {}
    row, message = specified(hydrogen_bond_structure(3.45, 150.0), notes)
    assert message is None and row.endswith("O1-H1...O2")
    assert any("was not found between" in reason for reason in notes), notes
    # outside the band nothing is named (a pair the rule was seen for)
    notes = {}
    specified(pair("C", "O", 4.0, 150.0), notes)
    assert notes == {}


def test_a_no_suitable_line_has_the_distance_of_the_cif_form_with_a_su_and_three_decimals_without():
    # the form of SHELXL's CGLS runs of step L-6r: 4.244; with a su the 2-decimal CIF form of the survey (3.25(3))
    assert gl.cif_number(4.2441, None, 3) == "4.244"
    assert gl.cif_number(3.2513, 0.0312, 2) == "3.25(3)"


def test_the_listing_writes_the_rows_and_the_warning_lines_in_the_order_of_the_instructions(tmp_path):
    import os
    import probe
    base = probe.ins_text(ls_cycles=0)
    ins = base.replace("FVAR", "HTAB C3 O1\nHTAB C3 O1\nFVAR", 1)
    (tmp_path / "t.ins").write_text(ins)
    (tmp_path / "t.hkl").write_text(probe.hkl_text(base))
    old = os.getcwd()
    os.chdir(tmp_path)
    try:
        stream = io.StringIO()
        assert job.run("t", threads=1, stream=stream, flags={"t": 1}) == 0
    finally:
        os.chdir(old)
    lst = (tmp_path / "t.lst").read_text().splitlines()
    k = next(i for i, line in enumerate(lst) if line.startswith(" Specified hydrogen bonds"))
    assert lst[k + 2].startswith(" ** No suitable H-bond found for C3...O1 = ")
    assert lst[k + 2] == lst[k + 3]
    # the terminal has them as well
    terminal = [line for line in stream.getvalue().splitlines() if "No suitable H-bond" in line]
    assert terminal == [lst[k + 2]] * 2


def test_a_conf_that_finds_no_torsion_angle_writes_no_heading(tmp_path):
    import os
    import probe
    base = probe.ins_text(ls_cycles=0)
    # CONF on the probe: the atoms of the cobalt, the methyl group and the water of two parts have no torsion angle
    ins = base.replace("FVAR", "CONF\nFVAR", 1)
    (tmp_path / "t.ins").write_text(ins)
    (tmp_path / "t.hkl").write_text(probe.hkl_text(base))
    old = os.getcwd()
    os.chdir(tmp_path)
    try:
        assert job.run("t", threads=1, stream=io.StringIO(), flags={"t": 1}) == 0
    finally:
        os.chdir(old)
    lst = (tmp_path / "t.lst").read_text()
    assert "Selected torsion angles" not in lst
