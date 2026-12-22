"""The substituent Z of X that orients a CH3, =CH2 or OH (docs/findings/cif-inputs.md, 2.1.4; takanawa.shelx.orientation).  The rule was read
from the output of SHELXL 2025/1 on made-up atoms; tests/shelxl/test_cif_inputs.py compares it with SHELXL, nothing here needs SHELXL."""
import math

import numpy as np
import pytest

from takanawa.shelx import build, hydrogens, insfile, orientation, policy
from takanawa.shelx.orientation import PLACED, PLANE, orient

PARENT = (0.0, 0.0, 0.0)
X = (1.5, 0.0, 0.0)          # P at the origin, X 1.5 A along the first axis


def candidate(z, distance, element):
    return (distance, tuple(float(v) for v in z), element == "C")


def substituent(distance, cosine, element="C", azimuth=0.0):
    """(distance from X, position, is a carbon) of a substituent of X nearly in line with P and X, beyond X: the cosine of its angle X-P-Z at
    P (the angle at P is small and grows with the angle at X: found by bisection)."""
    lo, hi = 0.0, 0.5
    for _ in range(80):
        t = 0.5 * (lo + hi)
        z = np.array(X) + distance * np.array([math.cos(t), math.sin(t), 0.0])
        lo, hi = (t, hi) if z[0] / np.linalg.norm(z) > cosine else (lo, t)
    t, a = 0.5 * (lo + hi), math.radians(azimuth)
    return candidate(np.array(X) + distance * np.array([math.cos(t), math.sin(t) * math.cos(a), math.sin(t) * math.sin(a)]), distance, element)


def cis(distance, element="C", azimuth=0.0, angle=110.0):
    """A substituent of X at the angle P-X-Z `angle` (degrees): far from in line."""
    t, a = math.radians(180.0 - angle), math.radians(azimuth)
    return candidate(np.array(X) + distance * np.array([math.cos(t), math.sin(t) * math.cos(a), math.sin(t) * math.sin(a)]), distance, element)


def cosine_of(candidate):
    z = np.array(candidate[1])
    return float(z[0] / np.linalg.norm(z))


def test_the_helper_puts_a_substituent_at_the_cosine():
    for c in (0.99, 0.9951, 0.99905):
        assert cosine_of(substituent(1.4, c)) == pytest.approx(c, abs=1e-9)


# ------------------------------------------------------------------ the plane of a =CH2 and a CH3 with coordinates

@pytest.mark.parametrize("cosine,in_line", [(0.9989, False), (0.9991, True)])
def test_a_substituent_is_in_line_with_a_plane_above_the_cosine_0_999(cosine, in_line):
    chosen = orient(PLANE, PARENT, X, [substituent(1.4, cosine)])
    assert chosen.stop is in_line and bool(chosen.order) is not in_line


def test_the_plane_is_that_of_the_nearest_substituent_that_is_not_in_line_whatever_its_element():
    in_line, near, far = substituent(1.30, 0.9999, "N"), cis(1.40, "O"), cis(1.50, "C")
    assert orient(PLANE, PARENT, X, [in_line, far, near]).order == [2, 0, 1]
    assert orient(PLANE, PARENT, X, [far, in_line, near]).order == [2, 1, 0]
    assert not orient(PLANE, PARENT, X, [far, in_line, near]).stop


def test_a_plane_stops_where_every_substituent_is_in_line():
    chosen = orient(PLANE, PARENT, X, [substituent(1.3, 0.9995, "N"), substituent(1.5, 0.9999, "C")])
    assert chosen.stop and chosen.order == []


# ------------------------------------------------------------------ a CH3 or an OH that takanawa places

@pytest.mark.parametrize("first,second,expected", [("O", "C", 0), ("N", "S", 0), ("C", "N", 0), ("S", "C", 0)])
def test_the_nearest_substituent_is_the_reference_whatever_its_element(first, second, expected):
    chosen = orient(PLACED, PARENT, X, [cis(1.21, first), cis(1.50, second, 180.0)])
    assert chosen.order[0] == expected and not chosen.stop


@pytest.mark.parametrize("cosine,stops", [(0.9949, False), (0.9951, True)])
def test_a_lone_substituent_in_line_stops_above_the_cosine_0_995(cosine, stops):
    assert orient(PLACED, PARENT, X, [substituent(1.14, cosine, "N")]).stop is stops


def test_a_carbon_of_the_two_nearest_decides_the_stop():
    # N in line, C second and out of line: no stop (the carbon is the one SHELXL tests); C in line stops with the carbon first in the message
    n_in_line, c_out = substituent(1.30, 0.997, "N"), cis(1.50, "C", 40.0)
    chosen = orient(PLACED, PARENT, X, [n_in_line, c_out])
    assert not chosen.stop and chosen.order == [0, 1]
    c_in_line = substituent(1.50, 0.997, "C", 40.0)
    o_out = cis(1.30, "O")
    chosen = orient(PLACED, PARENT, X, [o_out, c_in_line])
    assert chosen.stop and chosen.listed == [1, 0]
    assert orient(PLACED, PARENT, X, [substituent(1.30, 0.997, "N"), cis(1.50, "O", 40.0)]).stop


def test_a_nearest_that_is_not_a_carbon_and_lies_beyond_0_999_gives_way_to_a_carbon_of_the_two_nearest():
    for cosine, first in ((0.9989, 0), (0.9991, 1)):
        chosen = orient(PLACED, PARENT, X, [substituent(1.30, cosine, "N"), cis(1.50, "C", 40.0)])
        assert chosen.order[0] == first and not chosen.stop


def test_only_the_two_nearest_are_looked_at():
    # N in line, O, then the carbon: the carbon is the third and does not count (SHELXL stops)
    chosen = orient(PLACED, PARENT, X, [substituent(1.30, 0.9999, "N"), cis(1.45, "O", 40.0), cis(1.50, "C", 160.0)])
    assert chosen.stop and chosen.listed == [0, 1, 2]
    # the third in line does not matter either
    assert not orient(PLACED, PARENT, X, [cis(1.30, "N"), cis(1.45, "O", 40.0), substituent(1.50, 0.9999, "C")]).stop


def test_the_message_names_the_atom_that_decided_first_and_then_the_others_nearest_first():
    cands = [cis(1.30, "N"), substituent(1.45, 0.9999, "C", 40.0), cis(1.50, "C", 160.0)]
    assert orient(PLACED, PARENT, X, cands).listed == [1, 0, 2]


def test_distances_within_a_millionth_of_an_angstrom_are_equal_and_keep_their_order():
    a, b = cis(1.5, "N"), cis(1.5 + 4e-7, "C", 180.0)
    assert orient(PLACED, PARENT, X, [a, b]).order[0] == 0
    assert orient(PLACED, PARENT, X, [b, a]).order[0] == 0
    c = cis(1.5 + 3e-6, "C", 180.0)
    assert orient(PLACED, PARENT, X, [c, a]).order[0] == 1


def test_no_substituent_has_no_reference_and_no_stop():
    for rule in (PLACED, PLANE):
        chosen = orient(rule, PARENT, X, [])
        assert chosen.order == [] and not chosen.stop


@pytest.mark.parametrize("m,no_coordinates,rule", [(3, True, PLACED), (3, False, PLANE), (9, True, PLANE), (9, False, PLANE), (8, True, PLACED),
                                                  (13, True, PLACED), (14, False, PLACED)])
def test_the_rule_of_a_group(m, no_coordinates, rule):
    assert orientation.rule_for(m, no_coordinates) == rule


# ------------------------------------------------------------------ what takanawa does with it (check_riding_groups and the sites of the hydrogen atoms)

CELL = 12.0


def model_text(group_lines, substituents, parent="C"):
    """P (`C3`, or `O3`) at the middle of a cubic cell, X (`X2`) 1.5 A from it along the first axis (the frame of `substituent` and `cis`), and the
    substituents of X as (element, candidate) pairs, named N1, O2, ... by their order."""
    lines = ["TITL orient", "CELL 0.71073 %g %g %g 90 90 90" % ((CELL,) * 3), "ZERR 1 0 0 0 0 0 0", "LATT -1", "SFAC C H N O", "DISP C 0 0 0",
             "DISP H 0 0 0", "DISP N 0 0 0", "DISP O 0 0 0", "UNIT 8 8 8 8", "L.S. 0", "WGHT 0.1", "FVAR 1.0 0.5"]
    middle = np.array([CELL / 2] * 3)

    def atom(name, sfac, position):
        f = (middle + np.asarray(position)) / CELL
        return "%-4s %d %.6f %.6f %.6f 11.0 0.05" % (name, sfac, *f)
    lines.append(atom(parent + "3", 4 if parent == "O" else 1, (0.0, 0.0, 0.0)))
    lines += group_lines
    lines.append(atom("X2", 1, X))
    for k, (element, c) in enumerate(substituents):
        lines.append(atom("%s%d" % (element, k + 1), {"C": 1, "N": 3, "O": 4}[element], c[1]))
    return "\n".join(lines + ["HKLF 4", "END", ""])


def ch3(coordinates=False):
    if coordinates:
        return ["AFIX 33"] + ["H3%s 2 %.3f 0.560 0.550 11.0 -1.5" % (c, 0.45 + 0.01 * k) for k, c in enumerate("ABC")] + ["AFIX 0"]
    return ["AFIX 33"] + ["H3%s 2 0 0 0 11.0 -1.5" % c for c in "ABC"] + ["AFIX 0"]


def torsions_about(model, reference):
    """The torsion angles H-C3-X2-`reference` of the hydrogen atoms (where the constraints put them), rounded (degrees)."""
    import smtbx.refinement.constraints as smtbx_constraints
    from takanawa.shelx import hgeom
    from scitbx.matrix import col
    structure = model.xray_structure.deep_copy_scatterers()
    reparametrisation = smtbx_constraints.reparametrisation(structure, model.constraints, model.connectivity_table(), temperature=model.temperature)
    reparametrisation.linearise()
    reparametrisation.store()
    cell = structure.unit_cell()
    sites = {a.label: col(cell.orthogonalize(tuple(structure.scatterers()[a.index].site))) for a in model.ins.atoms}
    return sorted(round(abs(hgeom.dihedral(sites[h], sites["C3"], sites["X2"], sites[reference]))) for h in ("H3A", "H3B", "H3C"))


@pytest.mark.parametrize("substituents,message", [
    ([("N", substituent(1.30, 0.9999, "N"))], r"BAD CONNECTIVITY OR GEOMETRY FOR AFIX: C3 BONDS TO X2 N1"),
    ([("C", substituent(1.30, 0.9999, "C")), ("N", cis(1.50, "N", 40.0))], r"BAD CONNECTIVITY OR GEOMETRY FOR AFIX: C3 BONDS TO X2 C1 N2"),
    # the second is the carbon, and it is in line: it is named first
    ([("N", cis(1.30, "N")), ("C", substituent(1.50, 0.9975, "C", 40.0))], r"BAD CONNECTIVITY OR GEOMETRY FOR AFIX: C3 BONDS TO X2 C2 N1"),
    ([("N", substituent(1.30, 0.9975, "N")), ("O", cis(1.50, "O", 40.0))], r"BAD CONNECTIVITY OR GEOMETRY FOR AFIX: C3 BONDS TO X2 N1 O2")])
def test_a_ch3_of_no_coordinates_stops_where_the_substituent_that_decides_is_in_line_as_shelxl_does(substituents, message):
    with pytest.raises(insfile.ShelxMessages, match=message) as caught:
        build.build(model_text(ch3(), substituents))
    assert caught.value.reading


@pytest.mark.parametrize("cosine,reference", [(0.9975, "N1"), (0.9999, "C2")])
def test_a_ch3_of_no_coordinates_is_staggered_on_the_nearest_unless_it_lies_beyond_0_999_and_a_carbon_is_the_second(cosine, reference):
    model = build.build(model_text(ch3(), [("N", substituent(1.30, cosine, "N")), ("C", cis(1.50, "C", 40.0))]))
    assert torsions_about(model, reference) in ([60, 60, 180], [60, 60, 180.0])


def test_a_ch3_with_coordinates_is_staggered_on_the_first_substituent_that_is_not_in_line_and_stops_where_none_is():
    model = build.build(model_text(ch3(True), [("C", substituent(1.30, 0.9999, "C")), ("N", cis(1.50, "N", 40.0))]))
    assert torsions_about(model, "N2") == [60, 60, 180]
    # in line only up to 0.9975: the nearest is the reference and nothing stops, where the CH3 of no coordinates stops (above)
    model = build.build(model_text(ch3(True), [("C", substituent(1.30, 0.9975, "C")), ("N", cis(1.50, "N", 40.0))]))
    assert torsions_about(model, "C1") == [60, 60, 180]
    with pytest.raises(insfile.ShelxMessages, match=r"BAD AFIX  33  CONNECTIVITY OR PART NUMBERS: C3 BONDS TO X2$") as caught:
        build.build(model_text(ch3(True), [("N", substituent(1.30, 0.9999, "N"))]))
    assert not caught.value.reading


def test_a_ch2_is_in_the_plane_of_the_first_substituent_that_is_not_in_line_and_stops_where_none_is():
    group = ["AFIX 93", "H3A 2 0 0 0 11.0 -1.2", "H3B 2 0 0 0 11.0 -1.2", "AFIX 0"]
    build.build(model_text(group, [("N", substituent(1.30, 0.9999, "N")), ("C", cis(1.50, "C", 40.0))]))
    with pytest.raises(insfile.ShelxMessages, match=r"BAD AFIX  93  CONNECTIVITY OR PART NUMBERS: C3 BONDS TO X2$"):
        build.build(model_text(group, [("N", substituent(1.30, 0.9999, "N")), ("C", substituent(1.50, 0.9995, "C", 40.0))]))


def test_an_oh_of_no_coordinates_stops_as_a_ch3_does_and_one_with_coordinates_does_not():
    oh = ["AFIX 83", "H3A 2 0 0 0 11.0 -1.5", "AFIX 0"]
    with pytest.raises(insfile.ShelxMessages, match=r"BAD CONNECTIVITY OR GEOMETRY FOR AFIX: O3 BONDS TO X2 N1"):
        build.build(model_text(oh, [("N", substituent(1.30, 0.9999, "N"))], parent="O"))
    with pytest.raises(insfile.ShelxMessages, match=r"H3A NOT BONDED TO SUITABLE ATOM FOR AFIX"):
        build.build(model_text(oh, [], parent="O"))
    build.build(model_text(["AFIX 83", "H3A 2 0.45 0.56 0.55 11.0 -1.5", "AFIX 0"], [("N", substituent(1.30, 0.9999, "N"))], parent="O"))
