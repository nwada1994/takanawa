"""The substituent Z of X that orients a CH3, =CH2 or OH (docs/findings/cif-inputs.md, 2.1.4; takanawa.shelx.orientation).  The rule was read
from the output of SHELXL 2025/1 on made-up atoms; tests/shelxl/test_cif_inputs.py compares it with SHELXL, nothing here needs SHELXL."""
import math

import numpy as np
import pytest

from takanawa.shelx import build, hydrogens, insfile, orientation, policy
from takanawa.shelx.orientation import PLACED, PLANE, TURNING, orient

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


# ------------------------------------------------------------------ the n of the AFIX (0, 1, 2, 7, 8 as well as 3 and 4)

def with_hfix(text, mn, name):
    return text.replace("L.S. 0", "HFIX %d %s\nL.S. 0" % (mn, name))


def afix_group(m, n):
    """The group of AFIX mn (a CH3 for m = 3, an OH for m = 8) whose hydrogen atoms have no coordinates."""
    names = ["H3A", "H3B", "H3C"] if m == 3 else ["H3A"]
    return ["AFIX %d%d" % (m, n)] + ["%s 2 0 0 0 11.0 -1.5" % name for name in names] + ["AFIX 0"]


@pytest.mark.parametrize("n", [0, 1, 2, 7, 8, 3, 4])
@pytest.mark.parametrize("m,parent", [(3, "C"), (8, "O")])
@pytest.mark.parametrize("hfix", [False, True])
def test_a_ch3_and_an_oh_of_no_coordinates_stop_whatever_the_n_of_the_afix(m, parent, n, hfix):
    """SHELXL puts the group as n = 3 first and stops as it does for AFIX 33 and 83 (AFIX and HFIX 30, 31, 32, 37, 38, 80, 81, 82, 87, 88 on
    X with a substituent in line, with none: docs/findings/cif-inputs.md, 2.1.4).  A group of n = 7 or 8 was not looked at before and the
    constraint raised an InvalidConstraint of smtbx at the first placing."""
    name = "%s3" % parent
    for substituents, message in (([("N", substituent(1.14, 0.9999, "N"))], r"BAD CONNECTIVITY OR GEOMETRY FOR AFIX: %s BONDS TO X2 N1" % name),
                                  ([], r"%s NOT BONDED TO SUITABLE ATOM FOR AFIX" % ("H3" if hfix and m == 8 else "H3A"))):
        ins = model_text([] if hfix else afix_group(m, n), substituents, parent=parent)
        if hfix:
            ins = with_hfix(ins, 10 * m + n, name)
        with pytest.raises(insfile.ShelxMessages, match=message) as caught:
            build.build(ins)
        assert caught.value.reading


@pytest.mark.parametrize("n", [0, 1, 2, 7, 8])
def test_a_ch3_of_no_coordinates_with_a_substituent_out_of_line_goes_on_whatever_the_n(n):
    build.build(model_text(afix_group(3, n), [("N", substituent(1.14, 0.9945, "N"))]))
    build.build(with_hfix(model_text([], [("C", cis(1.50, "C", 40.0))]), 30 + n, "C3"))


@pytest.mark.parametrize("n", [7, 8])
@pytest.mark.parametrize("substituents", [[("N", substituent(1.30, 0.9999, "N"))], []])
def test_a_ch3_of_afix_37_and_38_with_coordinates_keeps_its_torsion_angle_and_does_not_stop(n, substituents):
    """AFIX 37 and 38 with coordinates are rotating groups as AFIX 137 and 138 are: SHELXL goes on where the substituent is in line and where
    there is none, and puts the hydrogen atoms where AFIX 137 puts them (docs/findings/cif-inputs.md, 2.1.4)."""
    lines = ["AFIX 3%d" % n] + ["H3%s 2 %.3f 0.560 0.550 11.0 -1.5" % (c, 0.45 + 0.01 * k) for k, c in enumerate("ABC")] + ["AFIX 0"]
    build.build(model_text(lines, substituents))


# ------------------------------------------------------------------ the rules A and B choose the same reference where A does not stop

def random_substituents(rng, count):
    """Substituents of X at random distances and angles, some of them near the limits of the cosines 0.995 and 0.999."""
    out = []
    for _ in range(count):
        element = rng.choice(["C", "N", "O", "S"])
        distance = rng.uniform(1.14, 1.85)
        near = rng.random() < 0.6
        cosine = rng.choice([0.9930, 0.9945, 0.9955, 0.9975, 0.9985, 0.9995, 0.99995]) if near else None
        if cosine is None:
            out.append(cis(distance, element, rng.uniform(0.0, 360.0), rng.uniform(95.0, 170.0)))
        else:
            out.append(substituent(distance, cosine, element, rng.uniform(0.0, 360.0)))
    return out


def test_the_rules_of_a_ch3_of_no_coordinates_and_with_coordinates_choose_the_same_reference_where_the_first_does_not_stop():
    """A group that went on at the first placing (no coordinates: PLACED) must be oriented by the same substituent when it is built again with
    the coordinates it has then (PLANE: the second run of a .res, and `refine._setup` where the flag is not kept).  They are one rule where
    the first does not stop (a proof: the reference of PLACED is the nearest, or the carbon of the two nearest where the nearest is beyond
    0.999 and that carbon has the cosine of 0.995 at most; PLANE takes the first of the nearest with the cosine of 0.999 at most), and the
    test tries 4000 random sets of substituents."""
    import random
    rng = random.Random(20261223)
    went_on = stopped = 0
    for _ in range(4000):
        candidates = random_substituents(rng, rng.choice([1, 2, 3, 4]))
        placed, plane = orient(PLACED, PARENT, X, candidates), orient(PLANE, PARENT, X, candidates)
        if placed.stop:
            stopped += 1
            continue
        went_on += 1
        assert not plane.stop and plane.order == placed.order
    assert went_on > 500 and stopped > 500


# ------------------------------------------------------------------ the geometry moves during the refinement

def moved_to(model, label, position):
    """Put the atom `label` at `position` (the frame of `model_text`)."""
    index = next(a.index for a in model.ins.atoms if a.label == label)
    f = (np.array([CELL / 2] * 3) + np.asarray(position)) / CELL
    model.xray_structure.scatterers()[index].site = tuple(float(v) for v in f)


def rebuilt(model):
    """What `refine._setup` does at every cycle: the constraints of the model on the structure as it is."""
    import smtbx.refinement.constraints as smtbx_constraints
    reparametrisation = smtbx_constraints.reparametrisation(
        model.xray_structure.deep_copy_scatterers(), model.constraints, model.connectivity_table(), temperature=model.temperature)
    reparametrisation.linearise()
    reparametrisation.store()


def test_a_ch3_that_went_on_is_built_again_where_its_substituent_has_moved_in_line():
    """The stops are read from the input (`check_riding_groups`).  A CH3 of no coordinates that went on with the cosine 0.9945 is built at every
    cycle, and the substituent may come to lie beyond 0.995 then: the constraint takes the reference that SHELXL's rule gives and goes on
    (it raised an InvalidConstraint before)."""
    model = build.build(model_text(ch3(), [("N", substituent(1.14, 0.9945, "N"))]))
    rebuilt(model)
    for cosine in (0.9955, 0.9975, 0.9995):
        moved_to(model, "N1", substituent(1.14, cosine, "N")[1])
        rebuilt(model)


def test_a_ch2_and_a_ch3_with_coordinates_are_built_again_where_the_plane_has_moved_in_line_up_to_0_999():
    group = ["AFIX 93", "H3A 2 0 0 0 11.0 -1.2", "H3B 2 0 0 0 11.0 -1.2", "AFIX 0"]
    model = build.build(model_text(group, [("N", substituent(1.30, 0.9985, "N")), ("C", cis(1.50, "C", 40.0))]))
    moved_to(model, "N1", substituent(1.30, 0.9995, "N")[1])
    rebuilt(model)           # the second substituent is not in line: the plane is that of it


@pytest.mark.parametrize("afix", ["AFIX 33", "AFIX 34", "AFIX 93"])
@pytest.mark.parametrize("cosine", [0.9995, 0.99995])
def test_a_plane_whose_every_substituent_has_moved_in_line_goes_on_with_the_nearest(afix, cosine):
    """The one substituent of X of a nitrile starts at the cosine 0.998 (a plane takes it), and the geometry moves it beyond 0.999 during the
    refinement, where `orient` has no reference for a plane: the constraint takes the nearest substituent, as it did before this rule was
    written (an InvalidConstraint reached the user: `check_riding_groups` stops at the reading only).  AFIX 33 and 34 with coordinates, and 93."""
    if afix == "AFIX 93":
        group = ["AFIX 93", "H3A 2 0 0 0 11.0 -1.2", "H3B 2 0 0 0 11.0 -1.2", "AFIX 0"]
    else:
        group = [afix] + ["H3%s 2 %.3f 0.560 0.550 11.0 -1.5" % (c, 0.45 + 0.01 * k) for k, c in enumerate("ABC")] + ["AFIX 0"]
    model = build.build(model_text(group, [("N", substituent(1.14, 0.998, "N"))]))
    rebuilt(model)
    moved_to(model, "N1", substituent(1.14, cosine, "N")[1])
    rebuilt(model)
    if afix != "AFIX 93":                   # the CH3 stays staggered on the one substituent there is
        assert torsions_about(model, "N1") == [60, 60, 180]


# ------------------------------------------------------------------ AFIX and HFIX 37, 38: staggered first, then turning

def refined(tmp_path, text):
    import oh_synth
    from takanawa import job
    (tmp_path / "x.hkl").write_text(oh_synth.random_hkl(n=400))
    (tmp_path / "x.ins").write_text(text)
    return job.refine_files(tmp_path / "x.ins", hkl_path=tmp_path / "x.hkl", strict=True)


@pytest.mark.parametrize("hfix", [False, True])
def test_a_ch3_of_afix_37_and_38_of_no_coordinates_is_put_staggered_and_then_turns_with_its_torsion_angle_refined(tmp_path, hfix):
    """SHELXL puts AFIX and HFIX 37 and 38 staggered, as n = 3, and then refines the torsion angle (one parameter more, two for n = 8 that
    refines the distance too: 29, 30 and 31 of the made-up structure), as it does for AFIX 137 and 138.  The staggered constraint of smtbx
    does not turn whatever it is told (`rotating` is dropped for a staggered class): the group is turned into that of AFIX 137 and 138 after
    its first placing (docs/findings/cif-inputs.md, 2.1.4)."""
    models, counts = {}, {}
    for n in (3, 7, 8):
        text = model_text([] if hfix else afix_group(3, n), [("C", cis(1.50, "C", 40.0))])
        if hfix:
            text = with_hfix(text, 30 + n, "C3")
        models[n] = build.build(text)
        (tmp_path / ("p%d" % n)).mkdir()
        counts[n] = refined(tmp_path / ("p%d" % n), text).refinement.n_parameters
    kinds = {n: [(type(c).__name__, c.rotating, c.stretching) for c in m.constraints if hasattr(c, "constrained_site_indices")]
             for n, m in models.items()}
    assert kinds[3] == [("staggered_terminal_tetrahedral_xh3_sites", False, False)]
    assert kinds[7] == [("terminal_tetrahedral_xh3_sites", True, False)]
    assert kinds[8] == [("terminal_tetrahedral_xh3_sites", True, True)]
    assert counts[7] == counts[3] + 1 and counts[8] == counts[3] + 2
    # the hydrogen atoms are where the staggered group has them, and the constraint of the turning group puts them there again
    for n in (7, 8):
        assert torsions_about(models[n], "C1") == torsions_about(models[3], "C1") == [60, 60, 180]


def test_the_order_of_the_hydrogen_atoms_of_afix_37_is_that_of_the_staggered_group():
    """The hydrogen atoms of AFIX 37 keep the order of the staggered group (H3A first, then the one 120 degrees on) in the sites of the
    turning constraint, which counts its atoms by the first one."""
    from takanawa.shelx import hgeom
    from scitbx.matrix import col
    sites = {}
    for n in (3, 7):
        model = build.build(model_text(afix_group(3, n), [("C", cis(1.50, "C", 40.0))]))
        cell = model.xray_structure.unit_cell()
        sites[n] = {a.label: col(cell.orthogonalize(tuple(model.xray_structure.scatterers()[a.index].site))) for a in model.ins.atoms}
    for name in ("H3A", "H3B", "H3C"):
        assert (sites[3][name] - sites[7][name]).length() < 1e-6


@pytest.mark.parametrize("first,second,third,expected", [
    ("O", "C", None, 1),           # the nearest is no carbon and the second is: the carbon (an acetyl group)
    ("N", "C", None, 1), ("S", "C", None, 1),
    ("C", "O", None, 0),           # the nearest is a carbon
    ("O", "N", None, 0),           # no carbon
    ("O", "N", "C", 0),            # the carbon is the third: it does not count
    ("O", "C", "C", 1)])
def test_a_ch3_that_turns_starts_staggered_on_the_first_carbon_of_the_two_nearest_where_the_group_of_n_3_takes_the_nearest(first, second, third, expected):
    """AFIX and HFIX 37, 38 of no coordinates: SHELXL puts the CH3 staggered on the atom that decides the stop (the first carbon of the two
    nearest, the nearest where neither is a carbon), not on the nearest as it does for n = 3 (acetyl, amide of C: 18 forms of the planar X,
    docs/findings/cif-inputs.md, 2.1.4)."""
    candidates = [cis(1.22, first), cis(1.30 if third else 1.52, second, 180.0)] + ([cis(1.52, third, 90.0)] if third else [])
    assert orient(PLACED, PARENT, X, candidates).order[0] == 0
    turning = orient(TURNING, PARENT, X, candidates)
    assert turning.order[0] == expected
    assert turning.stop == orient(PLACED, PARENT, X, candidates).stop is False


def test_the_stops_of_the_ch3_that_turns_are_those_of_the_staggered_one_and_its_reference_is_the_one_that_decides():
    import random
    rng = random.Random(7)
    for _ in range(2000):
        candidates = random_substituents(rng, rng.choice([1, 2, 3, 4]))
        placed, turning = orient(PLACED, PARENT, X, candidates), orient(TURNING, PARENT, X, candidates)
        assert turning.stop == placed.stop
        if candidates:
            assert turning.order[0] == placed.listed[0]
            assert sorted(turning.order) == sorted(placed.order)


def test_the_rule_of_a_ch3_that_turns():
    assert orientation.rule_for(3, True, 7) == orientation.rule_for(3, True, 8) == TURNING
    assert orientation.rule_for(3, True, 3) == orientation.rule_for(3, True, 0) == PLACED
    assert orientation.rule_for(3, False, 7) == PLACED and orientation.rule_for(3, False, 3) == PLANE
    assert orientation.rule_for(8, True, 7) == PLACED


@pytest.mark.parametrize("hfix", [False, True])
@pytest.mark.parametrize("n", [7, 8])
def test_a_ch3_of_afix_and_hfix_37_and_38_on_an_acetyl_group_is_staggered_on_the_carbon(n, hfix):
    substituents = [("O", cis(1.22, "O", 0.0, 120.0)), ("C", cis(1.52, "C", 180.0, 120.0))]
    stag = build.build(model_text(afix_group(3, 3), substituents))
    assert torsions_about(stag, "O1") == [60, 60, 180]                     # n = 3: on the nearest
    text = model_text([] if hfix else afix_group(3, n), substituents)
    model = build.build(with_hfix(text, 30 + n, "C3") if hfix else text)
    assert torsions_about(model, "C2") == [60, 60, 180]                    # n = 7, 8: on the carbon
    assert torsions_about(model, "O1") == [0, 120, 120]
