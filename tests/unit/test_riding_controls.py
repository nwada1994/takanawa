"""Riding hydrogen atoms with the connectivity table that CONN, BIND and FREE edit (docs/findings/cif-inputs.md, 2.7): the atoms are placed
with the bonds that the edited table gives, row by row, a staggered CH3 and a =CH2 from the row of X, and the texts of a group that cannot
be made are SHELXL's.  The groups depend on the directions of the bonds only, so that an edited input is compared with one in which the
same bonds are made (or not made) by the distances.  Nothing here needs shelxl (tests/shelxl/test_controls_riding.py compares it)."""
import io

import numpy as np
import pytest
import smtbx.refinement.constraints as smtbx_constraints

from takanawa import job
from takanawa.shelx import build, hydrogens, insfile

CELL = 14.0
CENTRE = np.array([7.0, 7.0, 7.0])


def unit(*v):
    return np.array(v, float) / np.linalg.norm(v)


TETRAHEDRON = [unit(1, 1, 1), unit(1, -1, -1), unit(-1, 1, -1), unit(-1, -1, 1)]


def line(name, sfac, position):
    return "%-4s %d %.9f %.9f %.9f 11.0 0.05" % (name, sfac, *(position / CELL))


def carbon(name, position):
    return line(name, 1, position)


def group(mn, names, coordinates=None, u=-1.2):
    where = ["0 0 0"] * len(names) if coordinates is None else ["%.6f %.6f %.6f" % tuple(x) for x in coordinates]
    return ["AFIX %d" % mn] + ["%-4s 2 %s 11.0 %g" % (n, w, u) for n, w in zip(names, where)] + ["AFIX 0"]


def text(atoms, controls=(), latt=-1):
    return "\n".join(["TITL controls", "CELL 0.71073 %g %g %g 90 90 90" % ((CELL,) * 3), "ZERR 1 0 0 0 0 0 0", "LATT %d" % latt,
                      "SFAC C H O CU F S", "UNIT 8 8 8 8 8 8", *controls, "L.S. 0", "WGHT 0.1", "FVAR 1.0", *atoms, "HKLF 4", "END", ""])


def built(atoms, controls=(), latt=-1):
    return build.build(text(atoms, controls, latt))


def hydrogen_sites(model):
    """The positions (Angstrom) of the hydrogen atoms, sorted."""
    uc = model.xray_structure.unit_cell()
    sites = model.xray_structure.sites_frac()
    return sorted((tuple(uc.orthogonalize(sites[k])) for k, a in enumerate(model.ins.atoms) if a.name.upper().startswith("H")))


def same_hydrogens(a, b, tolerance=1e-4):
    x, y = hydrogen_sites(a), hydrogen_sites(b)
    assert len(x) == len(y) and x
    for p in x:
        assert min(np.linalg.norm(np.array(p) - np.array(q)) for q in y) < tolerance, (x, y)


def moved(a, b, tolerance=0.05):
    """True where a hydrogen atom of `a` has no partner in `b`."""
    y = hydrogen_sites(b)
    return any(min(np.linalg.norm(np.array(p) - np.array(q)) for q in y) > tolerance for p in hydrogen_sites(a))


def methylene(metal_at, extra=()):
    """C1 with CH2, bonded to C2 and C3, and a copper atom at `metal_at` A along the third vertex of the tetrahedron."""
    return [carbon("C1", CENTRE), *group(23, ["H1A", "H1B"]), carbon("C2", CENTRE + 1.5 * TETRAHEDRON[0]),
            carbon("C3", CENTRE + 1.5 * TETRAHEDRON[1]), line("CU1", 4, CENTRE + metal_at * TETRAHEDRON[2]), *extra]


def test_free_takes_a_bond_away_from_the_group():
    free = built(methylene(1.7), ["FREE C1 CU1"])
    same_hydrogens(free, built(methylene(3.6)))                    # the copper atom not bonded at all
    with pytest.raises(insfile.ShelxMessages, match="BAD AFIX  23 .*C1 BONDS TO C[23] C[23] Cu1"):
        built(methylene(1.7))                                       # three bonds without the FREE


def test_bind_adds_a_bond_that_the_group_needs():
    far = [carbon("C1", CENTRE), *group(23, ["H1A", "H1B"]), carbon("C2", CENTRE + 1.5 * TETRAHEDRON[0]),
           line("CU1", 4, CENTRE + 3.2 * TETRAHEDRON[1])]
    near = far[:-1] + [carbon("C3", CENTRE + 1.5 * TETRAHEDRON[1])]
    same_hydrogens(built(far, ["BIND C1 CU1"]), built(near))
    with pytest.raises(insfile.ShelxMessages, match="BAD AFIX  23 .*C1 BONDS TO C2"):
        built(far)


def test_conn_keeps_the_nearest_bonds():
    atoms = [carbon("C1", CENTRE), *group(13, ["H1"]), carbon("C2", CENTRE + 1.5 * TETRAHEDRON[0]),
             carbon("C3", CENTRE + 1.5 * TETRAHEDRON[1]), carbon("C4", CENTRE + 1.5 * TETRAHEDRON[2])]
    metal = line("CU1", 4, CENTRE + 1.7 * TETRAHEDRON[3])
    same_hydrogens(built(atoms + [metal], ["CONN 3 C1"]), built(atoms))
    with pytest.raises(insfile.ShelxMessages, match="BAD AFIX  13 .*C1 BONDS TO C[234] C[234] C[234] Cu1"):
        built(atoms + [metal])


def methyl_on(substituents, mn=33):
    """C1 with a CH3 (AFIX 33) or =CH2 (AFIX 93) and X = C2 one bond further, with `substituents`: (name, distance, direction); an O is an oxygen atom."""
    x = CENTRE + 1.5 * TETRAHEDRON[0]
    names = ["H1A", "H1B"] if mn == 93 else ["H1A", "H1B", "H1C"]
    return [carbon("C1", CENTRE), *group(mn, names, u=-1.5), carbon("C2", x),
            *(line(name, 3 if name[0] == "O" else 1, x + distance * direction) for name, distance, direction in substituents)]


@pytest.mark.parametrize("mn", [33, 93])
def test_the_substituent_of_x_comes_from_the_row_of_x(mn):
    plane = unit(1, -1, 0)
    other = unit(1, 0, -1)                                          # 60 degrees from `plane` about the C1-C2 bond
    far = ("C3", 1.55, plane)
    near = ("O1", 1.3, other)
    free = built(methyl_on([far, near], mn), ["FREE C2 O1"])
    same_hydrogens(free, built(methyl_on([far, ("O1", 4.0, other)], mn)))
    assert moved(free, built(methyl_on([far, near], mn)))


@pytest.mark.parametrize("control, row_of_c1, row_of_c2", [
    ("FREE C1 C2", ["C3"], ["C2_$1"]),
    ("FREE C1 C2_$1", ["C2", "C3"], ["C1", "C2_$1"]),
    ("FREE C2_$1 C1", ["C2", "C3"], ["C1", "C2_$1"]),
    ("CONN 1 C2", ["C2", "C3"], ["C2_$1"]),
])
def test_an_edit_changes_one_row(control, row_of_c1, row_of_c2):
    """C2 next to its image through an inversion centre (C2_$1) and C1: with `_$1` a FREE edits the row of the atom without it only."""
    centre = np.array([0.0, 0.0, 0.0])
    c2 = centre + np.array([0.7, 0.0, 0.0])
    c1 = c2 + 1.5 * unit(1, 1, 0)
    c3 = c1 + 1.5 * unit(1, -1, 1)
    atoms = [carbon("C1", c1), carbon("C2", c2), carbon("C3", c3)]
    model = built(atoms, ["EQIV $1 -x, -y, -z", control], latt=1)
    heavy = hydrogens.HeavyAtoms(model)

    def row(k):
        return sorted(model.ins.atoms[t[2]].label + ("" if t[3].is_unit_mx() else "_$1") for t in heavy.neighbours(k))

    assert row(0) == row_of_c1
    assert row(1) == row_of_c2


@pytest.mark.parametrize("mn, coordinates, pattern", [
    (33, None, "C1 NOT BONDED TO SUITABLE ATOM FOR AFIX"),
    (133, None, "C1 NOT BONDED TO SUITABLE ATOM FOR AFIX"),
    (13, None, "BAD AFIX  13  CONNECTIVITY OR PART NUMBERS: C1 BONDS TO NO ATOMS"),
    (137, [(0.4, 0.55, 0.5)] * 3, "BAD AFIX 137  CONNECTIVITY OR PART NUMBERS: C1 BONDS TO NO ATOMS"),
    (13, [(0.4, 0.55, 0.5)], "BAD AFIX  13  CONNECTIVITY OR PART NUMBERS: C1 BONDS TO NO ATOMS"),
])
def test_a_parent_left_without_a_bond_stops_with_the_words_of_shelxl(mn, coordinates, pattern):
    n = 3 if mn in (33, 133, 137) else 1
    atoms = [carbon("C1", CENTRE), *group(mn, ["H1A", "H1B", "H1C"][:n], coordinates), carbon("C2", CENTRE + 1.5 * TETRAHEDRON[0])]
    with pytest.raises(insfile.ShelxMessages, match=pattern):
        built(atoms, ["CONN 0 C1"])


def test_the_text_of_a_bad_group_names_every_bond():
    """AFIX 163 takes one bond; SHELXL names all of them, the one too long to be counted too."""
    atoms = [carbon("C1", CENTRE), *group(163, ["H1"]), carbon("C2", CENTRE + 1.45 * TETRAHEDRON[0]),
             carbon("C3", CENTRE + 1.47 * TETRAHEDRON[1]), line("CU1", 4, CENTRE + 2.2 * TETRAHEDRON[2])]
    with pytest.raises(insfile.ShelxMessages, match="BAD AFIX 163 .*C1 BONDS TO C[23] C[23] Cu1"):
        built(atoms)


def test_an_input_whose_edits_leave_the_bonds_alone_is_built_as_before():
    with_edit = built(methylene(3.6), ["FREE C1 CU1", "CONN 4 C1", "BIND C2 C3"])
    assert hydrogens.HeavyAtoms(with_edit).edited == {3, 4}        # C2 and C3 got a bond; the parent did not
    same_hydrogens(with_edit, built(methylene(3.6)))


# ------------------------------------------------------------------ the bonds that another group does not count
# SHELXL's table has a row for each atom: that the group of one atom does not count a bond (the further bond of a CH) leaves the row of
# the atom at its other end as it is.  smtbx's table is symmetric and was pruned in both directions.

def sites_of(model, names):
    uc = model.xray_structure.unit_cell()
    sites = model.xray_structure.sites_frac()
    return sorted(tuple(uc.orthogonalize(sites[k])) for k, a in enumerate(model.ins.atoms) if a.name in names)


def like(a, b, names, tolerance=1e-4):
    x, y = sites_of(a, names), sites_of(b, names)
    assert len(x) == len(y) == len(names)
    for p in x:
        assert min(np.linalg.norm(np.array(p) - np.array(q)) for q in y) < tolerance, (x, y)


CH_PARENT = [carbon("C1", CENTRE), carbon("C2", CENTRE + 1.50 * TETRAHEDRON[0]), carbon("C3", CENTRE + 1.51 * TETRAHEDRON[2]),
             carbon("C4", CENTRE + 1.50 * TETRAHEDRON[3])]


def without_group(atoms, label):
    """`atoms` without the AFIX group of the parent `label`."""
    start = next(i for i, l in enumerate(atoms) if l.split()[0] == label) + 1
    end = next(i for i in range(start, len(atoms)) if atoms[i] == "AFIX 0") + 1
    return atoms[:start] + atoms[end:]


def ch_that_drops(far, mn=33, distance=1.83):
    """C1 with a CH (AFIX 13), three carbon atoms and `far` at 1.83 A, which the CH does not count.  `far` is the parent of a group
    (the CH3 of AFIX 33 or the =CH2 of AFIX 93 on it) or the X of one."""
    x = CENTRE + distance * TETRAHEDRON[1]
    ch = [CH_PARENT[0], *group(13, ["H1"]), *CH_PARENT[1:]]
    names = ["H9A", "H9B"] if mn == 93 else ["H9A", "H9B", "H9C"]
    if far == "parent":
        return ch + [carbon("C9", x), *group(mn, names, u=-1.5)], names
    other = x + (1.70 if mn == 93 else 1.80) * unit(0.9, -0.1, 0.43)
    return ch + [carbon("C6", x), carbon("C9", other), *group(mn, names, u=-1.5)], names


@pytest.mark.parametrize("far, mn", [("x", 33), ("x", 93), ("parent", 33)])
def test_a_bond_that_the_group_of_one_atom_does_not_count_stays_for_the_other(far, mn):
    atoms, names = ch_that_drops(far, mn)
    like(built(atoms), built(without_group(atoms, "C1")), names)


def test_the_nearest_substituent_of_x_may_be_one_that_its_own_group_drops():
    """X = C2 has an AFIX 163 that takes the bond to C9 only; C4 (1.90 A) is the only substituent of X for the CH3 on C9."""
    c2 = CENTRE
    atoms = [carbon("C9", c2 + 1.45 * TETRAHEDRON[0]), *group(33, ["H9A", "H9B", "H9C"], u=-1.5), carbon("C2", c2),
             *group(163, ["H2"]), carbon("C4", c2 + 1.90 * unit(-1, 0.6, -0.2))]
    like(built(atoms), built(without_group(atoms, "C2")), ["H9A", "H9B", "H9C"])


def test_an_edit_of_the_parent_of_a_group_leaves_the_row_of_x():
    """FREE takes C3 from the CH2 on C1, which then does not count C6 (1.82 A): C6, the X of a CH3, keeps C1 as its substituent."""
    c6 = CENTRE + 1.82 * TETRAHEDRON[1]
    head = [carbon("C1", CENTRE), *group(23, ["H1A", "H1B"]), carbon("C2", CENTRE + 1.50 * TETRAHEDRON[0])]
    tail = [carbon("C6", c6), carbon("C9", c6 + 1.80 * unit(0.9, -0.1, 0.43)), *group(33, ["H9A", "H9B", "H9C"], u=-1.5)]
    atoms = head + [carbon("C3", CENTRE + 1.51 * TETRAHEDRON[2])] + tail
    like(built(atoms, ["FREE C1 C3"]), built(without_group(atoms, "C1"), ["FREE C1 C3"]), ["H9A", "H9B", "H9C"])


@pytest.mark.parametrize("edit", [(), ("FREE C1 C3",)])
def test_a_substituent_that_is_the_nearest_in_the_row_of_x_is_taken(edit):
    """X = C6 has four neighbours, the nearest the C1 of a CH (with the FREE, of a CH2) that does not count it: the CH3 on C9 is staggered
    on C1, not on the next nearest."""
    c6 = CENTRE + 1.84 * TETRAHEDRON[1]

    def at(angle, turn):
        back = -TETRAHEDRON[1]
        p = unit(*np.cross(back, [0.3, 0.2, 0.9]))
        q = np.cross(back, p)
        a = np.radians(angle)
        return np.cos(a) * back + np.sin(a) * (np.cos(turn) * p + np.sin(turn) * q)

    rest = [carbon("C6", c6), carbon("C9", c6 + 1.87 * at(109.5, 0.7)), *group(33, ["H9A", "H9B", "H9C"], u=-1.5),
            carbon("C10", c6 + 1.86 * at(100.0, 3.14)), carbon("C11", c6 + 1.88 * at(118.0, 4.69))]
    if edit:
        head = [carbon("C1", CENTRE), *group(23, ["H1A", "H1B"]), *CH_PARENT[1:3]]
    else:
        head = [carbon("C1", CENTRE), *group(13, ["H1"]), *CH_PARENT[1:]]
    atoms = head + rest
    like(built(atoms, edit), built(without_group(atoms, "C1"), edit), ["H9A", "H9B", "H9C"])


# ------------------------------------------------------------------ the groups that turn about a bond (AFIX 7, 8)

def about_the_bond(centre, x, names, d=0.96, mn=7):
    """AFIX `mn` hydrogen atoms tetrahedral on `centre` about the bond to `x`."""
    axis = unit(*(x - centre))
    p = unit(*np.cross(axis, [0.3, 0.2, 0.9]))
    q = np.cross(axis, p)
    c, s = np.cos(np.radians(109.5)), np.sin(np.radians(109.5))
    sites = [centre + d * (c * axis + s * (np.cos(a) * p + np.sin(a) * q)) for a in (0.3, 2.4, 4.5)]
    return group(mn, names, [site / CELL for site in sites], u=-1.5)


def turning_group(mn=7, x=CENTRE + 1.48 * TETRAHEDRON[0], metal=None):
    """C1 with a group about its bond to C2, a copper atom at `metal` A."""
    atoms = [carbon("C2", x), carbon("C1", CENTRE), *about_the_bond(CENTRE, x, ["H1A", "H1B", "H1C"], mn=mn)]
    return atoms + ([] if metal is None else [line("CU1", 4, CENTRE + metal * TETRAHEDRON[2])])


def turns(model):
    """(the constraint of the group, the atoms named by model.idle_torsions)."""
    groups = [c for c in model.constraints if type(c).__name__.startswith("rigid_")]
    assert len(groups) == 1
    return groups[0], [model.ins.atoms[i].label for i in model.idle_torsions]


@pytest.mark.parametrize("mn", [7, 8])
@pytest.mark.parametrize("edit, far", [(("CONN 0 C1",), False), ((), True)])
def test_a_group_on_a_parent_without_a_bond_is_not_turned(mn, edit, far):
    x = CENTRE + (3.5 if far else 1.48) * TETRAHEDRON[0]
    group_, idle = turns(built(turning_group(mn, x), edit))
    assert type(group_).__name__ == "rigid_riding_group_without_axis" and group_.sizeable == (mn == 8)
    assert idle == ["H1A"]


def test_a_bind_of_parts_gives_the_bond_that_a_group_turns_about():
    atoms = turning_group()
    atoms = ["PART 2", atoms[0], "PART 0", "PART 1", *atoms[1:], "PART 0"]
    model = built(atoms, ["BIND 1 2"])
    group_, idle = turns(model)
    assert model.ins.atoms[group_.pivot_neighbour].label == "C2" and not idle and not model.unsupported
    assert turns(built(atoms))[1] == ["H1A"]                       # without the BIND, C1 is bonded to nothing


def test_the_bond_of_a_turning_group_that_another_group_does_not_count_is_taken():
    """The CH of C1 does not count C9 (1.83 A), whose AFIX 7 turns about its bond to C1."""
    c9 = CENTRE + 1.83 * TETRAHEDRON[1]
    atoms = [CH_PARENT[0], *group(13, ["H1"]), *CH_PARENT[1:], carbon("C9", c9),
             *about_the_bond(c9, CENTRE, ["H9A", "H9B", "H9C"])]
    group_, idle = turns(built(atoms))
    assert group_.pivot_neighbour == 0 and not idle


@pytest.mark.parametrize("other, pattern", [
    ("group atom, two others", "where the nearest atom bonded to it that is not F is C9 of the group"),
    ("as near", "where the two nearest atoms bonded to it that are not F, C2 and C9, are within 0.01 A of the same distance"),
])
def test_an_edit_that_leaves_no_bond_to_turn_about_says_why(other, pattern):
    """The row of C1 is edited (FREE of the copper atom); takanawa then has no one atom to turn about."""
    atoms = turning_group(metal=2.2)
    if other == "group atom, two others":
        atoms[atoms.index("AFIX 0")] = carbon("C9", CENTRE + 1.0 * TETRAHEDRON[1]) + "\nAFIX 0"
        atoms.append(carbon("C3", CENTRE + 1.6 * TETRAHEDRON[3]))
    else:
        atoms.append(carbon("C9", CENTRE + 1.485 * TETRAHEDRON[1]))
    model = built(atoms, ["FREE C1 CU1"])
    assert any(pattern in message for message in model.unsupported), model.unsupported


def run_job(tmp_path, atoms, controls, cycles=2, threads=1, flags=None):
    """takanawa on `atoms` with L.S. and MORE 3, on the data of the model; (name.lst, the screen)."""
    ins = text(atoms, controls).replace("L.S. 0", "L.S. %d\nMORE 3" % cycles)
    xs = build.build(ins).xray_structure
    data = xs.structure_factors(d_min=0.9, algorithm="direct").f_calc().as_intensity_array()
    lines = ["%4d%4d%4d%8.2f%8.2f" % (*h, v, v * 0.02 + 1.0) for h, v in zip(data.indices(), data.data() * (1000.0 / data.data().as_numpy_array().max()))]
    (tmp_path / "x.ins").write_text(ins)
    (tmp_path / "x.hkl").write_text("\n".join(lines) + "\n   0   0   0    0.00    0.00\n")
    screen = io.StringIO()
    job.run(str(tmp_path / "x"), threads=threads, stream=screen, flags=flags)
    return (tmp_path / "x.lst").read_text(), screen.getvalue()


@pytest.mark.parametrize("mn, parameters", [(7, 10), (8, 11)])
def test_the_torsion_angle_that_nothing_moves_is_counted_and_listed(tmp_path, mn, parameters):
    """C1 and C2: 8 parameters and OSF, the torsion angle, and with AFIX 8 the distance."""
    lst, screen = run_job(tmp_path, turning_group(mn), ["CONN 0 C1"])
    assert " %d /     %d parameters" % (parameters, parameters) in lst, screen
    rows = [" ".join(row.split()) for row in lst.splitlines() if " tors H1A" in row]
    assert rows and all(row.endswith("0.00000 9.99999 0.000 tors H1A") for row in rows)


def fluorine(name, position):
    return line(name, 5, position)


@pytest.mark.parametrize("form, axis", [("F nearer, not in the group", "C2"), ("F only", None), ("F of the group nearer", "C2")])
def test_a_fluorine_atom_is_never_turned_about(form, axis):
    """With the row of C1 edited (FREE of the copper atom): SHELXL passes over F, in the group and outside it."""
    cu = line("CU1", 4, CENTRE + 2.2 * TETRAHEDRON[2])
    if form == "F of the group nearer":
        x = CENTRE + 1.50 * TETRAHEDRON[0]
        cf3 = [row.replace(" 2 ", " 5 ") for row in about_the_bond(CENTRE, x, ["F1A", "F1B", "F1C"], d=1.33)]
        atoms = [carbon("C2", x), carbon("C1", CENTRE), *cf3, cu]
    else:
        atoms = turning_group(metal=2.2) + [fluorine("F1", CENTRE + 1.33 * TETRAHEDRON[1])]
        if form == "F only":
            atoms = [a for a in atoms if not a.startswith("C2 ")]
    model = built(atoms, ["FREE C1 CU1"])
    assert not model.unsupported
    group_, idle = turns(model)
    if axis is None:
        assert idle and type(group_).__name__ == "rigid_riding_group_without_axis"
    else:
        assert not idle and model.ins.atoms[group_.pivot_neighbour].label == axis


# ------------------------------------------------------------------ two bonds of one length, and the atoms that are not turned about

# (C2 and C3, and their substituents C4 and C5, are mirror images in the plane y = 1/2: the two bonds of C1 are as long, and the two
# calculations of their lengths differ in the last place)
TIED = {"C2": "0.5 0.56425 0.57085", "C3": "0.5 0.43575 0.57085", "C4": "0.5 0.61565 0.66531", "C5": "0.5 0.38435 0.66531"}


def tied(order, hfix):
    """C1 with a =CH2 (AFIX or HFIX 93) between C2 and C3, written in `order`."""
    group_ = [] if hfix else ["AFIX 93", "H1A 2 0 0 0 11 -1.2", "H1B 2 0 0 0 11 -1.2", "AFIX 0"]
    atoms = ["C1 1 0.5 0.5 0.5 11 0.05", *group_, *("%s 1 %s 11 0.05" % (name, TIED[name]) for name in (*order, "C4", "C5"))]
    return "\n".join(["TITL tied", "CELL 0.71073 14.63 19.455 10.586 90 90 90", "ZERR 1 0 0 0 0 0 0", "LATT -1", "SFAC C H",
                      "UNIT 8 8", *(["HFIX 93 C1"] if hfix else []), "L.S. 0", "FVAR 1.0", *atoms, "HKLF 4", "END", ""])


@pytest.mark.parametrize("hfix", [False, True])
@pytest.mark.parametrize("order", [("C2", "C3"), ("C3", "C2")])
def test_a_ch2_between_two_bonds_of_one_length_takes_one_of_them(order, hfix):
    """It was given the X of each of the two calculations, and stopped with `bad connectivity`."""
    model = build.build(tied(order, hfix))
    xs = model.xray_structure
    reparametrisation = smtbx_constraints.reparametrisation(xs, model.constraints, model.connectivity_table(),
                                                            temperature=model.temperature)
    reparametrisation.linearise()
    reparametrisation.store()
    # the H atoms of the =CH2 face away from C3 or, mirrored, from C2: which of two bonds of one length is taken rests on the rounding
    y = sorted(round(float(site[1]), 3) for site, a in zip(xs.sites_frac(), model.ins.atoms) if a.name.upper().startswith("H"))
    assert y in ([0.499, 0.542], [0.458, 0.501])


def hydrogen(name, position):
    return line(name, 2, position)


@pytest.mark.parametrize("others, axis", [(("H",), None), (("C", "H"), "C2"), (("F", "H"), None)])
def test_a_hydrogen_atom_is_never_turned_about(others, axis):
    """AFIX 7 on C1, which a free H atom is bonded to, and what `others` says: of H and F atoms only, the group is not turned.  With
    an F atom, which SHELXL turns it about for some orders of the atoms, takanawa says so."""
    x = CENTRE + 1.48 * TETRAHEDRON[0]
    far = CENTRE + 4.0 * TETRAHEDRON[0]
    atoms = [carbon("C2", x if "C" in others else far), carbon("C1", CENTRE), *about_the_bond(CENTRE, x, ["H1A", "H1B", "H1C"]),
             hydrogen("H4", CENTRE + 1.0 * TETRAHEDRON[1])]
    if "F" in others:
        atoms.append(fluorine("F1", CENTRE + 1.33 * TETRAHEDRON[2]))
    model = built(atoms)
    group_, idle = turns(model)
    warned = ["takanawa does not turn the group, SHELXL may turn it about the bond to F1" in w for w in model.axis_warnings]
    assert warned == ([True] if others == ("F", "H") else [])
    if axis is None:
        assert idle and type(group_).__name__ == "rigid_riding_group_without_axis"
    else:
        assert not idle and model_label(atoms, group_.pivot_neighbour) == axis


def model_label(atoms, k):
    return [a.split()[0] for a in atoms if not a.startswith("AFIX")][k]


def with_a_lost_bond(name, distance, sfac):
    """The CH of C1 does not count C9 (1.83 A), the parent of an AFIX 7, which has `name` at `distance` too."""
    c9 = CENTRE + 1.83 * TETRAHEDRON[1]
    return [CH_PARENT[0], *group(13, ["H1"]), *CH_PARENT[1:], carbon("C9", c9), *about_the_bond(c9, CENTRE, ["H9A", "H9B", "H9C"]),
            line(name, sfac, c9 + distance * unit(1, 1, 1))]


@pytest.mark.parametrize("name, distance, sfac", [("CU1", 2.2, 4), ("F1", 1.35, 5)])
def test_a_nearer_bond_that_another_group_does_not_count_is_not_passed_over(name, distance, sfac):
    """SHELXL turns about C9-C1, not about the bond to Cu or F that is left of smtbx's row: takanawa does not choose."""
    with pytest.raises(ValueError, match="AFIX 7 .*C9 must be bonded to exactly one other atom"):
        built(with_a_lost_bond(name, distance, sfac))


def test_a_further_bond_that_another_group_does_not_count_changes_nothing():
    atoms = with_a_lost_bond("C8", 1.50, 1)
    group_, idle = turns(built(atoms))
    assert model_label(atoms, group_.pivot_neighbour) == "C8" and not idle


def boron_hydride():
    """B as a carbon atom: C1 with a BH (AFIX 153) and five neighbours, one of them, C7, the parent of a CH that does not count C1."""
    c7 = CENTRE + 1.95 * unit(0.1, 0.2, 1.0)
    around = [carbon("C%d" % (k + 2), CENTRE + 1.55 * unit(*v)) for k, v in enumerate(
        [(1, 0, 0), (-0.5, 0.87, 0), (-0.5, -0.87, 0), (0.6, 0.2, -0.77)])]
    return [carbon("C1", CENTRE), *group(153, ["H1"]), *around, carbon("C7", c7), *group(13, ["H7"]),
            carbon("C8", c7 + 1.50 * unit(1, 0.2, 0.3)), carbon("C9", c7 + 1.51 * unit(-1, 0.3, 0.3)),
            carbon("C10", c7 + 1.50 * unit(0.1, -1, 0.5))]


def test_the_five_bonds_of_a_bh_stay_where_another_group_does_not_count_one():
    """Without the CH on C7 the BH has its five bonds in smtbx's row; with it the H atom is at the same place."""
    atoms = boron_hydride()
    like(built(atoms), built(without_group(atoms, "C7")), ["H1"])


# ------------------------------------------------------------------ the groups that SHELXL turns about another bond: takanawa's, and a warning


def oxygens_about_the_bond(centre, x):
    """Three O atoms of an AFIX 7 group at 1.45 A from the atom at `centre`, about its bond to `x` (an SO3 written as such a group)."""
    return [row.replace(" 2 ", " 3 ").replace("-1.5", "0.05") for row in about_the_bond(centre, x, ["O1", "O2", "O3"], d=1.45)]


def sulfonate(extra=(), about=1.77):
    """S1 with a C atom at `about` A and the three O atoms of its AFIX 7 group at 1.45 A."""
    x = CENTRE + about * TETRAHEDRON[0]
    return [carbon("C2", x), line("S1", 6, CENTRE), *oxygens_about_the_bond(CENTRE, x), *extra]


def test_a_group_atom_nearer_than_the_bond_that_takanawa_turns_about_is_warned_of():
    """SHELXL turns about the nearest atom that is no H and no F, here an O of the group; takanawa about S-C, as before."""
    model = built(sulfonate())
    group_, idle = turns(model)
    assert model.ins.atoms[group_.pivot_neighbour].label == "C2" and not idle and not model.unsupported
    (warning,) = model.axis_warnings
    assert warning.startswith("Warning: AFIX 7 on S1 (line ") and "\n" not in warning
    assert "takanawa turns the group about the bond to C2, SHELXL about the bond to O" in warning
    assert warning.endswith("the results may differ from SHELXL's")


def test_a_group_atom_as_near_as_the_bond_that_takanawa_turns_about_is_warned_of():
    model = built(sulfonate(about=1.4505))
    (warning,) = model.axis_warnings
    assert "SHELXL about the bond to O" in warning


def test_the_warning_is_printed_and_the_group_is_refined_about_takanawas_bond(tmp_path):
    lst, screen = run_job(tmp_path, sulfonate(), [], cycles=3)
    assert "takanawa turns the group about the bond to C2" in lst and "takanawa turns the group about the bond to C2" in screen
    assert " tors O1" in lst


def test_a_cf3_group_is_turned_about_the_same_bond_and_not_warned_of():
    x = CENTRE + 1.50 * TETRAHEDRON[0]
    cf3 = [row.replace(" 2 ", " 5 ") for row in about_the_bond(CENTRE, x, ["F1A", "F1B", "F1C"], d=1.33)]
    model = built([carbon("C2", x), carbon("C1", CENTRE), *cf3])
    group_, idle = turns(model)
    assert model.ins.atoms[group_.pivot_neighbour].label == "C2" and not idle and not model.axis_warnings


def test_a_group_on_a_parent_bonded_to_f_only_is_turned_as_before_and_warned_of():
    """SHELXL turns a group whose parent has no bond but to F atoms only for some orders of the atoms in the file."""
    x = CENTRE + 1.33 * TETRAHEDRON[0]
    model = built([fluorine("F1", x), carbon("C1", CENTRE), *about_the_bond(CENTRE, x, ["H1A", "H1B", "H1C"])])
    group_, idle = turns(model)
    assert model.ins.atoms[group_.pivot_neighbour].label == "F1" and not idle
    (warning,) = model.axis_warnings
    assert "takanawa turns the group about the bond to F1, SHELXL may not turn it" in warning


@pytest.mark.parametrize("others, warned", [(1, True), (2, False)])
def test_an_edited_parent_with_a_group_atom_nearest_takes_the_one_other_bond(others, warned):
    """FREE of the copper atom edits the row of S1: with C2 the only bonded atom that is not of the group, it is turned about that, with
    a warning; with C3 too (further than the O atoms), takanawa stops."""
    atoms = sulfonate([line("CU1", 4, CENTRE + 2.2 * TETRAHEDRON[2])])
    if others == 2:
        atoms.append(carbon("C3", CENTRE + 1.8 * TETRAHEDRON[3]))
    model = built(atoms, ["FREE S1 CU1"])
    if warned:
        group_, idle = turns(model)
        assert model.ins.atoms[group_.pivot_neighbour].label == "C2" and not idle and not model.unsupported
        assert "SHELXL about the bond to O" in model.axis_warnings[0]
    else:
        assert any("of the group" in message for message in model.unsupported) and not model.axis_warnings


# ------------------------------------------------------------------ parents that are H atoms, and bonds to H atoms only


def turning_on(model):
    """[(parent, the atom turned about)] of the groups that turn about a bond, by their names."""
    name = [a.name.upper() for a in model.ins.atoms]
    xs = model.xray_structure
    smtbx_constraints.reparametrisation(xs.deep_copy_scatterers(), model.constraints, model.connectivity_table(),
                                        temperature=model.temperature).linearise()
    return [(name[c.pivot], name[c.pivot_neighbour]) for c in model.constraints if hasattr(c, "pivot_neighbour_op")]


def test_a_group_whose_parent_is_a_free_h_atom_turns_as_before():
    x = CENTRE + 1.48 * TETRAHEDRON[0]
    h4 = CENTRE + 1.0 * TETRAHEDRON[1]
    model = built([carbon("C2", x), carbon("C1", CENTRE), hydrogen("H4", h4), *about_the_bond(h4, CENTRE, ["H1A", "H1B"])])
    assert turning_on(model) == [("H4", "C1")]
    assert not model.axis_warnings and not model.idle_torsions and not model.unsupported


def test_the_two_halves_of_a_methyl_written_as_two_groups_are_on_one_carbon():
    """AFIX 7 in PART 1 and again in PART 2: the parent of the second is C1, not the last H atom of the first."""
    x = CENTRE + 1.48 * TETRAHEDRON[0]
    halves = [about_the_bond(CENTRE, x, names) for names in (["H1A", "H1B", "H1C"], ["H1D", "H1E", "H1F"])]
    model = built([carbon("C2", x), carbon("C1", CENTRE), "PART 1", *halves[0], "PART 2", *halves[1], "PART 0"])
    assert turning_on(model) == [("C1", "C2"), ("C1", "C2")]
    assert not model.axis_warnings and not model.idle_torsions and not model.unsupported


def test_a_group_of_f_atoms_after_the_h_atom_of_another_group_stops():
    """AFIX 7 whose parent is the H atom of an AFIX 13: stopped with the words for a parent without a bond, as before."""
    cf3 = [row.replace(" 2 ", " 5 ") for row in about_the_bond(CENTRE, CENTRE + TETRAHEDRON[0], ["F1A", "F1B", "F1C"], d=1.33)]
    with pytest.raises(ValueError, match=r"H1 must be bonded to exactly one other atom, found \[\]"):
        built([carbon("C1", CENTRE), "AFIX 13", "H1   2 0 0 0 11.0 -1.2", *cf3])


def group_beside_h(parent, element, sfac, d, hydrogens=1):
    """`parent` with three `element` atoms of an AFIX 7 group about its bond to the first of the free H atoms after them."""
    at = [CENTRE + 0.98 * TETRAHEDRON[0], CENTRE + 0.98 * unit(-1, -0.2, -0.1)]
    names = ["%s%d" % (element, k) for k in (1, 2, 3)]
    rows = [row.replace(" 2 ", " %d " % sfac).replace("-1.5", "0.05") for row in about_the_bond(CENTRE, at[0], names, d=d)]
    return [parent, *rows, *(hydrogen("H%d" % (k + 1), p) for k, p in enumerate(at[:hydrogens]))]


@pytest.mark.parametrize("parent, element, sfac, d", [("C1", "S", 6, 1.76), ("S1", "O", 3, 1.45)])
def test_a_group_on_a_parent_bonded_to_h_only_besides_is_turned_about_it_and_warned_of(parent, element, sfac, d):
    """CHCl3 (here with S for Cl) or HSO3 written as AFIX 7: SHELXL turns about an atom of the group, takanawa about the H atom."""
    atom_ = carbon(parent, CENTRE) if parent[0] == "C" else line(parent, 6, CENTRE)
    model = built(group_beside_h(atom_, element, sfac, d))
    assert turning_on(model) == [(parent, "H1")] and not model.idle_torsions and not model.unsupported
    (warning,) = model.axis_warnings
    assert "takanawa turns the group about the bond to H1, SHELXL about the bond to %s" % element in warning


@pytest.mark.parametrize("hydrogens, found", [(0, r"\[\]"), (2, r"\[\('H1', 'x,y,z'\), \('H2', 'x,y,z'\)\]")])
def test_a_group_of_heavy_atoms_stops_without_one_bond_outside_it(hydrogens, found):
    with pytest.raises(ValueError, match="C1 must be bonded to exactly one other atom, found " + found):
        built(group_beside_h(carbon("C1", CENTRE), "S", 6, 1.76, hydrogens))


def test_a_group_of_f_atoms_beside_a_free_h_atom_is_not_turned():
    """CHF3 written as AFIX 7: SHELXL does not turn it either."""
    model = built(group_beside_h(carbon("C1", CENTRE), "F", 5, 1.33))
    group_, idle = turns(model)
    assert type(group_).__name__ == "rigid_riding_group_without_axis" and idle == ["F1"] and not model.axis_warnings


def test_a_bond_that_another_group_does_not_count_is_left_out_where_it_is_further_by_little():
    """S9 at 1.825 A and C1, which the CH of C1 does not count, at 1.83 A from C9: the group turns about S9."""
    atoms = with_a_lost_bond("S9", 1.825, 6)
    model = built(atoms)
    group_, idle = turns(model)
    assert model_label(atoms, group_.pivot_neighbour) == "S9" and not idle and not model.axis_warnings
