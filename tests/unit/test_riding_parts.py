"""Riding hydrogen atoms on a parent that bonds to the atoms of two or more PARTs (docs/findings/cif-inputs.md, 2.1 and 3): a group in PART n
counts the bonds to the atoms of PART 0 and PART n, a group in PART 0 those to the atoms of PART 0 and of the lowest PART, and a BIND of
two PART numbers adds the PART that it links; the groups whose count the PARTs do not change are taken as they were, and the others that
were not compared are refused; the substituent of X that a CH3 or =CH2 is oriented by.  Nothing here needs shelxl
(tests/shelxl/test_cif_inputs.py compares it)."""
import numpy as np
import pytest
import smtbx.utils

from takanawa.shelx import bonds, build, hgeom, hydrogens, insfile, policy
from scitbx.matrix import col

CELL = 12.0
TETRAHEDRON = [np.array(v) / np.sqrt(3) for v in ((1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1))]


def atom(name, part, vector, sof="11.0", distance=1.52):
    f = (np.array([6.0, 6.0, 6.0]) + distance * vector) / CELL
    return "PART %d\n%-4s 1 %.6f %.6f %.6f %s 0.05" % (part, name, *f, sof)


def sof_of(part):
    return "11.0" if not part else "21.0"


def group(names, part, m=2):
    """A group of hydrogen atoms in PART `part` without coordinates (AFIX m3)."""
    return ["PART %d" % part, "AFIX %d3" % m] + ["%-4s 2 0 0 0 %s -1.2" % (n, sof_of(part)) for n in names] + ["AFIX 0"]


def text(groups, partners, parent_part=0, binds=()):
    """C3 (PART `parent_part`) at the middle of the cell; `partners`: (name, PART, a vertex of the tetrahedron[, distance]); `groups`: lines;
    `binds`: BIND lines."""
    lines = ["TITL parts", "CELL 0.71073 %g %g %g 90 90 90" % ((CELL,) * 3), "ZERR 1 0 0 0 0 0 0", "LATT -1", "SFAC C H", "DISP C 0 0 0",
             "DISP H 0 0 0", "UNIT 8 8", *binds, "L.S. 0", "WGHT 0.1", "FVAR 1.0 0.5 0.5 0.5",
             atom("C3", parent_part, np.zeros(3))]
    for g in groups:
        lines += g
    lines += [atom(name, part, TETRAHEDRON[k] if isinstance(k, int) else k, sof_of(part), *distance) for name, part, k, *distance in partners]
    return "\n".join(lines + ["PART 0", "HKLF 4", "END", ""])


CHAIN = [("C2", 0, 0), ("C4A", 1, 1), ("C4B", 2, 2)]


def labels(model, neighbours):
    return sorted(model.ins.atoms[t[2]].label for t in neighbours)


@pytest.mark.parametrize("parts", [(1, 2), (-1, -2), (1, 3), (-2, 1)])
def test_each_group_counts_the_bonds_to_the_atoms_of_part_0_and_its_own_part(parts):
    """C3 in PART 0 bonds to C2, C4A and C4B: the CH2 group of PART a has C2 and C4A, that of PART b has C2 and C4B (without this the
    group had three bonds, as BAD AFIX)."""
    a, b = parts
    chain = [("C2", 0, 0), ("C4A", a, 1), ("C4B", b, 2)]
    model = build.build(text([group(["H3A", "H3B"], a), group(["H3C", "H3D"], b)], chain))
    heavy = hydrogens.HeavyAtoms(model)
    c3 = next(a_.index for a_ in model.ins.atoms if a_.label == "C3")
    assert labels(model, heavy.neighbours(c3, 2, a)) == ["C2", "C4A"]
    assert labels(model, heavy.neighbours(c3, 2, b)) == ["C2", "C4B"]
    assert labels(model, heavy.neighbours(c3, 2)) == ["C2", "C4A", "C4B"]
    assert [heavy.group_part(g.atoms) for g in model.afix_groups if g.pivot == c3] == [a, b]


def test_only_a_group_of_one_part_leaves_the_other_part_alone():
    """The bond to the atom of PART 2 is the business of nobody here: pruning does not take it from the table (the other atom's group,
    if it has one, needs it, and smtbx leaves it out of the PART 1 group itself), and smtbx raises no InvalidConstraint."""
    model = build.build(text([group(["H3A", "H3B"], 1)], CHAIN))
    table = model.connectivity_table().pair_asu_table.extract_pair_sym_table(
        skip_j_seq_less_than_i_seq=False, all_interactions_from_inside_asu=True)
    index = {a.label: a.index for a in model.ins.atoms}
    names = {k: label for label, k in index.items()}
    assert sorted(names[j] for j in table[index["C3"]].keys()) == ["C2", "C4A", "C4B", "H3A", "H3B"]
    assert sorted(names[j] for j in table[index["C4B"]].keys()) == ["C3"]


def test_a_third_bond_in_part_0_is_a_bad_afix_that_names_every_bond_of_the_parent():
    """C3 has C2 and CX in PART 0 and C4A in PART 1 for the group of PART 1; shelxl's text names the bonds of all the PARTs, nearest
    first (tests/shelxl/test_cif_inputs.py)."""
    chain = [("C2", 0, 0), ("C4A", 1, 1), ("C4B", 2, 2), ("CX", 0, 3)]
    with pytest.raises(insfile.ShelxMessages) as raised:
        build.build(text([group(["H3A", "H3B"], 1)], chain))
    first = str(raised.value.messages[0])
    assert first.startswith("BAD AFIX  23  CONNECTIVITY OR PART NUMBERS: C3 BONDS TO ")
    assert sorted(first.split("BONDS TO ")[1].split()) == ["C2", "C4A^a", "C4B^b", "CX"]


@pytest.mark.parametrize("distance,place", [(1.40, 0), (1.95, -1)])
def test_the_bond_of_another_part_is_named_wherever_it_is_in_the_order(distance, place):
    """The distance order of the names: the bond to the atom of PART 2 at 1.40 A comes first, at 1.95 A (too long to count in PART 0) it
    is named all the same, last (tests/shelxl/test_cif_inputs.py)."""
    chain = [("C2", 0, 0), ("C4A", 1, 1), ("C4B", 2, 2, distance), ("CX", 0, 3)]
    with pytest.raises(insfile.ShelxMessages) as raised:
        build.build(text([group(["H3A", "H3B"], 1)], chain))
    names = str(raised.value.messages[0]).split("BONDS TO ")[1].split()
    assert sorted(names) == ["C2", "C4A^a", "C4B^b", "CX"] and names[place] == "C4B^b"


def lowest(parts, partners, m=2, bonds_of=("C2", "C4A", "C4B")):
    """The neighbours that a group in PART 0 counts, and the conformer that its hydrogen atoms take."""
    names = ["H3A", "H3B"] if m == 2 else ["H3A", "H3B", "H3C"]
    model = build.build(text([group(names, 0, m)], partners))
    heavy = hydrogens.HeavyAtoms(model)
    c3 = next(a.index for a in model.ins.atoms if a.label == "C3")
    return labels(model, heavy.neighbours(c3, m, 0)), sorted(set(model.riding_conformers.values()))


@pytest.mark.parametrize("parts,counted", [((1, 2), "C4A"), ((2, 1), "C4B"), ((2, 3), "C4A"), ((3, 2), "C4B"),
                                           # the atoms of a negative PART are not counted when a PART is positive
                                           ((-1, 2), "C4B"), ((2, -1), "C4A"), ((1, -2), "C4A")])
def test_a_group_of_part_0_counts_the_bonds_of_part_0_and_of_the_lowest_part(parts, counted):
    """SHELXL takes the bonds to the atoms of PART 0 and of the PART of the lowest number, whichever atom is nearer or comes first
    (tests/shelxl/test_cif_inputs.py).  C2 is in PART 0; the bond to the atom of the lowest PART is the longer one."""
    a, b = parts
    partners = [("C2", 0, 0), ("C4A", a, 1, 1.45), ("C4B", b, 2, 1.59)]
    names, conformers = lowest(parts, partners)
    assert names == sorted(["C2", counted]) and conformers == [min(p for p in parts if p > 0)]


def test_a_group_of_part_0_counts_every_bond_where_no_bonded_part_is_positive():
    """No positive PART among the bonds (PART -1 and -2): shelxl counts them all (BAD AFIX for the CH2 group with three bonds), and the
    names of the atoms of a negative PART carry the letter of the PART."""
    names, conformers = lowest(None, [("C4A", -1, 1), ("C4B", -2, 2)])
    assert names == ["C4A", "C4B"] and conformers == []
    with pytest.raises(insfile.ShelxMessages) as raised:
        build.build(text([group(["H3A", "H3B"], 0)], [("C2", 0, 0), ("C4A", -1, 1), ("C4B", -2, 2)]))
    assert sorted(str(raised.value.messages[0]).split("BONDS TO ")[1].split()) == ["C2", "C4A^a", "C4B^b"]


def test_a_group_of_part_0_counts_the_bonds_of_one_part_whichever_it_is():
    """With one PART among the bonds nothing is chosen: the group counts them all, and keeps the conformer of its own atoms."""
    names, conformers = lowest(None, [("C2", 0, 0), ("C4A", 3, 1)])
    assert names == ["C2", "C4A"] and conformers == []


def test_bad_connectivity_names_the_bonds_that_the_group_counts_only():
    """The text of a CH3 on a parent with a third bond, in PART n and in PART 0: shelxl names the bonds it counts (BAD AFIX names all)."""
    for part, expected in ((1, ["C2", "C4A^a"]), (0, ["C2", "C4A^a"])):
        with pytest.raises(insfile.ShelxMessages) as raised:
            build.build(text([group(["H3A", "H3B", "H3C"], part, 3)], CHAIN))
        message = str(raised.value.messages[0])
        assert message.startswith("BAD CONNECTIVITY OR GEOMETRY FOR AFIX: C3 BONDS TO ")
        assert sorted(message.split("BONDS TO ")[1].split()) == expected


@pytest.mark.parametrize("m,n,part", [(13, 7, 1), (13, 7, 0), (14, 8, 2), (14, 7, 0), (15, 3, 1)])
def test_the_groups_of_an_afix_that_was_not_compared_are_refused_on_a_parent_of_two_parts(m, n, part):
    """The groups that refine their torsion angle and the others that were not compared stop with a message that names them."""
    with pytest.raises(policy.Refused, match=r"has not verified the riding hydrogen atoms of C3 \(AFIX %d" % (10 * m + n)):
        build.build(text([["PART %d" % part, "AFIX %d" % (10 * m + n), "H3A 2 0.5 0.5 0.5 %s -1.5" % sof_of(part), "AFIX 0"]], CHAIN))


def test_the_afix_that_was_compared_is_taken_with_coordinates_too():
    build.build(text([["PART 1", "AFIX 133", "H3A 2 0.55 0.56 0.57 21.0 -1.5", "H3B 2 0.45 0.56 0.57 21.0 -1.5",
                       "H3C 2 0.50 0.45 0.57 21.0 -1.5", "AFIX 0"]], [("C4A", 1, 1), ("C4B", 2, 2)]))


def test_a_group_in_part_0_on_a_parent_of_one_part_is_as_it_was():
    model = build.build(text([group(["H3A", "H3B"], 0)], [("C2", 0, 0), ("C4A", 1, 1)]))
    assert hydrogens.HeavyAtoms(model).group_part(model.afix_groups[0].atoms) == 0
    assert not model.riding_conformers


BIND = ["BIND 1 2"]


def test_a_bind_adds_the_linked_part_to_the_bonds_that_a_group_counts():
    """A CH2 on a parent whose two bonds are in PART 1 and PART 2: shelxl takes it with `BIND 1 2` (both bonds count, whichever PART its
    hydrogen atoms are in) and stops with `BAD AFIX` without it (tests/shelxl/test_cif_inputs.py)."""
    partners = [("C4A", 1, 1), ("C4B", 2, 2)]
    with pytest.raises(insfile.ShelxMessages, match="BAD AFIX  23"):
        build.build(text([group(["H3A", "H3B"], 1)], partners))
    model = build.build(text([group(["H3A", "H3B"], 1), group(["H3C", "H3D"], 2)], partners, binds=BIND))
    heavy = hydrogens.HeavyAtoms(model)
    c3 = next(a.index for a in model.ins.atoms if a.label == "C3")
    assert labels(model, heavy.neighbours(c3, 2, 1)) == labels(model, heavy.neighbours(c3, 2, 2)) == ["C4A", "C4B"]
    assert sorted(set(model.riding_conformers.values())) == [0]         # the conformer that makes smtbx count every bond


def test_a_bind_does_not_link_through_a_third_part_and_is_not_taken_where_it_cannot_be_matched():
    partners = [("C2", 0, 0), ("C4A", 1, 1), ("C4C", 3, 2)]
    # BIND 1 2 and BIND 2 3: PART 3 is not linked to PART 1 (shelxl takes the group: two bonds)
    model = build.build(text([group(["H3A", "H3B"], 1)], partners, binds=["BIND 1 2", "BIND 2 3"]))
    assert not model.riding_conformers
    # BIND 1 3 adds PART 3 to the group in PART 1: three bonds, shelxl stops with BAD AFIX
    with pytest.raises(insfile.ShelxMessages, match="BAD AFIX  23"):
        build.build(text([group(["H3A", "H3B"], 1)], partners, binds=["BIND 1 3"]))
    # a BIND that adds a PART but not all the PARTs of the parent cannot be had from smtbx's conformers
    with pytest.raises(policy.Refused, match="a BIND adds a PART to those it counts, but not all the PARTs of the parent"):
        build.build(text([group(["H3A", "H3B"], 1)], [("C4A", 1, 0), ("C4B", 2, 1), ("C4C", 3, 2)], binds=BIND))


@pytest.mark.parametrize("bind,parts", [("BIND -1 -2", (-1, -2)), ("BIND 1 2", (-1, -2)), ("BIND -1 2", (1, 2))])
def test_a_bind_with_a_negative_part_is_refused_where_it_could_count(bind, parts):
    partners = [("C4A", parts[0], 1), ("C4B", parts[1], 2)]
    with pytest.raises(policy.Refused, match="negative"):
        build.build(text([group(["H3A", "H3B"], parts[0])], partners, binds=[bind]))


def raw_table(model):
    conformers, exclusions = bonds.indices_for_riding(model)
    return smtbx.utils.connectivity_table(model.xray_structure, conformer_indices=conformers, sym_excl_indices=exclusions)


def has_bond(model, table, a, b):
    index = {x.label: x.index for x in model.ins.atoms}
    pairs = table.pair_asu_table.extract_pair_sym_table(skip_j_seq_less_than_i_seq=False, all_interactions_from_inside_asu=True)
    return index[b] in pairs[index[a]].keys()


def test_prune_leaves_the_bond_of_another_part_that_is_far_alone():
    """C4B is 1.90 A from C3 (0.38 A more than the other bonds): counted over all the PARTs the bond would be one of the further ones
    that `prune` takes out of the table, and the group of PART 2 would lose it.  With the PARTs it is the bond of its own group: kept."""
    chain = [("C2", 0, 0), ("C4A", 1, 1), ("C4B", 2, 2, 1.90)]
    model = build.build(text([group(["H3A", "H3B"], 1), group(["H3C", "H3D"], 2)], chain))
    parts = [a.part for a in model.ins.atoms]
    table = raw_table(model)
    assert has_bond(model, table, "C3", "C4B")
    bonds.prune(model.afix_groups, table, parts)
    assert has_bond(model, table, "C3", "C4B") and has_bond(model, table, "C3", "C4A") and has_bond(model, table, "C3", "C2")
    without = raw_table(model)
    bonds.prune(model.afix_groups, without)         # an earlier caller: every PART counted, the bond of 1.90 A is one too many
    assert not has_bond(model, without, "C3", "C4B")


def test_group_part_of_a_group():
    assert bonds.group_part(None, [3]) == 0 and bonds.group_part([0, 0, 0, -2], [3, 4]) == -2


# ------------------------------------------------------------------ groups whose count the PARTs do not change, and the groups that were not compared

def rotating(part, names=("H3A", "H3B", "H3C"), m=13, n=7):
    return ["PART %d" % part, "AFIX %d%d" % (m, n)] + ["%-4s 2 0.5%d 0.56 0.57 %s -1.5" % (h, k, sof_of(part)) for k, h in enumerate(names)] + ["AFIX 0"]


@pytest.mark.parametrize("d4a,taken", [(1.60, True), (1.52, False), (1.45, False)])
def test_a_torsion_angle_is_taken_where_the_bond_it_counts_is_the_nearest_of_the_parent(d4a, taken):
    """A CH3 of PART 2 counts C2 (PART 0, 1.52 A) and not C4A (PART 1): SHELXL's refinement of the angle agrees with takanawa's where C4A
    is the farther one, and not where it is as near or nearer (tests/shelxl/test_cif_inputs.py)."""
    ins = text([rotating(2)], [("C2", 0, 0), ("C4A", 1, 1, d4a)])
    if taken:
        build.build(ins)
        return
    with pytest.raises(policy.Refused, match=r"AFIX 137.*bond of another PART is as near as the bond that the group counts"):
        build.build(ins)


def test_two_groups_of_one_parent_that_refine_the_same_parameter_are_refused():
    chain = [("C4A", 1, 0), ("C4B", 2, 1)]
    with pytest.raises(policy.Refused, match="two groups of one parent that refine the X-H distance or the torsion angle did not agree with SHELXL"):
        build.build(text([rotating(1), rotating(2, ("H4A", "H4B", "H4C"))], chain))
    # one group that refines the distance, with another that does not: taken
    build.build(text([group(["H3A", "H3B"], 1, 2), group(["H3C", "H3D"], 2, 2)], [("C2", 0, 0), ("C4A", 1, 1), ("C4B", 2, 2)]))
    two = [["PART 1", "AFIX 24", "H3A 2 0 0 0 21.0 -1.2", "H3B 2 0 0 0 21.0 -1.2", "AFIX 0"],
           ["PART 2", "AFIX 24", "H3C 2 0 0 0 21.0 -1.2", "H3D 2 0 0 0 21.0 -1.2", "AFIX 0"]]
    with pytest.raises(policy.Refused, match="two groups of one parent that refine"):
        build.build(text(two, [("C2", 0, 0), ("C4A", 1, 1), ("C4B", 2, 2)]))
    build.build(text(two[:1], [("C2", 0, 0), ("C4A", 1, 1), ("C4B", 2, 2)]))     # the one that refines the distance: taken


FAR = 1.95      # 0.55 A beyond the two bonds of an aromatic CH: no group counts it


@pytest.mark.parametrize("binds,far", [
    ([], [("C4A", 1, 2), ("C4B", 2, 3)]),
    (["BIND 1 2"], [("C4A", 1, 2), ("C4B", 2, 3)]),
    (["BIND 1 2"], [("C4A", 1, 2), ("C4B", 3, 3)]),          # the PARTs that BIND links are not all those of the parent
    ([], [("C4A", 1, 2), ("C4B", -1, 3)]),                   # PART 1 and PART -1 of one number
    (["BIND -1 -2"], [("C4A", -1, 2), ("C4B", -2, 3)]),      # a BIND with negative numbers, and atoms of negative PARTs
])
def test_bonds_that_no_part_counts_are_left_alone_whatever_the_parts_and_the_bind(binds, far):
    """The two bonds of 1.40 A of an aromatic CH are all that the group counts, with every PART in sight and with the BIND: the other
    atoms of the parent are 1.95 A away.  The group is taken as it was (it was refused where the PARTs or the BIND were ones that takanawa
    cannot match: they make no difference here)."""
    chain = [("C2", 0, 0, 1.40), ("C1", 0, 1, 1.40)] + [(name, part, k, FAR) for name, part, k in far]
    model = build.build(text([group(["H3A"], 0, 4)], chain, binds=binds))
    assert len(model.afix_groups[0].atoms) == 1


def test_the_part_and_the_negative_part_of_one_number_are_refused_where_a_bond_that_counts_is_left_out():
    chain = [("C2", 0, 0), ("C4A", 1, 1), ("C4B", -1, 2)]
    with pytest.raises(policy.Refused, match="atoms of PART n and PART -n of one number"):
        build.build(text([group(["H3A", "H3B"], 0)], chain))


def with_followers(partners):
    """The partners (name, PART, vertex, distance) with a follower <name>S of the same PART each (an =CH2 needs a substituent of X)."""
    out = []
    for name, part, k, distance in partners:
        position = distance * TETRAHEDRON[k]
        follower = position + 1.5 * (TETRAHEDRON[k] + 0.6 * TETRAHEDRON[(k + 1) % 4]) / np.linalg.norm(TETRAHEDRON[k] + 0.6 * TETRAHEDRON[(k + 1) % 4])
        length = float(np.linalg.norm(follower))
        out += [(name, part, k, distance), (name + "S", part, follower / length, length)]
    return out


def test_groups_that_count_different_bonds_of_part_0_are_refused_naming_the_other_group():
    """=CH2 in PART 1 and PART 2: the bond to C2 (PART 0, 1.42 A) is the nearer for PART 1 (C4A is at 1.50 A) and not for PART 2 (C4B is
    at 1.35 A): the bond to C2 is in the table of smtbx for both and the group of PART 2 would have two bonds (an InvalidConstraint)."""
    def ene(part, names):
        return ["PART %d" % part, "AFIX 93"] + ["%-4s 2 0 0 0 21.0 -1.2" % h for h in names] + ["AFIX 0"]
    groups = [ene(1, ("H3A", "H3B")), ene(2, ("H3C", "H3D"))]

    def chain(d2, da, db):
        return with_followers([("C2", 0, 0, d2), ("C4A", 1, 1, da), ("C4B", 2, 2, db)])
    with pytest.raises(policy.Refused, match=r"AFIX 93, line \d+, PART 2\).*the group of line \d+ counts a bond that this one does not"):
        build.build(text(groups, chain(1.42, 1.50, 1.35)))
    build.build(text(groups, chain(1.50, 1.42, 1.35)))       # neither counts C2: taken
    build.build(text(groups, chain(1.30, 1.42, 1.35)))       # both count C2: taken


# ------------------------------------------------------------------ the substituent of X that a group is oriented by

def substituent(name, part, distance, torsion):
    """The substituent of X (at 1.52 A along the first vertex of the tetrahedron) at `distance` from X, the angle C3-X-substituent of 112
    degrees and the torsion angle `torsion` (degrees) about the bond C3-X; as a position for `text`."""
    axis = TETRAHEDRON[0]
    e1 = np.cross(axis, [0.0, 0.0, 1.0])
    e1 /= np.linalg.norm(e1)
    e2 = np.cross(axis, e1)
    t, a = np.radians(torsion), np.radians(68.0)
    direction = np.cos(a) * axis + np.sin(a) * (np.cos(t) * e1 + np.sin(t) * e2)
    position = 1.52 * axis + distance * direction
    length = float(np.linalg.norm(position))
    return (name, part, position / length, length)


def x_chain(part, a, b, d_a, d_b, m=3, names=("H3A", "H3B", "H3C"), binds=()):
    """C3 with the group of AFIX m3 in PART `part`, bonded to X2 (PART 0), which has the substituents C3A (PART a, distance d_a, torsion 170
    degrees) and C3B (PART b, d_b, 65 degrees)."""
    partners = [("X2", 0, 0)] + [substituent("C3A", a, d_a, 170.0), substituent("C3B", b, d_b, 65.0)]
    return text([group(list(names), part, m)], partners, binds=binds)


def staggering(model, reference):
    """The torsion angles H-C3-X2-`reference` of the hydrogen atoms of the group, in degrees."""
    sites = {a.label: col(model.xray_structure.unit_cell().orthogonalize(model.xray_structure.scatterers()[a.index].site))
             for a in model.ins.atoms}
    return sorted(round(hgeom.dihedral(sites[h], sites["C3"], sites["X2"], sites[reference])) for h in ("H3A", "H3B", "H3C"))


@pytest.mark.parametrize("part,a,b,d_a,d_b,expected", [
    # the nearest substituent of PART 0 and the PART of the group, not of every PART
    (1, 1, 2, 1.54, 1.50, ["C3A"]), (1, 2, 1, 1.50, 1.54, ["C3B"]), (2, 1, 2, 1.50, 1.54, ["C3B"]),
    # a group in PART 0: every substituent, the nearest first
    (0, 1, 2, 1.54, 1.50, ["C3B", "C3A"]), (0, 2, 1, 1.50, 1.54, ["C3A", "C3B"])])
def test_the_substituents_of_x_that_a_group_counts_are_those_of_part_0_and_of_its_part(part, a, b, d_a, d_b, expected):
    model = build.build(x_chain(part, a, b, d_a, d_b))
    heavy = hydrogens.HeavyAtoms(model)
    index = {x.label: x.index for x in model.ins.atoms}
    found = heavy.substituents(index["X2"], next(t[3] for t in heavy.neighbours(index["C3"], 3, part) if t[2] == index["X2"]), index["C3"], part)
    assert [model.ins.atoms[t[2]].label for t in found] == expected


@pytest.mark.parametrize("part,a,b,d_a,d_b,on", [
    (1, 1, 2, 1.54, 1.50, "C3A"),      # the nearer is C3B of PART 2: the group of PART 1 is staggered on C3A
    (2, 1, 2, 1.54, 1.50, "C3B"),
    (0, 1, 2, 1.54, 1.50, "C3B"),      # a group in PART 0 on the nearest of every PART
    (0, 1, 2, 1.50, 1.54, "C3A")])
def test_a_ch3_is_staggered_on_a_substituent_of_part_0_or_of_its_part(part, a, b, d_a, d_b, on):
    model = build.build(x_chain(part, a, b, d_a, d_b))
    torsions = staggering(model, on)
    assert torsions == [-60, 60, 180] or torsions == [-60, 60, -180] or sorted(abs(t) for t in torsions) == [60, 60, 180]


def test_a_ch3_in_part_1_whose_x_has_a_substituent_in_part_2_only_stops_as_shelxl_does():
    ins = text([group(["H3A", "H3B", "H3C"], 1, 3)], [("X2", 0, 0), substituent("C3B", 2, 1.50, 65.0)])
    with pytest.raises(insfile.ShelxMessages, match=r"H3A\^a NOT BONDED TO SUITABLE ATOM FOR AFIX"):
        build.build(ins)
    build.build(text([group(["H3A", "H3B", "H3C"], 0, 3)], [("X2", 0, 0), substituent("C3B", 2, 1.50, 65.0)]))


def test_a_group_does_not_count_a_bond_to_an_atom_of_the_part_of_the_other_sign():
    """SHELXL counts PART 1 and PART -1 as two PARTs: a group in PART 1 counts the bonds to PART 0 and PART 1 and leaves a bond to PART -1
    out, and the reverse (docs/findings/cif-inputs.md, 2.1, rule 1)."""
    assert bonds.allowed_parts(1, [0, -1]) == {0, 1}
    assert bonds.allowed_parts(-1, [0, 1]) == {0, -1}
    assert bonds.allowed_parts(2, [0, 1, -2]) == {0, 2}
    assert bonds.allowed_parts(-2, [0, 2, -1]) == {0, -2}


def test_the_links_of_bind_add_their_parts_to_the_substituents_of_x():
    """The PARTs of a BIND count with the signs they are written with (shelxl: a group in PART -1 does not take PART 2 for `BIND 1 2`, nor
    a group in PART 1 PART -1)."""
    pairs = [frozenset(pair) for pair in ((1, 2), (-1, 3), (-2, -3))]
    assert bonds.substituent_parts(0, pairs) is None
    assert bonds.substituent_parts(1, []) == {0, 1}
    assert bonds.substituent_parts(1, pairs) == {0, 1, 2}
    assert bonds.substituent_parts(-1, pairs) == {0, -1, 3}
    assert bonds.substituent_parts(2, pairs) == {0, 2, 1}
    assert bonds.substituent_parts(-3, pairs) == {0, -3, -2}
    assert bonds.substituent_parts(3, pairs) == {0, 3, -1}
    assert bonds.substituent_parts(4, pairs) == {0, 4}
    assert bonds.substituent_parts(1, [frozenset((2, 3))]) == {0, 1}


@pytest.mark.parametrize("part,a,b,d_a,d_b,binds,on", [
    # the signs of PART and BIND as written: BIND 1 2 does not link PART -1 and PART 2, BIND -1 2 does, PART 1 and PART -1 are two PARTs
    (-1, -1, 2, 1.54, 1.50, [], "C3A"),
    (-1, -1, 2, 1.54, 1.50, ["BIND 1 2"], "C3A"),
    (-1, -1, 2, 1.54, 1.50, ["BIND -1 2"], "C3B"),
    (-1, -1, -2, 1.54, 1.50, ["BIND -1 -2"], "C3B"),
    (-1, -1, -2, 1.54, 1.50, ["BIND 1 2"], "C3A"),
    (1, -1, 1, 1.50, 1.54, [], "C3B"),
    (1, 1, -2, 1.54, 1.50, ["BIND 1 -2"], "C3B"),
    (1, 1, 2, 1.54, 1.50, ["BIND -1 -2"], "C3A")])
def test_a_ch3_takes_the_substituents_of_x_of_the_part_and_the_bind_with_their_signs(part, a, b, d_a, d_b, binds, on):
    torsions = staggering(build.build(x_chain(part, a, b, d_a, d_b, binds=binds)), on)
    assert sorted(abs(t) for t in torsions) == [60, 60, 180]


def plane_of(model, reference):
    """The torsion angles H-C3-X2-`reference` of the two hydrogen atoms of a =CH2 on C3 (0 or 180 where it lies in the plane)."""
    sites = {a.label: col(model.xray_structure.unit_cell().orthogonalize(model.xray_structure.scatterers()[a.index].site))
             for a in model.ins.atoms}
    return sorted(abs(round(hgeom.dihedral(sites[h], sites["C3"], sites["X2"], sites[reference]))) for h in ("H3A", "H3B"))


@pytest.mark.parametrize("part,a,b,d_a,d_b,binds,on", [
    (1, 1, 2, 1.54, 1.50, [], "C3A"),            # the nearer C3B is of PART 2
    (2, 1, 2, 1.54, 1.50, [], "C3B"),
    (1, 1, 2, 1.54, 1.50, ["BIND 1 2"], "C3B"),
    (-1, -1, 2, 1.54, 1.50, ["BIND 1 2"], "C3A"),
    (-1, -1, 2, 1.54, 1.50, ["BIND -1 2"], "C3B"),
    (1, 1, -1, 1.54, 1.50, [], "C3A"),
    (0, 1, 2, 1.54, 1.50, [], "C3B"),            # a group in PART 0: the nearest of every PART
    (0, 1, 2, 1.50, 1.54, [], "C3A")])
def test_a_ch2_lies_in_the_plane_of_the_substituent_of_x_of_the_part_and_the_bind_with_their_signs(part, a, b, d_a, d_b, binds, on):
    model = build.build(x_chain(part, a, b, d_a, d_b, m=9, names=("H3A", "H3B"), binds=binds))
    assert plane_of(model, on) in ([0, 0], [180, 180], [0, 180])


@pytest.mark.parametrize("m,far", [(2, 2), (1, 3)])
def test_a_group_of_part_0_with_atoms_of_part_1_and_part_minus_1_too_far_to_count_builds(m, far):
    """The bonds that the group needs are in PART 0, the two atoms 1.95 A away are in PART 1 and PART -1: `prune` takes them out of the
    table whatever the PART (the atom of PART -1 was in the conformer of the group and smtbx raised an InvalidConstraint)."""
    near = [("C2", 0, 0), ("C1", 0, 1), ("C0", 0, 2)][:far]
    chain = [(name, part, k, 1.52) for name, part, k in near] + [
        ("C4A", 1, TETRAHEDRON[far % 4], 1.95), ("C4B", -1, (TETRAHEDRON[far % 4] + 0.5 * TETRAHEDRON[(far + 1) % 4]), 1.95)]
    chain = [(name, part, np.asarray(k) / np.linalg.norm(k) if not isinstance(k, int) else k, d) for name, part, k, d in chain]
    model = build.build(text([group(["H3A", "H3B"] if m == 2 else ["H3"], 0, m)], chain))
    assert len(model.afix_groups[0].atoms) == (2 if m == 2 else 1)
    table = raw_table(model)
    bonds.prune(model.afix_groups, table, [a.part for a in model.ins.atoms], ())
    assert not has_bond(model, table, "C3", "C4A") and not has_bond(model, table, "C3", "C4B")
    assert has_bond(model, table, "C3", "C2") and has_bond(model, table, "C3", "C1")


@pytest.mark.parametrize("m,names,rest", [(3, ["H7A", "H7B", "H7C"], 0), (8, ["H7A"], 0), (3, ["H7A", "H7B", "H7C"], 2)])
def test_the_bond_that_a_group_of_part_1_does_not_count_stays_for_the_group_at_its_other_end(m, names, rest):
    """A carbon atom of an aromatic ring (PART 0) that has H in PART 1 and a sulfur or silicon atom (PART 2, 1.77 A: too far for the CH to
    count) with a CH3, an H or three CH3: the group on the far side is oriented by the ring, and needs the bond."""
    ring = [("C2", 0, 0, 1.39), ("C6", 0, 1, 1.39)]
    centre = np.array([6.0, 6.0, 6.0])
    far = 1.77 * TETRAHEDRON[2]
    lines = [group(["H3A"], 1, 4)]
    out = []
    for k in range(rest + 1):
        vector = far - 1.82 * TETRAHEDRON[(0, 1, 3)[k]]
        if m != 8:
            out.append("PART 2\nC7%s 1 %.6f %.6f %.6f 21.0 0.05" % ("ABC"[k], *((centre + vector) / CELL)))
            out += ["AFIX 33"] + ["H%d%s 2 0 0 0 21.0 -1.5" % (7 + k, x) for x in "ABC"] + ["AFIX 0"]
        else:
            out += ["AFIX 83", "H7A 2 0 0 0 21.0 -1.5", "AFIX 0"]
    ins = text(lines, ring)
    ins = ins.replace("SFAC C H", "SFAC C H S").replace("DISP H 0 0 0", "DISP H 0 0 0\nDISP S 0 0 0").replace("UNIT 8 8", "UNIT 8 8 1")
    s1 = "PART 2\nS1   3 %.6f %.6f %.6f 21.0 0.05" % tuple((centre + far) / CELL)
    ins = ins.replace("PART 0\nHKLF 4", "\n".join([s1, *out, "PART 0", "HKLF 4"]))
    model = build.build(ins)
    assert has_bond(model, model.connectivity_table(), "S1", "C3")


def test_x_that_is_a_site_of_two_parts_gives_the_group_the_atom_and_the_substituent_of_its_part():
    """C1 (PART 1) and C1B (PART 2) are one site (EXYZ) bonded to C3: a CH3 in PART 1 is staggered on the substituent of C1, one in PART 2 on
    that of C1B (`nearest_substituent` found two atoms at X: a ValueError), and one in PART 0 on that of the PART of the lowest number."""
    def mixed(part):
        x = TETRAHEDRON[0]
        lines = [atom("C1", 1, x, "21.0"), atom("C1B", 2, x, "21.0")]
        partners = []
        for name, part_of, torsion in (("S1", 1, 170.0), ("S2", 2, 65.0)):
            site = substituent(name, part_of, 1.5, torsion)
            partners.append(site)
        text_ = text([group(["H3A", "H3B", "H3C"], part, 3)], partners, binds=["EXYZ C1 C1B"])
        return text_.replace("PART 0\nHKLF", "\n".join(lines) + "\nPART 0\nHKLF")
    for part, follower in ((1, "S1"), (2, "S2"), (0, "S1")):
        model = build.build(mixed(part))
        sites = {a.label: col(model.xray_structure.unit_cell().orthogonalize(model.xray_structure.scatterers()[a.index].site))
                 for a in model.ins.atoms}
        first = "C1" if part in (0, 1) else "C1B"
        torsions = sorted(abs(round(hgeom.dihedral(sites[h], sites["C3"], sites[first], sites[follower]))) for h in ("H3A", "H3B", "H3C"))
        assert torsions == [60, 60, 180], (part, torsions)


def one_substituent(part):
    return text([group(["H3A", "H3B", "H3C"], part, 3)], [("X2", 0, 0), substituent("C3A", part, 1.52, 170.0)])


def positions_and_jacobian(model, constraint_list):
    import smtbx.refinement.constraints as smtbx_constraints
    structure = model.xray_structure.deep_copy_scatterers()
    reparametrisation = smtbx_constraints.reparametrisation(structure, constraint_list, model.connectivity_table(),
                                                            temperature=model.temperature)
    reparametrisation.linearise()
    reparametrisation.store()
    sites = np.array([structure.scatterers()[i].site for i in range(structure.scatterers().size())])
    return sites, np.array(reparametrisation.jacobian_transpose_matching_grad_fc().as_dense_matrix())


@pytest.mark.parametrize("part", [0, 1])
def test_the_ch3_class_gives_the_sites_and_the_jacobian_of_smtbx_for_x_that_is_no_equivalent_and_has_one_substituent(part):
    """`constraints.staggered_terminal_tetrahedral_xh3_sites` (the substituent of X with the operation of X) is smtbx's
    class where X has one substituent and is no symmetry equivalent of an atom: the same sites of the hydrogen atoms and the same Jacobian."""
    import smtbx.refinement.constraints.geometrical.hydrogens as smtbx_hydrogens
    from takanawa.shelx import constraints
    model = build.build(one_substituent(part))
    ours = next(c for c in model.constraints if isinstance(c, constraints.staggered_terminal_tetrahedral_xh3_sites))
    original = smtbx_hydrogens.staggered_terminal_tetrahedral_xh3_sites(
        rotating=ours.rotating, stretching=ours.stretching, bond_length=ours.bond_length, pivot=ours.pivot)
    original.constrained_site_indices = tuple(ours.constrained_site_indices)
    sites_a, jacobian_a = positions_and_jacobian(model, model.constraints)
    sites_b, jacobian_b = positions_and_jacobian(model, [original if c is ours else c for c in model.constraints])
    assert type(original) is not type(ours)
    assert np.abs(sites_a - sites_b).max() < 1e-12
    assert jacobian_a.shape == jacobian_b.shape and np.abs(jacobian_a - jacobian_b).max() < 1e-12


@pytest.mark.parametrize("part,a,b,d_a,d_b", [(1, 1, 2, 1.54, 1.50), (2, 2, 1, 1.54, 1.50)])
def test_the_order_of_a_rotating_ch3_in_part_n_follows_the_substituent_of_its_part(part, a, b, d_a, d_b):
    """`_canonical_order` (and `torsion.place`) name the hydrogen atoms from the nearest substituent of PART 0 and the PART of the group,
    not of every PART: the same three sites are numbered differently for the other substituent (105 degrees away)."""
    model = build.build(x_chain(part, a, b, d_a, d_b, m=13, names=("H3A", "H3B", "H3C")).replace("AFIX 133", "AFIX 137").replace(
        "H3A  2 0 0 0", "H3A  2 0.55 0.56 0.57").replace("H3B  2 0 0 0", "H3B  2 0.45 0.56 0.57").replace("H3C  2 0 0 0", "H3C  2 0.50 0.45 0.57"))
    heavy = hydrogens.HeavyAtoms(model)
    index = {x.label: x.index for x in model.ins.atoms}
    c3, x2 = index["C3"], index["X2"]
    op = next(t[3] for t in heavy.neighbours(c3, 13, part) if t[2] == x2)
    own = heavy.substituents(x2, op, c3, part)
    every = heavy.substituents(x2, op, c3)
    assert own[0][2] != every[0][2]                   # the two choices are two atoms
    carbon, bonded = heavy.position(c3), heavy.position(x2, op)
    constraint = next(c for c in model.constraints if set(getattr(c, "constrained_site_indices", ())) == set(model.afix_groups[0].atoms))
    differs = 0
    for start in (-100.0, -20.0, 40.0, 100.0, 160.0):
        sites = [hgeom.site_at_torsion(carbon, bonded, own[0][1], 0.96, start + 120.0 * k) for k in range(3)]
        got = hydrogens._canonical_order(model, heavy, constraint, 13, 7, sites, None)
        assert got == hgeom.order_rotating_ch3(carbon, bonded, own[0][1], sites, None)
        differs += got != hgeom.order_rotating_ch3(carbon, bonded, every[0][1], sites, None)
    assert differs


# ------------------------------------------------------------------ X is a symmetry equivalent of an atom

def image_text(kind, group_lines):
    """P3 (the group on it) bonded to the symmetry equivalent of C2 (an inversion centre or a two-fold axis along y), which has the
    substituent C3 in the asymmetric unit: the substituent of the equivalent is the equivalent of C3."""
    from cctbx import uctbx
    cell = uctbx.unit_cell((10.0, 11.0, 12.0, 90.0, 95.0, 90.0))
    flip = (-1.0, -1.0, -1.0) if kind == "inversion" else (-1.0, 1.0, -1.0)
    c2 = np.array([0.30, 0.25, 0.20])
    x_image = np.array(flip) * c2
    away = {"inversion": (-3.0, -2.75, -2.4), "axis": (-1.0, 0.2, -0.8)}[kind]
    p3 = np.array(cell.orthogonalize(tuple(x_image))) + 1.52 * np.array(away) / np.linalg.norm(away)
    p3_image = np.array(cell.orthogonalize(tuple(np.array(flip) * np.array(cell.fractionalize(tuple(p3))))))
    c2_cartesian = np.array(cell.orthogonalize(tuple(c2)))
    # C3: 1.52 A from C2, at 112 degrees from the equivalent of P3 that C2 is bonded to
    bond = (p3_image - c2_cartesian) / np.linalg.norm(p3_image - c2_cartesian)
    side = np.cross(bond, [0.0, 0.0, 1.0])
    side /= np.linalg.norm(side)
    third = np.cross(bond, side)
    angle, turn = np.radians(112.0), np.radians(60.0)
    c3 = c2_cartesian + 1.52 * (np.cos(angle) * bond + np.sin(angle) * (np.cos(turn) * side + np.sin(turn) * third))
    symmetry = ["LATT 1"] if kind == "inversion" else ["LATT -1", "SYMM -X, Y, -Z"]
    lines = ["TITL image", "CELL 0.71073 10 11 12 90 95 90", "ZERR 1 0 0 0 0 0 0", *symmetry, "SFAC C H", "DISP C 0 0 0", "DISP H 0 0 0", "UNIT 8 8",
             "L.S. 0", "WGHT 0.1", "FVAR 1.0 0.5", "P3 1 %.6f %.6f %.6f 11.0 0.05" % cell.fractionalize(tuple(p3)), *group_lines,
             "C2 1 %.6f %.6f %.6f 11.0 0.05" % tuple(c2), "C3 1 %.6f %.6f %.6f 11.0 0.05" % cell.fractionalize(tuple(c3)), "HKLF 4", "END", ""]
    return "\n".join(lines), flip


def with_coordinates(m, n, names, part=0):
    """The group of AFIX mn whose hydrogen atoms have coordinates (where they are does not matter to what is stopped)."""
    return ["PART %d" % part, "AFIX %d%d" % (m, n)] + ["%-4s 2 %.3f %.3f %.3f 11.0 -1.5" % (name, 0.5 + 0.01 * k, 0.5, 0.5) for k, name in enumerate(names)] + ["AFIX 0"]


@pytest.mark.parametrize("kind", ["inversion", "axis"])
@pytest.mark.parametrize("lines,stop", [
    # a CH3 and an OH of no coordinates (what HFIX makes): the first hydrogen atom is named
    (group(["H3A", "H3B", "H3C"], 0, 3), "H3A NOT BONDED TO SUITABLE ATOM FOR AFIX"),
    (group(["H3A", "H3B", "H3C"], 0, 3)[:1] + ["AFIX 34"] + group(["H3A", "H3B", "H3C"], 0, 3)[2:], "H3A NOT BONDED TO SUITABLE ATOM FOR AFIX"),
    (group(["H3A"], 0, 8), "H3A NOT BONDED TO SUITABLE ATOM FOR AFIX"),
    # a CH3 with coordinates and a =CH2 (with or without): the bonds of the parent are named, the equivalent with the number of the table of bonds
    (with_coordinates(3, 3, ["H3A", "H3B", "H3C"]), r"BAD AFIX  33  CONNECTIVITY OR PART NUMBERS: P3 BONDS TO C2_\$1"),
    (group(["H3A", "H3B"], 0, 9), r"BAD AFIX  93  CONNECTIVITY OR PART NUMBERS: P3 BONDS TO C2_\$1"),
    (with_coordinates(9, 3, ["H3A", "H3B"]), r"BAD AFIX  93  CONNECTIVITY OR PART NUMBERS: P3 BONDS TO C2_\$1")])
def test_a_group_on_a_parent_bonded_to_a_symmetry_equivalent_of_x_stops_as_shelxl_does(kind, lines, stop):
    """SHELXL 2025/1 stops on a CH3, a =CH2 and an OH of no coordinates where the parent is bonded to an atom that is only the equivalent of
    the atom X (an inversion centre or a two-fold axis; docs/findings/cif-inputs.md, 2.1.4).  (takanawa put the CH3 on the equivalent of the
    substituent of the equivalent before.)"""
    ins, _ = image_text(kind, lines)
    with pytest.raises(insfile.ShelxMessages, match=stop):
        build.build(ins)


@pytest.mark.parametrize("kind", ["inversion", "axis"])
@pytest.mark.parametrize("m,n,names,oxygen", [(13, 3, ["H3A", "H3B", "H3C"], False), (13, 7, ["H3A", "H3B", "H3C"], False), (14, 3, ["H3A"], True),
                                              (14, 7, ["H3A"], True), (8, 3, ["H3A"], True)])
def test_a_group_with_coordinates_that_keeps_its_torsion_angle_is_taken_where_the_parent_is_bonded_to_an_equivalent_of_x(kind, m, n, names, oxygen):
    """SHELXL goes on with these (AFIX 133, 137, 143, 147 and 83 with coordinates) and agrees with takanawa to the 5 digits of the file."""
    ins, _ = image_text(kind, with_coordinates(m, n, names))
    if oxygen:
        ins = ins.replace("SFAC C H", "SFAC C H O").replace("DISP H 0 0 0", "DISP H 0 0 0\nDISP O 0 0 0").replace("P3 1 ", "P3 3 ").replace("UNIT 8 8", "UNIT 8 8 8")
    build.build(ins)


@pytest.mark.parametrize("kind", ["inversion", "axis"])
@pytest.mark.parametrize("hfix", ["HFIX %d%d P3" % (m, n) for m in (13, 14) for n in (0, 1, 2, 3, 4, 7, 8)])
def test_hfix_13n_and_14n_on_a_parent_bonded_to_an_equivalent_of_x_are_refused_where_shelxl_fails(kind, hfix):
    """SHELXL 2025/1 crashes (exit code 139, no listing) on each of these, with an inversion centre and a two-fold axis
    (docs/findings/cif-inputs.md, 2.1.4)."""
    ins, _ = image_text(kind, [])
    ins = ins.replace("L.S. 0", hfix + "\nL.S. 0")
    with pytest.raises(policy.Refused, match="SHELXL fails"):
        build.build(ins)


@pytest.mark.parametrize("kind,hfix", [("ethane", "HFIX 133 C1"), ("ethane", "HFIX 137 C1"), ("peroxide", "HFIX 147 O1")])
def test_hfix_13n_and_14n_where_x_is_the_equivalent_of_the_parent_itself_are_refused_where_shelxl_fails(kind, hfix):
    """Ethane about an inversion centre and hydrogen peroxide about a two-fold axis: the parent is bonded to its own equivalent, and SHELXL
    2025/1 crashes (exit code 139, no listing; tests/shelxl/test_cif_inputs.py), as it does where X is the equivalent of another atom."""
    from own_image_synth import own_image_ins
    with pytest.raises(policy.Refused, match="SHELXL fails"):
        build.build(own_image_ins(kind, hfix))


MIRROR = """TITL mirror
CELL 0.71073 10 11 12 90 95 90
ZERR 1 0 0 0 0 0 0
LATT -1
SYMM X, -Y, Z
SFAC C H O
DISP C 0 0 0
DISP H 0 0 0
DISP O 0 0 0
UNIT 8 8 8
L.S. 0
WGHT 0.1
FVAR 1.0 0.5
O2 3 0.300000 0.000000 0.300000 10.5 0.05
P3 1 %.6f %.6f %.6f 11.0 0.05
%s
HKLF 4
END
"""


def me2o(group_lines):
    """P3 bonded to O2 on a mirror plane: its equivalent P3' is the one substituent of O2 (Me2O)."""
    from cctbx import uctbx
    cell = uctbx.unit_cell((10.0, 11.0, 12.0, 90.0, 95.0, 90.0))
    o = np.array(cell.orthogonalize((0.3, 0.0, 0.3)))
    direction = np.array([0.4, 0.8, 0.3])
    p = o + 1.42 * direction / np.linalg.norm(direction)
    return MIRROR % (*cell.fractionalize(tuple(p)), "\n".join(group_lines)), cell


def test_x_on_a_special_position_has_the_equivalent_of_the_parent_for_its_substituent_and_is_not_stopped():
    """Me2O on a mirror plane: the CH3 is staggered on the equivalent of the parent (SHELXL agrees, tests/shelxl/test_cif_inputs.py)."""
    ins, cell = me2o(group(["H3A", "H3B", "H3C"], 0, 3))
    model = build.build(ins)
    sites = {a.label: np.array(model.xray_structure.scatterers()[a.index].site) for a in model.ins.atoms}
    cartesian = {name: col(cell.orthogonalize(tuple(site))) for name, site in sites.items()}
    image = col(cell.orthogonalize((sites["P3"][0], -sites["P3"][1], sites["P3"][2])))
    torsions = sorted(abs(round(hgeom.dihedral(cartesian[h], cartesian["P3"], cartesian["O2"], image))) for h in ("H3A", "H3B", "H3C"))
    assert torsions == [60, 60, 180]


def conformation_columns(model):
    from takanawa import hydrogen_listing
    from takanawa.shelx import connectivity
    graph = connectivity.build(model.ins, model.xray_structure)
    sites = tuple(tuple(s.site) for s in model.xray_structure.scatterers())
    lines, _ = hydrogen_listing.rows(model, graph, sites, sites)
    return {line.split()[0]: line.split()[8:] for line in lines}


def test_the_listing_names_the_bonds_and_the_substituent_that_the_group_counts():
    """`Conformation determined by` of the table of idealized hydrogen atoms: of the bonds of C3 those of PART 0 and of the PART of the
    group, and the nearest substituent of X of PART 0 and of the PART of the group (names as shelxl's table has them)."""
    columns = conformation_columns(build.build(text([group(["H3A", "H3B"], 1), group(["H3C", "H3D"], 2)], CHAIN)))
    assert sorted(columns["H3A"]) == ["C2", "C4A^a"] and sorted(columns["H3C"]) == ["C2", "C4B^b"]
    columns = conformation_columns(build.build(x_chain(1, 1, 2, 1.54, 1.50)))        # the nearer C3B is of PART 2
    assert columns["H3A"] == ["X2", "C3A^a"]
    columns = conformation_columns(build.build(x_chain(0, 1, 2, 1.54, 1.50)))
    assert columns["H3A"] == ["X2", "C3B^b"]
    columns = conformation_columns(build.build(x_chain(-1, -1, 2, 1.54, 1.50, binds=["BIND -1 2"])))
    assert columns["H3A"] == ["X2", "C3B^b"]


@pytest.mark.parametrize("n", [3, 7, 8])
def test_the_listing_names_the_neighbour_and_the_first_hydrogen_atom_of_a_ch3_that_turns(n):
    """SHELXL's table of the idealized hydrogen atoms gives `X2  H3A` for AFIX 37 and 38, as for AFIX 137 (the substituent for n = 3)."""
    columns = conformation_columns(build.build(x_chain(0, 0, 0, 1.54, 1.50).replace("AFIX 33", "AFIX 3%d" % n)))
    assert columns["H3A"] == (["X2", "C3B"] if n == 3 else ["X2", "H3A"])


def test_the_listing_counts_the_equivalent_of_the_parent_among_the_substituents_of_x_on_a_special_position():
    """Me2O on a mirror plane: the one substituent of O2 is the equivalent of the parent, and SHELXL's table names it with the parent
    (docs/findings/cif-inputs.md, 2.1.4)."""
    ins, _ = me2o(group(["H3A", "H3B", "H3C"], 0, 3))
    columns = conformation_columns(build.build(ins))
    assert columns["H3A"] == ["O2", "P3"]


def test_the_listing_gives_the_hydrogen_atom_of_a_group_in_part_0_the_part_of_the_bond_it_counts():
    """A CH3 (AFIX 133) in PART 0 on a parent that is bonded to atoms of PART 1 and PART 2 only counts C4A: shelxl's table names its
    hydrogen atom `H3A^a`."""
    group_lines = ["PART 0", "AFIX 133", "H3A 2 0.55 0.56 0.57 11.0 -1.5", "H3B 2 0.45 0.56 0.57 11.0 -1.5", "H3C 2 0.50 0.45 0.57 11.0 -1.5", "AFIX 0"]
    columns = conformation_columns(build.build(text([group_lines], [("C4A", 1, 1), ("C4B", 2, 2)])))
    assert columns["H3A"] == ["C4A^a", "H3A^a"]
