"""Riding hydrogen atoms on a parent that bonds to the atoms of two or more PARTs (docs/findings/cif-inputs.md, 2.1 and 3): a group in PART n
counts the bonds to the atoms of PART 0 and PART n, a group in PART 0 those to the atoms of PART 0 and of the lowest PART, and a BIND of
two PART numbers adds the PART that it links.  Nothing here needs shelxl (tests/shelxl/test_cif_inputs.py compares it)."""
import numpy as np
import pytest
import smtbx.utils

from takanawa.shelx import bonds, build, hydrogens, insfile, policy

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
    lines += [atom(name, part, TETRAHEDRON[k], sof_of(part), *distance) for name, part, k, *distance in partners]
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
    assert labels(model, heavy.neighbours(c3, 2, abs(a))) == ["C2", "C4A"]
    assert labels(model, heavy.neighbours(c3, 2, abs(b))) == ["C2", "C4B"]
    assert labels(model, heavy.neighbours(c3, 2)) == ["C2", "C4A", "C4B"]
    assert [heavy.group_part(g.atoms) for g in model.afix_groups if g.pivot == c3] == [abs(a), abs(b)]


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
    assert bonds.group_part(None, [3]) == 0 and bonds.group_part([0, 0, 0, -2], [3, 4]) == 2
