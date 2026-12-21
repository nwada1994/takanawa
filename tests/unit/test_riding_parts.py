"""Riding hydrogen atoms in PART n on a parent in PART 0 that bonds to the atoms of two PARTs (docs/findings/cif-inputs.md, 2.1): the group
counts the bonds to the atoms of PART 0 and PART n only.  Nothing here needs shelxl (tests/shelxl/test_cif_inputs.py compares it)."""
import numpy as np
import pytest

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


def text(groups, partners, parent_part=0):
    """C3 (PART `parent_part`) at the middle of the cell; `partners`: (name, PART, a vertex of the tetrahedron); `groups`: lines."""
    lines = ["TITL parts", "CELL 0.71073 %g %g %g 90 90 90" % ((CELL,) * 3), "ZERR 1 0 0 0 0 0 0", "LATT -1", "SFAC C H", "DISP C 0 0 0",
             "DISP H 0 0 0", "UNIT 8 8", "L.S. 0", "WGHT 0.1", "FVAR 1.0 0.5 0.5",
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


@pytest.mark.parametrize("m", [2, 3])
def test_a_group_of_part_0_on_a_parent_of_two_parts_is_not_checked_yet(m):
    """SHELXL takes the bonds to the atoms of PART 0 and of the lowest PART and goes on (no BAD AFIX, for the CH2 group and the CH3
    group alike); takanawa has not checked that and stops in words of its own."""
    names = ["H3A", "H3B"] if m == 2 else ["H3A", "H3B", "H3C"]
    with pytest.raises(policy.Refused, match="has not verified the riding hydrogen atoms of C3"):
        build.build(text([group(names, 0, m)], CHAIN))


def test_a_group_of_part_0_on_a_parent_that_bonds_to_one_part_is_as_it_was():
    model = build.build(text([group(["H3A", "H3B"], 0)], [("C2", 0, 0), ("C4A", 1, 1)]))
    assert hydrogens.HeavyAtoms(model).group_part(model.afix_groups[0].atoms) == 0


def test_prune_without_the_parts_counts_all_the_bonds():
    """`prune(groups, table)` of an earlier caller: the group in PART 1 takes the three bonds of C3 (BAD AFIX is for check_riding_groups)."""
    assert bonds.group_part(None, [3]) == 0 and bonds.group_part([0, 0, 0, -2], [3, 4]) == 2
