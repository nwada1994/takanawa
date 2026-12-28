"""Riding hydrogen atoms on a parent that bonds to the atoms of two or more PARTs (docs/findings/cif-inputs.md, 2.1 and 3): a group in PART n
counts the bonds to the atoms of PART 0 and PART n, a group in PART 0 those to the atoms of PART 0 and of the lowest PART, and a BIND of
two PART numbers adds the PART that it links; the groups whose count the PARTs do not change are taken as they were, and the others are
given the bonds that they count; the torsion angle about a nearer bond of another PART; the AFIX that were not compared are refused; the
substituent of X that a CH3 or =CH2 is oriented by.  Nothing here needs shelxl
(tests/shelxl/test_cif_inputs.py compares it)."""
import gc
import io
import weakref

import numpy as np
import pytest
import smtbx.utils
from cctbx import uctbx
from cctbx.array_family import flex

from takanawa import job, native_rows
from takanawa.shelx import bonds, build, hgeom, hydrogens, insfile, policy, torsion_axis
from takanawa.shelx.constraints import PlainConnectivity
from scitbx.matrix import col

CELL = 12.0
TETRAHEDRON = [np.array(v) / np.sqrt(3) for v in ((1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1))]


def atom(name, part, vector, sof="11.0", distance=1.52):
    f = (np.array([6.0, 6.0, 6.0]) + distance * vector) / CELL
    return "PART %d\n%-4s 1 %.9f %.9f %.9f %s 0.05" % (part, name, *f, sof)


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


@pytest.mark.parametrize("m,n,part", [(15, 3, 1), (15, 4, 2)])
def test_the_groups_of_an_afix_that_was_not_compared_are_refused_on_a_parent_of_two_parts(m, n, part):
    """The groups of an AFIX that was not compared (the BH group of a polyhedron) stop with a message that names them."""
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


def counted_of(model, group):
    """The labels of the bonds that the constraint of the `group`-th group of hydrogen atoms is given in place of smtbx's choice (None:
    smtbx's own)."""
    atoms = set(model.afix_groups[group].atoms)
    constraint = next(c for c in model.constraints if set(getattr(c, "constrained_site_indices", ())) == atoms and hasattr(c, "counted_bonds"))
    return None if constraint.counted_bonds is None else sorted(model.ins.atoms[j].label for j, _ in constraint.counted_bonds)


def test_a_bind_does_not_link_through_a_third_part():
    partners = [("C2", 0, 0), ("C4A", 1, 1), ("C4C", 3, 2)]
    # BIND 1 2 and BIND 2 3: PART 3 is not linked to PART 1 (shelxl takes the group: two bonds)
    model = build.build(text([group(["H3A", "H3B"], 1)], partners, binds=["BIND 1 2", "BIND 2 3"]))
    assert not model.riding_conformers
    assert counted_of(model, 0) == ["C2", "C4A"]
    # BIND 1 3 adds PART 3 to the group in PART 1: three bonds, shelxl stops with BAD AFIX
    with pytest.raises(insfile.ShelxMessages, match="BAD AFIX  23"):
        build.build(text([group(["H3A", "H3B"], 1)], partners, binds=["BIND 1 3"]))


def test_a_bind_that_adds_a_part_but_not_all_the_parts_of_the_parent():
    """smtbx's conformers can see one PART or all of them: the group is given its two bonds."""
    model = build.build(text([group(["H3A", "H3B"], 1)], [("C4A", 1, 0), ("C4B", 2, 1), ("C4C", 3, 2)], binds=BIND))
    assert counted_of(model, 0) == ["C4A", "C4B"]
    assert sorted(set(model.riding_conformers.values())) == [0]


@pytest.mark.parametrize("bind,parts,linked", [("BIND -1 -2", (-1, -2), True), ("BIND 1 2", (-1, -2), False), ("BIND -1 2", (1, 2), False),
                                               ("BIND -1 2", (-1, 2), True), ("BIND 2 -1", (2, -1), True), ("BIND 1 -2", (1, -2), True),
                                               ("BIND 1 -2", (1, 2), False)])
def test_a_bind_links_the_numbers_with_their_signs(bind, parts, linked):
    """A CH2 of the PART of C4A on a parent with that bond and the one to C4B: two bonds where the BIND links the two numbers as they are
    written, one (BAD AFIX) where it does not (tests/shelxl/test_cif_inputs.py)."""
    ins = text([group(["H3A", "H3B"], parts[0])], [("C4A", parts[0], 1), ("C4B", parts[1], 2)], binds=[bind])
    if not linked:
        with pytest.raises(insfile.ShelxMessages, match="BAD AFIX  23"):
            build.build(ins)
        return
    model = build.build(ins)
    assert counted_of(model, 0) == ["C4A", "C4B"]           # the two bonds are given to smtbx (the BIND adds one of another PART)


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


@pytest.mark.parametrize("d4a,turned", [(1.60, False), (1.45, True)])
def test_a_torsion_angle_has_the_nearest_bond_of_the_parent_noted_where_it_is_not_the_counted_one(d4a, turned):
    """A CH3 of PART 2 counts C2 (PART 0, 1.52 A) and not C4A (PART 1): where C4A is the nearer one, SHELXL's refinement of the angle
    goes about C3-C4A (torsion_axis; tests/shelxl/test_cif_inputs.py compares it)."""
    model = build.build(text([rotating(2)], [("C2", 0, 0), ("C4A", 1, 1, d4a)]))
    index = {a.label: a.index for a in model.ins.atoms}
    assert [(g.pivot, g.counted[0], g.nearest[0]) for g in model.turning] == ([(index["C3"], index["C2"], index["C4A"])] if turned else [])
    assert counted_of(model, 0) == ["C2"]


@pytest.mark.parametrize("partners,taken", [
    ([("C2", 0, 0, 1.52), ("C4A", 1, 1, 1.52)], "C2"),                                 # the counted bond is one of them: taken
    ([("C2", 0, 0, 1.52), ("C4A", 1, 1, 1.519995)], "C2"),                             # 5e-6 A nearer: within the window all the same
    ([("C2", 0, 0, 1.52), ("C4A", 1, 1, 1.40), ("C4B", 3, 2, 1.40)], "C4A"),           # two bonds left out: the first atom of the file
    ([("C2", 0, 0, 1.52), ("C4B", 3, 2, 1.40), ("C4A", 1, 1, 1.40)], "C4B"),
    ([("C2", 0, 0, 1.52), ("C4A", 1, 1, 1.40), ("C4B", 3, 2, 1.399995)], "C4A"),       # the distances do not choose
])
def test_a_torsion_angle_about_bonds_that_are_equally_long_takes_a_fixed_one_and_warns(partners, taken):
    """SHELXL turns about the nearest bond of the parent; where bonds to two places are within `torsion_axis.as_near` of the nearest, its
    choice depends on the rounding of its own distances: takanawa takes the counted one if it is among them, else the first atom, and says
    so (tests/shelxl/test_cif_inputs.py)."""
    model = build.build(text([rotating(2)], partners))
    (warning,) = model.axis_warnings
    assert warning.startswith("Warning: AFIX 137 on C3 (line ")
    assert "are equally long" in warning and "SHELXL's if it takes another" in warning and "\n" not in warning
    assert warning.split("turned about the bond to ")[1].split(",")[0].split("^")[0] == taken
    assert [model.ins.atoms[g.nearest[0]].label for g in model.turning] == ([] if taken == "C2" else [taken])


@pytest.mark.parametrize("partners", [
    [("C2", 0, 0, 1.52), ("C4A", 1, 1, 1.52)],          # equal, but the group does not refine its torsion angle (AFIX 133)
    [("C2", 0, 0, 1.52), ("C4A", 1, 1, 1.40), ("C4B", 3, 2, 1.40)]])
def test_a_group_that_does_not_refine_its_torsion_angle_has_no_warning_about_the_axis(partners):
    model = build.build(text([rotating(2, n=3)], partners))
    assert not model.axis_warnings and not model.turning


def test_the_window_of_equal_bonds_grows_with_the_cell():
    """SHELXL's distances have the precision of its coordinates, which is relative to the cell."""
    for edge in (12.0, 100.0):
        assert torsion_axis.as_near(uctbx.unit_cell((10.0, edge, 8.0, 90, 95, 90))) == pytest.approx(1e-6 * edge)


def test_the_warning_of_the_axis_is_written_once_to_the_listing_and_to_the_terminal(tmp_path):
    turned_files(tmp_path / "x", 2)
    ins = text([rotating(2)], [("C2", 0, 0), ("C4A", 1, 1)]).replace("L.S. 0", "L.S. 2")
    (tmp_path / "x" / "x.ins").write_text(ins)
    stream = io.StringIO()
    assert job.run(str(tmp_path / "x" / "x"), threads=1, stream=stream) == 0
    for output in (stream.getvalue(), (tmp_path / "x" / "x.lst").read_text(encoding="latin-1")):
        assert output.count("** Warning: AFIX 137 on C3 (line ") == 1


MIRROR = np.array([1.0, -1.0, 1.0])


def mirror_text(cycles, turned=0.0):
    """C3 on the mirror y = 0 of P m with the counted atom C2 in the mirror and C4A of PART 1 outside it, nearer: its image is as near."""
    cell = np.array([10.0, 11.0, 12.0])
    centre = np.array([3.0, 0.0, 4.6])

    def line(name, part, offset, sof="10.5"):
        return "PART %d\n%-4s 1 %.6f %.6f %.6f %s 0.05" % (part, name, *((centre + offset) / cell), sof)
    out = np.radians(25.0)
    c2 = 1.52 * np.array([1.0, 0.0, 0.2]) / np.linalg.norm([1.0, 0.0, 0.2])
    c4a = 1.40 * np.array([-0.5 * np.cos(out), np.sin(out), -0.866 * np.cos(out)])
    lines = ["TITL mirror", "CELL 0.71073 10 11 12 90 90 90", "ZERR 1 0 0 0 0 0 0", "LATT -1", "SYMM X, -Y, Z", "SFAC C H",
             "DISP C 0 0 0", "DISP H 0 0 0", "UNIT 8 8", "L.S. %d" % cycles, "WGHT 0.1", "FVAR 1.0", line("C3", 0, np.zeros(3)),
             "PART 2", "AFIX 137"]
    axis = c2 / np.linalg.norm(c2)
    first = np.array([0.0, 0.0, 1.0]) - axis * axis[2]
    first /= np.linalg.norm(first)
    second = np.cross(axis, first)
    for k, name in enumerate(("H3A", "H3B", "H3C")):
        angle = np.radians(20.0 + turned + 120.0 * k)
        position = -0.32 * axis + 0.90 * (np.cos(angle) * first + np.sin(angle) * second)
        lines.append("%-4s 2 %.6f %.6f %.6f 10.5 -1.5" % (name, *((centre + position) / cell)))
    lines += ["AFIX 0", line("C2", 0, c2), line("C2S", 0, c2 + 1.52 * np.array([0.35, 0.0, 0.94])), line("C4A", 1, c4a),
              line("C4AS", 1, c4a + np.array([-1.37, 0.6, 0.26])), "PART 0", "HKLF 4", "END", ""]
    return "\n".join(lines)


def test_a_torsion_angle_about_a_bond_and_its_mirror_image_is_refined_on_a_special_position(tmp_path):
    """The parent on a mirror: its bond to C4A and to the image of C4A are equally long, both nearer than the counted one.  takanawa turns
    about the bond to C4A itself (the atom before its image), warns, and refines with the constraints of the position."""
    model = build.build(mirror_text(0))
    (warning,) = model.axis_warnings
    assert "(to C4A^a C4A^a_$1)" in warning and "turned about the bond to C4A^a," in warning     # (in the order of the atoms)
    (group,) = model.turning
    assert model.ins.atoms[group.nearest[0]].label == "C4A" and group.nearest[1].is_unit_mx()
    xs = build.build(mirror_text(0, turned=17.0)).xray_structure
    intensities = xs.structure_factors(d_min=0.8, algorithm="direct").f_calc().as_intensity_array()
    data = intensities.data() * (5000 / flex.max(intensities.data()))
    observed = intensities.customized_copy(data=data, sigmas=0.01 * data + 0.5)
    (tmp_path / "x.ins").write_text(mirror_text(6))
    with open(tmp_path / "x.hkl", "w") as f:
        observed.export_as_shelx_hklf(file_object=f, normalise_if_format_overflow=True)
    assert job.run(str(tmp_path / "x"), threads=1, stream=io.StringIO()) == 0
    read = insfile.read((tmp_path / "x.res").read_text(encoding="latin-1"), apply_shared=False)
    atoms = {a.label: a for a in read.atoms}
    assert atoms["C3"].site[1].written == 0.0 and atoms["C2"].site[1].written == 0.0
    start = {a.label: a for a in insfile.read((tmp_path / "x.ins").read_text(), apply_shared=False).atoms}
    assert max(abs(atoms[h].site[k].written - start[h].site[k].written) for h in ("H3A", "H3B", "H3C") for k in range(3)) > 1e-3
    # a run from the .res takes the same axis
    (again,) = build.build((tmp_path / "x.res").read_text(encoding="latin-1")).axis_warnings
    assert "turned about the bond to C4A^a," in again


@pytest.mark.parametrize("partners,turned", [
    ([("C2", 0, 0, 1.52), ("C4A", 1, 1, 1.5198)], True),       # 0.0002 A nearer
    ([("C2", 0, 0, 1.52), ("C4A", 1, 1, 1.5202)], False),      # 0.0002 A further
    ([("C2", 0, 0, 1.52), ("C4A", 1, 0, 1.52)], False),        # two atoms on one site (EXYZ): one axis
])
def test_a_torsion_angle_takes_the_nearest_bond_where_one_is_nearer_than_the_others(partners, turned):
    model = build.build(text([rotating(2)], partners))
    assert bool(model.turning) == turned and not model.axis_warnings


def test_the_shift_of_a_torsion_angle_about_the_counted_bond_itself_is_the_angle_about_it():
    """`_angle_about_the_counted_bond` with the axis of the turn on the counted bond changes nothing, whatever the sense; with a tilted
    one the angle is that of the first hydrogen atom after the turn."""
    axis = col((0.0, 0.0, 1.0))
    first = col((0.9, 0.0, 0.3))
    for sense in (1.0, -1.0):
        assert torsion_axis._angle_about_the_counted_bond(0.2, sense, axis, axis, first, 0.9) == pytest.approx(0.2, abs=1e-12)
    foreign = col((1.0, 0.0, 1.0)).normalize()
    distance = foreign.cross(first).length()
    angle = torsion_axis._angle_about_the_counted_bond(1e-4, 1.0, axis, foreign, first, 0.9)
    moved = first + foreign.cross(first) * (0.9 * 1e-4 / distance)
    assert angle == pytest.approx(np.arctan2(moved[1], moved[0]), rel=1e-3)


@pytest.mark.parametrize("n,groups", [(3, 2), (4, 2), (7, 2), (8, 2)])
def test_two_groups_of_one_parent_that_refine_the_same_parameter_are_taken(n, groups):
    """A CH3 (n = 7, 8) or CH2 (n = 3, 4) group of PART 1 and one of PART 2 on one parent: each refines its own parameters."""
    if n in (7, 8):
        lines = [rotating(1, n=n), rotating(2, ("H4A", "H4B", "H4C"), n=n)]
        chain = [("C4A", 1, 0, 1.50), ("C4B", 2, 1, 1.54)]
    else:
        lines = [["PART %d" % p, "AFIX 2%d" % n, "%s 2 0 0 0 21.0 -1.2" % a, "%s 2 0 0 0 21.0 -1.2" % b, "AFIX 0"]
                 for p, (a, b) in ((1, ("H3A", "H3B")), (2, ("H3C", "H3D")))]
        chain = [("C2", 0, 0), ("C4A", 1, 1), ("C4B", 2, 2)]
    model = build.build(text(lines, chain))
    assert len(model.afix_groups) == groups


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


def test_the_part_and_the_negative_part_of_one_number_are_two_parts():
    """PART 1 and PART -1 are two PARTs to a group, and one conformer to smtbx: each group is given its two bonds."""
    chain = [("C2", 0, 0), ("C4A", 1, 1), ("C4B", -1, 2)]
    model = build.build(text([group(["H3A", "H3B"], 1), group(["H3C", "H3D"], -1)], chain))
    assert [counted_of(model, 0), counted_of(model, 1)] == [["C2", "C4A"], ["C2", "C4B"]]


@pytest.mark.parametrize("partners,binds,bonded,counted", [
    (("C4B", 2), ["BIND 1 2"], True, ["C2", "C4B"]),
    (("C4B", 2), [], False, None),
    (("C4B", 2), ["BIND -1 -2"], False, None),          # a BIND with a negative number makes no bond
    (("C4B", 2), ["BIND -1 2"], False, None),
    (("C4B", -2), ["BIND 1 -2"], False, None),
    (("C4B", -2), ["BIND 1 2"], True, None),            # bonded (BIND of the numbers), but PART -2 is not linked to PART 1
    (("C4B", -1), [], True, None),                      # PART 1 and PART -1 are bonded, and PART -1 is not counted
])
def test_a_bind_of_two_positive_parts_bonds_a_parent_in_a_part(partners, binds, bonded, counted):
    """C3 of PART 1 with C2 of PART 0 and C4B: the CH2 group of PART 1 has the two bonds it needs only where C4B is bonded and counted
    (tests/shelxl/test_cif_inputs.py)."""
    name, part = partners
    ins = text([group(["H3A", "H3B"], 1)], [("C2", 0, 0), (name, part, 1)], parent_part=1, binds=binds)
    if counted is None:
        with pytest.raises(insfile.ShelxMessages) as raised:
            build.build(ins)
        names = str(raised.value.messages[0]).split("BONDS TO ")[1].split()
        assert sorted(n.split("^")[0] for n in names) == (["C2", "C4B"] if bonded else ["C2"])
        return
    model = build.build(ins)
    assert counted_of(model, 0) == counted
    assert has_bond(model, model.connectivity_table(), "C3", "C4B")
    assert not any("CONN/BIND/FREE" in message for message in model.unsupported)


@pytest.mark.parametrize("groups,partners", [
    ([group(["H3A", "H3B"], 1)], [("C2", 0, 0), ("C4", 0, 1)]),
    ([["PART 1", "AFIX 137", "H3A 2 0.50 0.56 0.57 21.0 -1.5", "H3B 2 0.51 0.56 0.57 21.0 -1.5",
       "H3C 2 0.52 0.56 0.57 21.0 -1.5", "AFIX 0"]], [("C2", 0, 0)]),
])
def test_a_bind_makes_no_bond_between_two_atoms_on_one_site(groups, partners):
    """C3 (PART 1) and C3B (PART 2) are on one site and `BIND 1 2` links the two PARTs: SHELXL's table has no bond between them (nor has
    takanawa's own, connectivity.SAME_SITE), so the group has the bonds it has without C3B (tests/shelxl/test_cif_inputs.py)."""
    ins = text(groups, partners + [("C3B", 2, np.zeros(3))], parent_part=1, binds=BIND)
    model = build.build(ins)
    c3 = next(a.index for a in model.ins.atoms if a.label == "C3")
    heavy = hydrogens.HeavyAtoms(model)
    assert labels(model, heavy.neighbours(c3)) == sorted(name for name, _, _ in partners)
    assert not has_bond(model, model.connectivity_table(), "C3", "C3B")


def test_a_bind_adds_no_bond_to_a_hydrogen_atom():
    """AFIX 7 on C3 (PART 1) needs one bonded atom (C2); H9 of PART 2, 1.2 A from C3, is no bond of it under `BIND 1 2` (SHELXL's table
    has no hydrogen atoms; tests/shelxl/test_cif_inputs.py)."""
    group_lines = ["PART 1", "AFIX 7", "H3A 2 0.50 0.56 0.57 21.0 -1.5", "H3B 2 0.51 0.56 0.57 21.0 -1.5",
                   "H3C 2 0.52 0.56 0.57 21.0 -1.5", "AFIX 0"]
    h9 = ["PART 2", "H9 2 %.6f %.6f %.6f 21.0 0.05" % tuple((np.array([6.0, 6.0, 6.0]) + 1.2 * TETRAHEDRON[2]) / CELL)]
    model = build.build(text([group_lines, h9], [("C2", 0, 0)], parent_part=1, binds=BIND))
    table = model.connectivity_table()
    assert has_bond(model, table, "C3", "C2") and not has_bond(model, table, "C3", "H9")


def with_followers(partners):
    """The partners (name, PART, vertex, distance) with a follower <name>S of the same PART each (an =CH2 needs a substituent of X)."""
    out = []
    for name, part, k, distance in partners:
        position = distance * TETRAHEDRON[k]
        follower = position + 1.5 * (TETRAHEDRON[k] + 0.6 * TETRAHEDRON[(k + 1) % 4]) / np.linalg.norm(TETRAHEDRON[k] + 0.6 * TETRAHEDRON[(k + 1) % 4])
        length = float(np.linalg.norm(follower))
        out += [(name, part, k, distance), (name + "S", part, follower / length, length)]
    return out


def test_groups_that_count_different_bonds_of_part_0_are_each_given_their_own():
    """=CH2 in PART 1 and PART 2: the bond to C2 (PART 0, 1.42 A) is the nearer for PART 1 (C4A is at 1.50 A) and not for PART 2 (C4B is
    at 1.35 A): smtbx's table has the bond to C2 for both, so each group is given the one that it counts."""
    def ene(part, names):
        return ["PART %d" % part, "AFIX 93"] + ["%-4s 2 0 0 0 21.0 -1.2" % h for h in names] + ["AFIX 0"]
    groups = [ene(1, ("H3A", "H3B")), ene(2, ("H3C", "H3D"))]

    def chain(d2, da, db):
        return with_followers([("C2", 0, 0, d2), ("C4A", 1, 1, da), ("C4B", 2, 2, db)])
    model = build.build(text(groups, chain(1.42, 1.50, 1.35)))
    assert [counted_of(model, 0), counted_of(model, 1)] == [["C2"], ["C4B"]]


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


# ------------------------------------------------------------------ the Jacobian and the shifts of a turned torsion angle

def turned_reparametrisation(d4a=1.45):
    """The reparametrisation of the CH3 of PART 2 on C3 whose nearest bond (C4A, PART 1) is not the counted one (C2)."""
    model = build.build(text([rotating(2)], [("C2", 0, 0), ("C4A", 1, 1, d4a)]))
    rp = torsion_axis.Reparametrisation(model.xray_structure, model.constraints, PlainConnectivity(model.connectivity_table()),
                                        turning=model.turning, temperature=model.temperature)
    rp.linearise()
    rp.store()
    assert model.turning
    return model, rp


def test_the_jacobian_of_a_turned_torsion_angle_has_one_record_for_each_entry():
    """The row of the torsion angle is written over smtbx's: a column of scitbx's sparse matrix that is not compacted keeps both values,
    and `jacobian * v` (the route without the C++ kernel, origin.py) takes both."""
    _, rp = turned_reparametrisation()
    random = np.random.RandomState(1)
    jacobian = rp.jacobian_transpose_matching_grad_fc()
    v, y = random.rand(jacobian.n_cols), random.rand(jacobian.n_rows)
    product = np.asarray(jacobian * flex.double(v))
    transposed = np.asarray(rp.jacobian_transpose_matching_grad_fc().transpose() * flex.double(y))
    dense = native_rows.dense_matrix(rp.jacobian_transpose_matching_grad_fc())
    np.testing.assert_allclose(product, dense @ v, atol=1e-12)
    np.testing.assert_allclose(transposed, dense.T @ y, atol=1e-12)


def turned_files(folder, cycles):
    """name.ins and name.hkl of that CH3: the data are those of the model with the torsion angle of its H atoms at another value."""
    start = text([rotating(2)], [("C2", 0, 0), ("C4A", 1, 1, 1.45)]).replace("L.S. 0", "L.S. %d" % cycles)
    truth = start.replace(" 2 0.50 0.56 0.57 ", " 2 0.55 0.46 0.57 ")
    assert truth != start
    xs = build.build(truth).xray_structure
    intensities = xs.structure_factors(d_min=0.8, algorithm="direct").f_calc().as_intensity_array()
    data = intensities.data() * (5000 / flex.max(intensities.data()))
    observed = intensities.customized_copy(data=data, sigmas=0.01 * data + 0.5)
    folder.mkdir()
    (folder / "x.ins").write_text(start)
    with open(folder / "x.hkl", "w") as f:
        observed.export_as_shelx_hklf(file_object=f, normalise_if_format_overflow=True)


@pytest.mark.skipif(native_rows.LIB is None, reason="the C++ kernel is not built")
def test_ten_cycles_of_a_turned_torsion_angle_without_the_kernel_end_where_those_with_it_do(tmp_path, monkeypatch):
    """TAKANAWA_NATIVE=0: the rows are made by `jacobian * gradient` (normal_eqns), which took the two records of an entry."""
    texts = {}
    for name in ("kernel", "smtbx"):
        folder = tmp_path / name
        turned_files(folder, 10)
        if name == "smtbx":
            monkeypatch.setattr(native_rows, "LIB", None)
        assert job.run(str(folder / "x"), threads=1, stream=io.StringIO()) == 0
        lines = (folder / "x.res").read_text(encoding="latin-1").splitlines()
        texts[name] = [line for line in lines if " at " not in line]      # the time of the run
    assert texts["kernel"] == texts["smtbx"]


@pytest.mark.skipif(native_rows.LIB is None, reason="the C++ kernel is not built")
def test_cgls_ends_where_ls_does_for_a_turned_torsion_angle(tmp_path):
    """CGLS n solves the equations of L.S. by conjugate gradients (cg.py): the turned row and the shift of the angle are those of
    `torsion_axis` in both (tests/shelxl/test_cif_inputs.py compares L.S. with shelxl)."""
    hydrogens_of = {}
    for name, line in (("ls", "L.S. 20"), ("cgls", "CGLS 20")):
        folder = tmp_path / name
        turned_files(folder, 20)
        (folder / "x.ins").write_text((folder / "x.ins").read_text().replace("L.S. 20", line))
        assert job.run(str(folder / "x"), threads=1, stream=io.StringIO()) == 0
        read = insfile.read((folder / "x.res").read_text(encoding="latin-1"), apply_shared=False)
        hydrogens_of[name] = np.array([[c.written for c in a.site] for a in read.atoms if a.label.startswith("H3")])
        assert "the full matrix is solved" not in (folder / "x.lst").read_text(encoding="latin-1")
    start = insfile.read((tmp_path / "cgls" / "x.ins").read_text(), apply_shared=False)
    moved = np.array([[c.written for c in a.site] for a in start.atoms if a.label.startswith("H3")])
    np.testing.assert_allclose(hydrogens_of["cgls"], hydrogens_of["ls"], atol=2e-5)
    assert np.abs(hydrogens_of["ls"] - moved).max() * CELL > 0.05


@pytest.mark.parametrize("group_lines,partners", [
    (rotating(0), [("C2", 0, 0)]),                                                   # AFIX 137, one PART
    (rotating(0, ("H3",), m=14), [("C2", 0, 0)]),                                    # AFIX 147
    # AFIX 137 about a bond of another PART (the occupancies fixed: a free variable has a cycle of smtbx's own)
    ([line.replace("21.0", "11.0") for line in rotating(2)], [("C2", 0, 0), ("C4A", 1, 1, 1.45)]),
], ids=["137", "147", "turned"])
def test_a_reparametrisation_with_a_torsion_angle_is_released(group_lines, partners):
    """One is made every cycle: the parameters of the angles keep it alive (gc does not see the cycle), so only their rows are kept."""
    ins = text([group_lines], partners).replace(" 21.0 ", " 11.0 ")
    if "AFIX 147" in ins:           # the parent of an OH group is an O atom
        ins = ins.replace("SFAC C H", "SFAC C H O").replace("DISP H 0 0 0", "DISP H 0 0 0\nDISP O 0 0 0").replace("UNIT 8 8", "UNIT 8 8 1").replace("C3   1 ", "C3   3 ")
    model = build.build(ins)
    reparametrisation = torsion_axis.Reparametrisation(model.xray_structure, model.constraints, PlainConnectivity(model.connectivity_table()),
                                                       turning=model.turning, temperature=model.temperature)
    reparametrisation.linearise()
    reparametrisation.store()
    reparametrisation.jacobian_transpose_matching_grad_fc()
    kept = weakref.ref(reparametrisation)
    del reparametrisation
    gc.collect()
    assert kept() is None


def turned_about(v, axis, angle):
    """`v` turned by `angle` about the unit vector `axis` (Rodrigues)."""
    return v * np.cos(angle) + np.cross(axis, v) * np.sin(angle) + axis * np.dot(axis, v) * (1 - np.cos(angle))


def test_the_row_and_the_shift_of_a_turned_torsion_angle():
    """The CH3 of PART 2 counts C2 (PART 0) while C4A (PART 1) is nearer: each H atom moves, for one unit of the torsion angle, by the
    radius r of the group about C3-C2 along its circle about C3-C4A (the sense of smtbx's angle), and after a shift s of that row the
    first H atom has the azimuth about C3-C2 that it has after a turn about C3-C4A by the arc r s."""
    model, rp = turned_reparametrisation()
    index = {a.label: a.index for a in model.ins.atoms}
    hydrogen_atoms = [index[name] for name in ("H3A", "H3B", "H3C")]
    scatterers, cell = model.xray_structure.scatterers(), model.xray_structure.unit_cell()

    def position(i):
        return np.array(cell.orthogonalize(scatterers[i].site))

    start = {i: position(i) for i in range(scatterers.size())}
    parent, counted, nearest = (start[index[name]] for name in ("C3", "C2", "C4A"))
    axis = (parent - counted) / np.linalg.norm(parent - counted)
    foreign = (parent - nearest) / np.linalg.norm(parent - nearest)
    first = start[hydrogen_atoms[0]] - parent
    radius = np.linalg.norm(np.cross(axis, first))

    row = rp._torsion_rows[frozenset(hydrogen_atoms)]
    jacobian = rp.jacobian_transpose_matching_grad_fc()
    columns = model.xray_structure.parameter_map()
    moves = {i: np.array(cell.orthogonalize([jacobian[row, columns[i].site + k] for k in range(3)])) for i in hydrogen_atoms}
    # smtbx's own derivative (no turned group) has the sense of its angle
    plain = torsion_axis.Reparametrisation(model.xray_structure, model.constraints, PlainConnectivity(model.connectivity_table()),
                                           temperature=model.temperature)
    plain.linearise()
    plain.store()
    own = plain.jacobian_transpose_matching_grad_fc()
    own_row = plain._torsion_rows[frozenset(hydrogen_atoms)]
    own_first = np.array(cell.orthogonalize([own[own_row, columns[hydrogen_atoms[0]].site + k] for k in range(3)]))
    sense = np.sign(np.dot(own_first, np.cross(axis, first)))
    assert np.linalg.norm(own_first) == pytest.approx(radius, rel=1e-6)
    for i in hydrogen_atoms:
        tangent = np.cross(foreign, start[i] - parent)
        np.testing.assert_allclose(moves[i], sense * radius * tangent / np.linalg.norm(tangent), atol=1e-6)

    s = 0.02
    shifts = flex.double(rp.n_independents, 0.0)
    shifts[row] = s
    rp.apply_shifts(shifts)
    rp.linearise()
    rp.store()
    distance = np.linalg.norm(np.cross(foreign, first))
    moved = turned_about(first, foreign, sense * radius * s / distance)
    across = lambda v: v - axis * np.dot(axis, v)
    angle = np.arctan2(np.dot(axis, np.cross(across(first), across(moved))), np.dot(across(first), across(moved)))
    for i in hydrogen_atoms:        # (the three are placed about C3-C2 again, the first at that angle)
        np.testing.assert_allclose(position(i) - parent, turned_about(start[i] - parent, axis, angle), atol=1e-6)
    assert np.linalg.norm(position(hydrogen_atoms[0]) - start[hydrogen_atoms[0]]) == pytest.approx(radius * abs(angle), rel=1e-3)
    assert abs(angle - sense * s) > 1e-3        # not smtbx's own change of the angle
