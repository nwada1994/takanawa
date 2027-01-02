"""FLAT, SAME and CHIV over PARTs that `BIND m n` links, as shelxl makes them (docs/findings/same.md, rule 4).  No shelxl needed;
tests/shelxl/test_same_parts.py compares with it."""
import pytest

from takanawa import restraints
from takanawa.shelx import build, connectivity, insfile
from test_same_rows import disordered

HEADER = 'TITL lists\nCELL .71073 18 17 19 90 90 90\nLATT -1\nSFAC C H\nUNIT 12 2\nFVAR 1 .5\n'


def linked(*pairs):
    return frozenset(frozenset(pair) for pair in pairs)


def tagged(ins, ref):
    return ins.atoms[ref.index].name + ('^' + chr(96 + abs(ref.part)) if ref.part else '')


@pytest.mark.parametrize('binds,expected', [
    # the last, and from the end the PARTs that are linked to all of the group
    ([(1, 2), (2, 3)], [[3, 2], [1]]),
    ([(1, 2), (1, 3)], [[3, 1], [2]]),
    ([(1, 3), (2, 3)], [[3, 2], [1]]),
    ([(1, 2), (2, 3), (1, 3)], [[3, 2, 1]]),
    ([(1, 2)], [[3], [2, 1]]),
    ([], [[3], [2], [1]]),
])
def test_three_parts_are_grouped_from_the_last(binds, expected):
    assert restraints._part_groups(linked(*binds), [1, 2, 3], 'FLAT', None) == expected


def test_the_order_is_that_of_the_list_not_the_numbers():
    # PARTs 4, 3 and -2 in the order of their first atom: BIND 3 -2 and 4 3 make {-2, 3} and {4}; the other way round, {4, 3} and {-2}
    assert restraints._part_groups(linked((3, -2), (4, 3)), [4, 3, -2], 'FLAT', None) == [[-2, 3], [4]]
    assert restraints._part_groups(linked((3, -2), (4, 3)), [-2, 3, 4], 'FLAT', None) == [[4, 3], [-2]]


def test_four_parts_are_grouped_where_they_are_linked_each_to_each():
    assert restraints._part_groups(linked((1, 2), (3, 4)), [1, 2, 3, 4], 'FLAT', None) == [[4, 3], [2, 1]]
    assert restraints._part_groups(linked((1, 2), (1, 3), (2, 3)), [4, 1, 2, 3], 'FLAT', None) == [[3, 2, 1], [4]]


@pytest.mark.parametrize('binds', [[(1, 2), (2, 3)], [(1, 2), (1, 3), (1, 4)], [(1, 2), (2, 3), (3, 4)], [(1, 2), (2, 3), (1, 4)]])
def test_four_parts_of_a_chain_or_a_star_are_refused_by_name(binds):
    with pytest.raises(insfile.ShelxError, match=r'Unverified SAME: BIND m n links some of the PARTs 1, 2, 3, 4 but not each to each'):
        restraints._part_groups(linked(*binds), [1, 2, 3, 4], 'SAME', None)


def test_four_parts_are_stopped_only_where_a_part_is_linked_to_some_of_a_group_and_not_to_all_of_it():
    # a PART that no BIND links does not stop it (BIND 1 2 and BIND 3 4 stop nothing, and 1 PART left alone is a group of its own)
    assert restraints._part_groups(linked((1, 2)), [1, 2, 3, 4], 'SAME', None) == [[4], [3], [2, 1]]
    assert restraints._part_groups(linked((1, 2), (1, 3), (2, 3)), [1, 2, 3, 4], 'SAME', None) == [[4], [3, 2, 1]]
    assert restraints._part_groups(linked((1, 2), (1, 3), (2, 3), (1, 4), (2, 4), (3, 4)), [1, 2, 3, 4], 'SAME', None) == [[4, 3, 2, 1]]
    # a chain among 3 of the 4 stops it, whether the 4th is linked or not
    with pytest.raises(insfile.ShelxError, match='links some of the PARTs 1, 2, 3, 4'):
        restraints._part_groups(linked((1, 2), (2, 3)), [1, 2, 3, 4], 'SAME', None)
    # the same of 3 PARTs is not a stop, whichever are linked
    assert restraints._part_groups(linked((1, 2), (2, 3)), [1, 2, 3], 'SAME', None) == [[3, 2], [1]]


def flat_text(parts, binds, names='C3 C4 C1 C5'):
    atoms = ''.join('PART %d\nC3 1 .%d .3 .3 11 .03\nC4 1 .%d .4 .3 11 .03\n' % (part, 2 + k, 2 + k) for k, part in enumerate(parts))
    return HEADER + ''.join('BIND %d %d\n' % pair for pair in binds) + 'FLAT .01 %s\n' % names + (
        'C1 1 .1 .1 .3 11 .03\nC5 1 .1 .2 .3 11 .03\n' + atoms + 'PART 0\nHKLF 4\nEND\n')


def planes(parts, binds):
    """The atoms of each plane of `FLAT .01 C3 C4 C1 C5`, in the order of the planes."""
    text = flat_text(parts, binds)
    ins = insfile.read(text)
    return [' '.join(tagged(ins, ref) for ref in flat.atoms) for flat in restraints.compile_flat(ins, build.build(text).xray_structure)]


def test_the_planes_are_in_the_order_of_shelxl_the_plane_of_the_first_part_last():
    assert planes([1, 2], []) == ['C3^b C4^b C1 C5', 'C3^a C4^a C1 C5']
    assert planes([1, 2, 3], []) == ['C3^b C4^b C1 C5', 'C3^c C4^c C1 C5', 'C3^a C4^a C1 C5']
    # BIND 1 2: one plane, the atoms of one name together
    assert planes([1, 2], [(1, 2)]) == ['C3^a C3^b C4^a C4^b C1 C5']
    # BIND 1 2 and 2 3: the PARTs 2 and 3 in one plane, the PART 1 in the other
    assert planes([1, 2, 3], [(1, 2), (2, 3)]) == ['C3^b C3^c C4^b C4^c C1 C5', 'C3^a C4^a C1 C5']
    # the PART of the first atom linked to both of the others, which are not linked: the plane of 1 and 3 first (the only exception)
    assert planes([1, 2, 3], [(1, 2), (1, 3)]) == ['C3^a C3^c C4^a C4^c C1 C5', 'C3^b C4^b C1 C5']
    assert planes([1, 2, 3], [(1, 3)]) == ['C3^b C4^b C1 C5', 'C3^a C3^c C4^a C4^c C1 C5']


def test_four_parts_of_a_chain_stop_a_flat_by_name():
    text = flat_text([1, 2, 3, 4], [(1, 2), (2, 3)])
    with pytest.raises(insfile.ShelxError, match='Unverified FLAT: BIND m n links some of the PARTs'):
        restraints.compile_flat(insfile.read(text), build.build(text).xray_structure)


def test_a_bind_with_the_signs_of_the_parts_is_what_links_them():
    # BIND -1 3 links the PARTs -1 and 3 (the bond table takes only the positive BIND 1 2, which links 1, 2, -1 and -2)
    assert planes([-1, 3], [(-1, 3)]) == ['C3^a C3^c C4^a C4^c C1 C5']
    assert len(planes([-1, 3], [(1, 3)])) == 2
    assert len(planes([-1, 3], [(-1, -3)])) == 2


def test_same_uses_the_distance_of_two_parts_that_a_bind_with_their_signs_links():
    # C3 in PART 1 and C3 in PART 2 are both bonded to C2 of PART 0: their 1,3 distance is one of SAME if BIND links the PARTs, in the signs
    # that they have (BIND -1 3 for -1 and 3), though the bond table has no bond between them
    def uses_it(commands):
        text = disordered('C1 C2 C3 C4 C5', ['C3', 'C4', 'C3', 'C4']).replace('PART 1', 'PART -1').replace('PART 2', 'PART 3')
        text = text.replace('FVAR 1\n', commands + 'FVAR 1\n')
        model = build.build(text)

        def name(ref):
            return model.ins.atoms[ref.index].name + ('^' + chr(96 + abs(model.ins.atoms[ref.index].part)) if model.ins.atoms[ref.index].part else '')
        pairs = {frozenset((name(a), name(b))) for group in restraints.compile_sadi(model.ins, model.xray_structure) for a, b in group.pairs}
        return frozenset(('C3^a', 'C3^c')) in pairs
    assert not uses_it('')
    assert not uses_it('BIND 1 3\n')
    assert uses_it('BIND -1 3\n')


def chiral(centre_part, partner_part, binds):
    """The partners (names) of the chiral centre C1 in the PART `centre_part`, with C3 in `partner_part` and C5, C6 in PART 0, as
    `_chiv_neighbour_sets` makes the lists of the volumes (no CHIV instruction: the centre is not made one here)."""
    text = HEADER.replace('18 17 19', '16 17 18') + 'L.S. 0\n' + ''.join('BIND %d %d\n' % pair for pair in binds) + (
        'C5 1 .36875 .35882 .25 11 .03\nC6 1 .225 .32353 .26111 11 .03\n'
        'PART %d\nC1 1 .3125 .29412 .27778 11 .03\nPART %d\nC3 1 .325 .21765 .23889 11 .03\nPART 0\nHKLF 4\nEND\n') % (centre_part, partner_part)
    model = build.build(text)
    graph = connectivity.build(model.ins, model.xray_structure)
    centre = next(restraints.source.AtomRef(a.index, part=a.part) for a in model.ins.atoms if a.name == 'C1')
    return [sorted(model.ins.atoms[n.index].name for n in one) for one in restraints._chiv_neighbour_sets(model.ins, None, graph, centre)]


def test_a_centre_in_a_part_has_the_partners_of_its_part_and_of_part_0_only():
    assert chiral(1, 1, []) == [['C3', 'C5', 'C6']]
    assert chiral(1, 1, [(1, 2)]) == [['C3', 'C5', 'C6']]
    assert chiral(1, -1, []) == [['C3', 'C5', 'C6']]
    # a partner in PART 2, which BIND 1 2 links to the centre in PART 1 in the table, is none
    assert chiral(1, 2, []) == [['C5', 'C6']]
    assert chiral(1, 2, [(1, 2)]) == [['C5', 'C6']]
    # a centre in PART 0 has a volume for the partners of each PART
    assert chiral(0, 1, [(1, 2)]) == [['C3', 'C5', 'C6']]


def chiv_volumes(centre_part, partners, binds):
    """The volumes (the names of the partners of each) that `compile_chiv` makes of `CHIV 2 .01 C1`, for the centre C1 in `centre_part`
    with a partner 1.5 A from it in each of the PARTs `partners` (names C5, C6, C3, C4), and its notes."""
    sites = [(.9, 1.1, -.5), (-1.4, .5, -.3), (.2, -1.3, -.7), (-.2, -.1, 1.5)]
    atoms = [('C1', centre_part, (5., 5., 5.))] + [(name, part, tuple(5 + d for d in site))
                                                    for name, part, site in zip(('C5', 'C6', 'C3', 'C4'), partners, sites)]
    atoms = [atom for atom in atoms if not atom[1]] + [atom for atom in atoms if atom[1]]
    lines = ['PART %d\n%s 1 %.5f %.5f %.5f 11 .03' % (part, name, x / 16, y / 17, z / 18) for name, part, (x, y, z) in atoms]
    text = HEADER.replace('18 17 19', '16 17 18') + 'L.S. 0\n' + ''.join('BIND %d %d\n' % pair for pair in binds) + 'CHIV 2 .01 C1\n' + '\n'.join(lines) + (
        '\nPART 0\nHKLF 4\nEND\n')
    model = build.build(text)
    notes = []
    volumes = restraints.compile_chiv(model.ins, model.xray_structure, notes)
    return [sorted(model.ins.atoms[ref.index].name for ref in volume.atoms[1:]) for volume in volumes], notes


def test_a_centre_whose_table_has_3_partners_or_more_but_whose_volume_has_fewer_makes_no_volume_and_no_note():
    # C1 in PART 1, BIND 1 2: the partner C3 in PART 2 is in the bond table, so the table has 3 and the PART of C1 and PART 0 only 2
    assert chiv_volumes(1, (0, 1, 2), [(1, 2)]) == ([], [])
    assert chiv_volumes(1, (0, 0, 2), [(1, 2)]) == ([], [])
    # 3 partners of the PART and PART 0: a volume, whatever the table has more
    assert chiv_volumes(1, (0, 0, 1, 2), [(1, 2)]) == ([['C3', 'C5', 'C6']], [])
    # without the BIND the table has the 2, and shelxl writes `Bad CHIV` and ignores the centre (2 partners, in a PART too)
    assert chiv_volumes(1, (0, 1, 2), []) == ([], ['** CHIV centre C1 ignored; neighbours: C5 C6 **',
                                                    '** CHIV centres ignored: 1 **'])
    # (a PART-0 centre has the partners of all PARTs in its table, with a BIND or without)
    assert chiv_volumes(0, (0, 1, 1, 2), []) == ([['C3', 'C5', 'C6']], [])
    assert chiv_volumes(0, (0, 1, 1, 2), [(1, 2)]) == ([['C3', 'C5', 'C6']], [])
