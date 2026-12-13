"""Ranges `A > B` over atoms of different PARTs (no shelxl needed; tests/shelxl/test_part_ranges.py compares with shelxl).

shelxl takes every atom (not H) from the first start to the last end in the file, whatever its PART.
"""
import pytest

from takanawa import restraints as compiler
from takanawa.shelx import insfile, restraints

HEADER = 'TITL ranges\nCELL .71073 18 17 19 90 90 90\nLATT -1\nSFAC C H\nUNIT 12 2\nFVAR 1 .5\n'


def chain(layout):
    """File order: A1 A2 A3 | B1 B2 B3 B4 (PART 1) | C1 C2 C3 C4 (PART 2, or B1..B4 again for `repeated`) | D1 D2 D3."""
    def atom(name, k, part_atom=False):
        return '%s 1 %.4f %.4f %.4f %s .04\n' % (name, .2 + .07 * k, .3 + .03 * (k % 2) + (.03 if part_atom else 0), .26, '11')
    text = ''.join(atom('A%d' % i, i - 1) for i in (1, 2, 3))
    if layout == 'interleaved':
        text += 'PART 1\n' + ''.join(atom('B%d' % i, 2 + i) for i in (1, 2)) + 'PART 2\n' + ''.join(
            atom('C%d' % i, 2 + i, True) for i in (1, 2)) + 'PART 1\n' + ''.join(
            atom('B%d' % i, 2 + i) for i in (3, 4)) + 'PART 2\n' + ''.join(atom('C%d' % i, 2 + i, True) for i in (3, 4))
    else:
        second = 'B' if layout == 'repeated' else 'C'
        text += 'PART 1\n' + ''.join(atom('B%d' % i, 2 + i) for i in (1, 2, 3, 4))
        text += 'PART 2\n' + ''.join(atom('%s%d' % (second, i), 2 + i, True) for i in (1, 2, 3, 4))
    return text + 'PART 0\n' + ''.join(atom('D%d' % i, 6 + i) for i in (1, 2, 3))


def read(commands, layout='distinct'):
    return insfile.read(HEADER + commands + chain(layout) + 'HKLF 4\nEND\n')


def tagged(ins, ref):
    return ins.atoms[ref.index].name + ('^' + chr(96 + abs(ref.part)) if ref.part else '')


def labels(ins, command, layout='distinct'):
    """(the atoms of each resolved instruction, the same in the order of the file)"""
    ins = read(command + '\n', layout)
    items = restraints.resolve_instructions(ins)
    return [([tagged(ins, ref) for ref in item.atoms], [tagged(ins, ref) for ref in item.ordered_atoms]) for item in items]


@pytest.mark.parametrize('kind', ['ISOR', 'SIMU', 'DELU', 'RIGU'])
@pytest.mark.parametrize('layout,names,expected', [
    # PART 0 to PART 1, PART 1 to PART 0, PART 1 to PART 2 and PART 2 to PART 0: all the atoms between
    ('distinct', 'A1 > B2', 'A1 A2 A3 B1^a B2^a'),
    ('distinct', 'B3 > D2', 'B3^a B4^a C1^b C2^b C3^b C4^b D1 D2'),
    ('distinct', 'B1 > C2', 'B1^a B2^a B3^a B4^a C1^b C2^b'),
    ('distinct', 'C1 > D2', 'C1^b C2^b C3^b C4^b D1 D2'),
    ('distinct', 'A2 > D2', 'A2 A3 B1^a B2^a B3^a B4^a C1^b C2^b C3^b C4^b D1 D2'),
    # atoms of another PART between the ends of one PART
    ('interleaved', 'B1 > B4', 'B1^a B2^a C1^b C2^b B3^a B4^a'),
    ('interleaved', 'C1 > C4', 'C1^b C2^b B3^a B4^a C3^b C4^b'),
    # names in two PARTs: every one of them, from the first start to the last end
    ('repeated', 'B1 > B4', 'B1^a B2^a B3^a B4^a B1^b B2^b B3^b B4^b'),
    ('repeated', 'A1 > B2', 'A1 A2 A3 B1^a B2^a B3^a B4^a B1^b B2^b'),
    ('repeated', 'B2 > D2', 'B2^a B3^a B4^a B1^b B2^b B3^b B4^b D1 D2'),
    ('repeated', 'B2^b > D2', 'B2^b B3^b B4^b D1 D2'),
    ('repeated', 'B1^a > B4^a', 'B1^a B2^a B3^a B4^a'),
    ('repeated', 'B1^a > B4^b', 'B1^a B2^a B3^a B4^a B1^b B2^b B3^b B4^b'),
    ('repeated', 'B3^a > B3^b', 'B3^a B4^a B1^b B2^b B3^b'),
])
def test_range_takes_every_atom_between_the_ends(kind, layout, names, expected):
    ((found, in_file_order),) = labels(None, '%s .01 %s' % (kind, names), layout)
    assert sorted(found) == sorted(expected.split())
    assert in_file_order == expected.split()


@pytest.mark.parametrize('names', ['B2^b > B3^a', 'C1 > A1', 'B4 > B1^a'])
def test_range_backwards_is_an_error(names):
    with pytest.raises(insfile.ShelxError, match='BAD ATOM RANGE'):
        labels(None, 'ISOR .01 ' + names, 'repeated' if 'B' in names and 'C' not in names else 'distinct')


@pytest.mark.parametrize('names,layout,expected', [
    ('B1 > C2', 'distinct', [['B1'], ['B2'], ['B3'], ['B4'], ['C1'], ['C2']]),
    ('B3 > D2', 'distinct', [['B3'], ['B4'], ['C1'], ['C2'], ['C3'], ['C4'], ['D1'], ['D2']]),
    ('C2 < B3', 'distinct', [['C2'], ['C1'], ['B4'], ['B3']]),
    # the atoms of one name are one entry
    ('B1^a > B4^b', 'repeated', [['B1^a', 'B1^b'], ['B2^a', 'B2^b'], ['B3^a', 'B3^b'], ['B4^a', 'B4^b']])])
def test_same_takes_a_range_over_two_parts(names, layout, expected):
    ins = read('SAME .02 ' + names + '\n', layout)
    result, = restraints.resolve_instructions(ins)
    found = [[ins.atoms[ref.index].label for ref in entry] for entry in result.selections]
    assert [[label.partition('^')[0] for label in entry] for entry in found] == [[label.partition('^')[0] for label in entry] for entry in expected]


def test_same_with_an_end_in_two_parts_is_refused_by_name():
    with pytest.raises(insfile.ShelxError, match=r'whose end is a name of several PARTs \(B1, B4\)'):
        restraints.resolve_instructions(read('SAME .02 B1 > B4\n', 'repeated'))


@pytest.mark.parametrize('command', ['DFIX 1.5 B1 > B4', 'DANG 2.5 A1 > B2', 'SADI A1 > D3'])
def test_ranges_are_not_allowed_for_distances(command):
    with pytest.raises(insfile.ShelxError, match='NOT ALLOWED HERE'):
        restraints.resolve_instructions(read(command + '\n'))


def test_eadp_links_every_atom_between_the_ends():
    from takanawa.shelx import shared
    ins = read('EADP B3 > D2\n', 'distinct')
    shared.apply(ins)
    (group,) = ins.shared_u
    assert [ins.atoms[i].label for i in group] == ['B3', 'B4', 'C1', 'C2', 'C3', 'C4', 'D1', 'D2']


def test_conn_takes_the_first_atom_of_a_name_in_two_parts():
    from takanawa.shelx import connectivity
    ins = read('CONN 1 B2\nCONN 1 B1 > B4\n', 'repeated')
    plain, ranged = connectivity.read_controls(ins)
    assert [(ins.atoms[ref.index].name, ref.part) for group in plain.groups for sel in group for ref in sel] == [('B2', 1)]
    assert sorted((ins.atoms[ref.index].name, ref.part) for group in ranged.groups for sel in group for ref in sel) == [
        ('B1', 1), ('B2', 1), ('B3', 1), ('B4', 1)]


@pytest.mark.parametrize('layout,names,planes', [
    # no name in two PARTs: one plane of every atom between the ends, in the file order
    ('distinct', 'A1 > B2', ['A1 A2 A3 B1 B2']),
    ('distinct', 'B1 > C2', ['B1 B2 B3 B4 C1 C2']),
    ('distinct', 'B2 > C3', ['B2 B3 B4 C1 C2 C3']),
    ('interleaved', 'B1 > B4', ['B1 B2 C1 C2 B3 B4']),
    # a name in two PARTs: one plane for each PART (PART 0 in both, the atoms of the other PART only in their own)
    ('repeated', 'A1 > D3', ['A1 A2 A3 B1 B2 B3 B4 D1 D2 D3'] * 2),
    ('repeated', 'A1 > B2^a', ['A1 A2 A3 B1 B2']),
    ('repeated', 'B3^a > B3^b', ['B3 B4', 'B1 B2 B3']),
])
def test_flat_planes(layout, names, planes):
    ins = read('FLAT .01 ' + names + '\n', layout)
    from test_flat_rows import refinement
    r = refinement(text=HEADER + 'FLAT .01 ' + names + '\n' + chain(layout) + 'HKLF 4\nEND\n')
    found = [' '.join(r.model.ins.atoms[a.index].name for a in group.atoms) for group in r.model.flat_restraints]
    assert found == planes


@pytest.mark.parametrize('names,ends', [('B1 > B4', 'B1, B4'), ('A1 > B2', 'B2'), ('B2 > D2', 'B2')])
def test_flat_range_with_an_end_in_two_parts_stops_by_name(names, ends):
    ins = read('FLAT .01 ' + names + '\n', 'repeated')
    with pytest.raises(insfile.ShelxError) as stopped:
        compiler.compile_flat(ins, _structure(ins))
    assert ends in str(stopped.value) and 'C1^a > C6^a' in str(stopped.value)


def _structure(ins):
    from takanawa.shelx import build
    return build.build(insfile_text(ins)).xray_structure


def insfile_text(ins):
    return ''.join(r.text + '\n' for r in ins.records)


def test_chiv_range_is_an_error_as_in_shelxl():
    """shelxl: INCORRECT USE OF > OR < SYMBOLS IN CHIV INSTRUCTION (a range of a chain, with and without PART)."""
    for layout in ('distinct', 'repeated'):
        with pytest.raises(insfile.ShelxError, match='INCORRECT USE OF > OR < SYMBOLS IN CHIV INSTRUCTION'):
            restraints.resolve_instructions(read('CHIV 2.5 A1 > A3\n', layout))
