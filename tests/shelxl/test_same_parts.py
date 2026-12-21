"""SAME over atoms of several PARTs against shelxl: the distance groups, and refinements that they pull (docs/findings/same.md)."""
import io
import re
import sys
from pathlib import Path

import pytest
from takanawa import job
from takanawa.dev import compare, shelxl

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'scripts/dev'))
import probe_same_parts as probe

pytestmark = [pytest.mark.shelxl, pytest.mark.skipif(shelxl.find() is None, reason='shelxl not installed')]


@pytest.mark.parametrize('kind', ['plain', 'ends', 'residues', 'more'])
def test_the_distance_groups_are_those_of_shelxl(kind, tmp_path):
    # other seeds than those that the rules were found with
    found = [probe.compare_groups(kind, seed, tmp_path) for seed in range(5000, 5012)]
    assert not [(line, theirs, ours) for line, theirs, ours in found if theirs != ours]
    assert sum(bool(theirs) for _, theirs, _ in found) >= 9
    assert any('^' in name for _, theirs, _ in found for _, pairs in theirs for pair in pairs for name in pair)


@pytest.mark.parametrize('kind,seed', [('plain', 5007), ('plain', 5018), ('plain', 5031), ('ends', 5020), ('ends', 5034), ('ends', 5039),
                                       ('residues', 5002), ('residues', 5012)])
def test_refinements_agree_with_shelxl(kind, seed, tmp_path):
    """The atoms start 0.03 A off; the SAME of the two fragments, whose bonds are different, pulls against the data."""
    items = probe.case(kind, seed)
    hkl = probe.model_hkl(probe.ins_text(items))
    same = next(i for i, item in enumerate(items) if isinstance(item, str) and item.startswith('SAME'))
    items[same] = re.sub(r'^(SAME\S*) ', r'\1 0.01 0.02 ', items[same])
    c = compare.compare(probe.ins_text(items, cycles=60, more=1, osf=0.1, shake=.03), hkl, tmp_path, name='t', mem='2g')
    rows = {row.item: row for row in c.rows}
    assert rows['restraints'].ok and rows['restraints'].shelxl > 3 and rows['Restrained GooF'].ok, compare.format_comparison(c)
    # (an occupancy variable that no atom uses has no su in takanawa)
    assert not [row for row in c.failures if row.item != 'FVAR 2 su'], compare.format_comparison(c)


@pytest.mark.parametrize('parts,link', [((1, 2), ''), ((1, 2), 'BIND 1 2'), ((-1, -2), 'BIND 1 2'), ((-1, -2), 'BIND -1 -2')])
@pytest.mark.parametrize('command', ['DFIX 1.5 C3 C4', 'DANG 2.5 C2 C4 C3 C4', 'SADI C3 C4 C1 C2', 'FLAT C8 C9 C1 C2 C3 C4', 'DFIX 1.5 C3^a C4^b'])
def test_bind_of_two_parts_in_the_other_restraints(command, parts, link, tmp_path):
    """The number of restraints of names in two PARTs, with and without `BIND m n`."""
    from takanawa import job
    site = {'C8': (.8, 1., 1.9), 'C9': (.2, 2.2, 1.8), 'C1': (2, 2, 2), 'C2': (3.45, 2.2, 2), 'C3': (4.1, 3.5, 2.1), 'C4': (5.5, 3.6, 2.3)}
    items = [(n, 0, site[n]) for n in ('C8', 'C9', 'C1', 'C2')]
    items += [(n, p, (site[n][0] + .1 * k, site[n][1] - .2 * k, site[n][2] + .75 * k)) for k, p in enumerate(parts) for n in ('C3', 'C4')]
    for program in ('shelxl', 'takanawa'):
        folder = tmp_path / program
        folder.mkdir()
        (folder / 'x.ins').write_text(probe.ins_text(items, extra=[*filter(None, [link]), command]))
        (folder / 'x.hkl').write_text(probe.noise_hkl())
    shelxl.run(tmp_path / 'shelxl', 'x', mem='2g')
    theirs = re.search(r'for +(\d+) restraints', (tmp_path / 'shelxl' / 'x.lst').read_text(encoding='latin-1'))
    assert int(theirs[1]) == job.refine_files(tmp_path / 'takanawa' / 'x.ins').refinement.n_restraints


def compare_binds(first, last, tmp_path):
    """The `binds` inputs of the seeds: (compared, the effect of the input of each of them), the inputs that takanawa stops by name left out
    of both (the probe takes only that stop; any other error is a failure)."""
    found = [probe.compare_groups('binds', seed, tmp_path) for seed in range(first, last)]
    kept = [(seed, one) for seed, one in zip(range(first, last), found) if one[2] is not None]
    assert not [one for _, one in kept if one[1] != one[2]]
    return [(one, probe.effect(probe.case('binds', seed))) for seed, one in kept]


def test_binds_over_three_to_five_parts_make_the_distance_groups_of_shelxl(tmp_path):
    """PARTs with numbers that do not follow each other, `BIND m n` as a chain of 3 PARTs, one link, all, cliques or a random graph (a
    chain of 4 PARTs or more is stopped by name), a name in two PARTs or more in the SAME: the distance groups of SAME.  Of the inputs,
    those where the rule splits the lists (2 columns or more) and those of a chain of 3 PARTs are counted, so that PARTs without a name in
    two of them, or without BIND, do not pass for it."""
    compared = compare_binds(5000, 5016, tmp_path)
    assert len(compared) >= 12 and sum(bool(one[1]) for one, _ in compared) >= 12
    assert sum(effect['rule'] for _, effect in compared) >= 10
    assert sum(effect['rule'] and effect['chain3'] for _, effect in compared) >= 4


@pytest.mark.slow
def test_binds_over_three_to_five_parts_many_inputs_make_the_distance_groups_of_shelxl(tmp_path):
    compared = compare_binds(5100, 5260, tmp_path)
    rule = [effect for _, effect in compared if effect['rule']]
    assert len(rule) >= 80 and sum(effect['chain3'] for effect in rule) >= 30
    # the chain of 3 PARTs with each of the PARTs in the middle, a clique of 3 (one list) and of 4, BIND with a minus sign
    assert {effect['parts'] for effect in rule} >= {3, 4}
    assert sum(effect['groups'] == 1 for _, effect in compared) >= 10


def test_flat_over_three_to_five_parts_makes_the_planes_of_shelxl(tmp_path):
    """The atoms of each plane of FLAT, in their order, where takanawa takes the input; it stops a chain of 4 PARTs or more by name."""
    found = [probe.compare_faces(seed, tmp_path) for seed in range(5000, 5014)]
    compared = [one for one in found if one[2] is not None]
    assert not [one for one in compared if one[1] != one[2]]
    assert len(compared) >= 6 and sum(bool(theirs) for _, theirs, _ in compared) >= 6


def test_bind_with_two_signs_makes_the_distance_between_the_parts_one_of_same(tmp_path):
    """C3 in PART -1 and in PART 3 are both bonded to C2; `BIND -1 3` links the two PARTs with their signs (the bond table does not bond
    them), so their 1,3 distance is one that SAME restrains: C3^a - C3^c with C13 - C15 (without the BIND it is not one)."""
    site = [(2, 2, 2), (3.45, 2.2, 2), (4.1, 3.5, 2.1), (5.5, 3.6, 2.3), (6.2, 4.9, 2.2)]
    items = [('C1', 0, site[0]), ('C2', 0, site[1]), ('C3', -1, site[2]), ('C4', -1, site[3]), ('C3', 3, (4.2, 3.3, 2.85)),
             ('C4', 3, (5.6, 3.4, 3.05)), ('C5', 0, site[4]), 'SAME C1 > C5']
    items += [('C1%d' % (i + 1), 0, (x + 6, y + 7, z + 7)) for i, (x, y, z) in enumerate(site)]
    found = {}
    for number, binds in enumerate((['BIND -1 3'], ['BIND 1 3'], [])):
        folder = tmp_path / ('b%d' % number)
        ins = probe.ins_text(items, extra=binds, latt=-1)
        folder.mkdir()
        (folder / 'x.ins').write_text(ins)
        (folder / 'x.hkl').write_text(probe.noise_hkl())
        shelxl.run(folder, 'x', flags=('-t1',), mem='2g')
        theirs = probe.shelxl_groups((folder / 'x.lst').read_text(encoding='latin-1'))
        assert theirs == probe.product_groups(ins)
        found[tuple(binds)] = any(('C3^a', 'C3^c') in pairs for _, pairs in theirs)
    assert found == {('BIND -1 3',): True, ('BIND 1 3',): False, (): False}


SITES = {'C1': (5, 5, 5), 'C5': (5.9, 6.1, 4.5), 'C6': (3.6, 5.5, 4.7), 'C3': (5.2, 3.7, 4.3), 'C4': (6.5, 3.1, 4.0), 'C7': (6.9, 1.8, 3.6)}


def fragment(parts, centre=False):
    """C5 and C6 in PART 0, then C3, C4 and C7 (and the chiral centre C1 if `centre`, else C1 in PART 0) in each of the PARTs, each PART
    shifted from the one before."""
    items = [(name, 0, SITES[name]) for name in ('C5', 'C6') + (() if centre else ('C1',))]
    for k, part in enumerate(parts):
        for name in (('C1',) if centre else ()) + ('C3', 'C4', 'C7'):
            x, y, z = SITES[name]
            items.append((name, part, (x + .1 * k, y - .15 * k, z + (.3 if name == 'C1' else .7) * k)))
    return items


def the_block(lst, heading):
    found = re.search(heading + r'\n(.*?)\n\n', lst, re.S)
    return found and found[1]


def run_both(tmp_path, ins):
    """The name.lst of shelxl and of takanawa for an input (L.S. 0, MORE 3)."""
    for program in ('shelxl', 'takanawa'):
        (tmp_path / program).mkdir()
        (tmp_path / program / 't.ins').write_text(ins)
        (tmp_path / program / 't.hkl').write_text(probe.noise_hkl())
    shelxl.run(tmp_path / 'shelxl', 't', flags=('-t1',), mem='2g')
    assert job.run(str(tmp_path / 'takanawa' / 't'), threads=1, stream=io.StringIO()) == 0
    return [(tmp_path / program / 't.lst').read_text(encoding='latin-1') for program in ('shelxl', 'takanawa')]


def same_goof(lsts, heading, lines, restraints=None):
    """The number of restraints, the Restrained GooF (to the rounding of its last digit) and the block of the restraints (`heading`, of
    `lines` lines) of the two listings."""
    found = [re.search(r'Restrained GooF = +(\S+) +for +(\d+) restraints', lst) for lst in lsts]
    assert found[0][2] == found[1][2] and (restraints is None or int(found[0][2]) == restraints)
    assert float(found[0][1]) == pytest.approx(float(found[1][1]), abs=.0015)
    # (the spaces between the columns of the CHIV block: shelxl writes more of them after a name with a PART, takanawa does not follow)
    blocks = [[' '.join(line.split()) for line in (the_block(lst, heading) or '').splitlines()] for lst in lsts]
    assert blocks[0] and blocks[0] == blocks[1] and len(blocks[0]) == lines


@pytest.mark.parametrize('parts,binds,restraint,planes', [
    # the names of two PARTs first: the plane is made of the first three atoms of the list, which are atoms of both PARTs
    ((1, 2), ['BIND 1 2'], 'FLAT .01 C3 C4 C1 C5', 1),
    ((1, 2), ['BIND 1 2'], 'FLAT .01 C4 C7 C3 C6', 1),
    ((1, 2), [], 'FLAT .01 C3 C4 C1 C5', 2),
    ((-1, -2), ['BIND -1 -2'], 'FLAT .01 C3 C4 C1 C5', 1),
    ((-1, -2), ['BIND 1 2'], 'FLAT .01 C3 C4 C1 C5', 2),
    ((1, 2), ['BIND 1 2'], 'FLAT .01 C3^b C3^a C4^a C4^b C1', 1),
    # three PARTs: 2 and 3 in a plane, 1 in another; 1 and 3, and 2; the three in one
    ((1, 2, 3), ['BIND 1 2', 'BIND 2 3'], 'FLAT .01 C3 C1 C4 C5 C7', 2),
    ((1, 2, 3), ['BIND 1 2', 'BIND 1 3'], 'FLAT .01 C3 C4 C1 C5', 2),
    ((1, 2, 3), ['BIND 1 3', 'BIND 2 3'], 'FLAT .01 C3 C4 C1 C5', 2),
    ((1, 2, 3), ['BIND 1 2', 'BIND 2 3', 'BIND 1 3'], 'FLAT .01 C3 C4 C1 C5', 1),
    ((5, -2, 3), ['BIND 5 3', 'BIND -2 5'], 'FLAT .01 C7 C3 C1 C5 C4', 2),
])
def test_flat_over_linked_parts_agrees_with_shelxl(parts, binds, restraint, planes, tmp_path):
    """The planes (their atoms and their order, in the lists of both programs), the number of restraints and the Restrained GooF."""
    lsts = run_both(tmp_path, probe.ins_text(fragment(parts), extra=[*binds, restraint], cycles=0, more=3))
    same_goof(lsts, 'Sigma and atoms for FLAT', planes)


@pytest.mark.parametrize('parts,binds,volumes', [
    # the centre C1 in each PART: the volume of the partners of its PART and of PART 0, however BIND links the PARTs
    ((1, 2), [], 2), ((1, 2), ['BIND 1 2'], 2), ((1, 2), ['BIND -1 -2'], 2), ((-1, -2), ['BIND 1 2'], 2), ((1, 2, 3), ['BIND 1 2'], 3),
    ((1, 2, 3), ['BIND 1 2', 'BIND 2 3', 'BIND 1 3'], 3),
])
def test_chiv_of_a_centre_in_linked_parts_agrees_with_shelxl(parts, binds, volumes, tmp_path):
    lsts = run_both(tmp_path, probe.ins_text(fragment(parts, centre=True), extra=[*binds, 'CHIV 2 .01 C1'], cycles=0, more=3))
    same_goof(lsts, 'Atom, chiral volume, sigma and bonded atoms for CHIV', volumes, volumes)


@pytest.mark.parametrize('binds', [[], ['BIND 1 2'], ['BIND -1 -2']])
def test_chiv_of_a_centre_in_part_0_with_partners_in_linked_parts(binds, tmp_path):
    """One volume for each PART of the partners, whether BIND links the PARTs or not."""
    lsts = run_both(tmp_path, probe.ins_text(fragment((1, 2)), extra=[*binds, 'CHIV 2 .01 C1'], cycles=0, more=3))
    same_goof(lsts, 'Atom, chiral volume, sigma and bonded atoms for CHIV', 2, 2)


BIND_FORMS = {'chain-1-2-3': ['BIND 1 2', 'BIND 2 3'], 'chain-2-1-3': ['BIND 1 2', 'BIND 1 3'], 'chain-1-3-2': ['BIND 1 3', 'BIND 2 3'],
              'all': ['BIND 1 2', 'BIND 2 3', 'BIND 1 3'], 'one': ['BIND 1 2'], 'none': []}


def every_cross_pair(command):
    """`command` with each of the 9 pairs C3, C4 with their PARTs written, three to a line (a line of shelxl is 80 characters)."""
    return ['%s %s' % (command, ' '.join('C3^%s C4^%s' % (a, b) for b in 'abc')) for a in 'abc']


DISTANCES = {'DFIX names': ['DFIX 1.5 C3 C4'], 'DFIX parts': every_cross_pair('DFIX 1.5'), 'DANG names': ['DANG 2.5 C3 C4'],
             'DANG parts': every_cross_pair('DANG 2.5'), 'SADI names': ['SADI C3 C4 C1 C2'],
             'SADI parts': ['SADI C3^a C4^b C3^b C4^c C3^a C4^c C1 C2']}


def distance_rows(lst):
    """The DFIX and DANG of the table of the restraints (MORE 3): (the command, the atom pairs) of each."""
    return sorted(' '.join(line.split()[4:]) for line in lst.splitlines()
                  if re.match(r'\s+[\d.]+\s+[\d.]+\s+[-\d.]+\s+[\d.]+\s+(DFIX|DANG) ', line))


def compare_distances(form, command, tmp_path):
    """DFIX, DANG or SADI over C3, C4 in the PARTs 1, 2 and 3 with the BIND of `form`: the number of restraints, the pairs of DFIX and
    DANG, the groups of SADI, shelxl and takanawa."""
    site = {'C8': (.8, 1., 1.9), 'C9': (.2, 2.2, 1.8), 'C1': (2, 2, 2), 'C2': (3.45, 2.2, 2), 'C3': (4.1, 3.5, 2.1), 'C4': (5.5, 3.6, 2.3)}
    shift = {1: (0, 0, 0), 2: (.1, -.2, .75), 3: (-.05, .3, -.7)}
    items = [(n, 0, site[n]) for n in ('C8', 'C9', 'C1', 'C2')]
    items += [(n, q, tuple(a + b for a, b in zip(site[n], shift[q]))) for q in (1, 2, 3) for n in ('C3', 'C4')]
    ins = probe.ins_text(items, extra=[*BIND_FORMS[form], *command], latt=-1)
    lsts = run_both(tmp_path, ins)
    counts = [int(re.search(r'for +(\d+) restraints', lst)[1]) for lst in lsts]
    assert counts[0] == counts[1]
    assert distance_rows(lsts[0]) == distance_rows(lsts[1])
    assert probe.shelxl_groups(lsts[0]) == probe.product_groups(ins)
    return counts[0]


@pytest.mark.parametrize('form,command,restraints', [('chain-1-2-3', 'DFIX parts', 7), ('all', 'SADI names', 45), ('one', 'DANG names', 5)])
def test_distances_over_three_parts_of_a_chain_are_those_of_shelxl(form, command, restraints, tmp_path):
    """The PARTs 1 and 2, 2 and 3 are linked by BIND, 1 and 3 are not: the pairs of each two PARTs are made or not each by itself."""
    assert compare_distances(form, DISTANCES[command], tmp_path) == restraints


@pytest.mark.slow
@pytest.mark.parametrize('form', list(BIND_FORMS))
@pytest.mark.parametrize('command', list(DISTANCES))
def test_distances_over_three_parts_every_form_is_that_of_shelxl(form, command, tmp_path):
    compare_distances(form, DISTANCES[command], tmp_path)


def test_flat_with_a_part_of_other_names_is_a_plane_of_its_own(tmp_path):
    """BIND 1 2 links the PARTs 1 and 2, which have the names C3 and C4; the PART 3 has the names D3 and D4: two planes, that of the
    PART 3 first (the plane of the first PART of the list is the last)."""
    items = fragment((1, 2)) + [('D' + name[1:], 3, (x + .2, y - .3, z + 1.4)) for name, (x, y, z) in SITES.items() if name in ('C3', 'C4', 'C7')]
    lsts = run_both(tmp_path, probe.ins_text(items, extra=['BIND 1 2', 'FLAT .01 C3 C4 D3 D4 C1 C5'], cycles=0, more=3, latt=-1))
    same_goof(lsts, 'Sigma and atoms for FLAT', 2, 4)
    assert [probe.shelxl_faces(lst) for lst in lsts][0] == [['D3^c', 'D4^c', 'C1', 'C5'], ['C3^a', 'C3^b', 'C4^a', 'C4^b', 'C1', 'C5']]


PARTNERS = [(.9, 1.1, -.5), (-1.4, .5, -.3), (.2, -1.3, -.7), (-.2, -.1, 1.5), (-.9, -1.1, -.5)]


def chiv_volumes(tmp_path, centre_part, partners, binds):
    """CHIV of C1 in `centre_part`, with a partner 1.5 A from it in each of the `partners` (their PARTs): (the volumes of shelxl, of takanawa)
    as (the number of restraints, the lines of the CHIV block), and whether either program says that it ignores the centre."""
    atoms = [('C1', centre_part, (5., 5., 5.))] + [(name, part, tuple(5 + d for d in vector))
                                                    for name, part, vector in zip(('C5', 'C6', 'C3', 'C4', 'C7'), partners, PARTNERS)]
    items = [atom for atom in atoms if not atom[1]] + [atom for atom in atoms if atom[1]]
    lsts = run_both(tmp_path, probe.ins_text(items, extra=[*binds, 'CHIV 2 .01 C1'], cycles=0, more=3, latt=-1))
    heading = 'Atom, chiral volume, sigma and bonded atoms for CHIV'
    found = [(int(re.search(r'for +(\d+) restraints', lst)[1]), [' '.join(line.split()) for line in (the_block(lst, heading) or '').splitlines()])
             for lst in lsts]
    assert found[0] == found[1]
    assert 'Bad CHIV' not in lsts[0] and 'CHIV centre' not in lsts[1]
    return found[0]


@pytest.mark.parametrize('partners,binds,volumes', [
    # the centre C1 in PART 1 with BIND 1 2; partners in PART 0 and 0 and 1, and one only in PART 2 (bonded in the table, not in the volume):
    # the volume of the three, and the fourth is left out without a word
    ((0, 0, 1, 2), ['BIND 1 2'], 1),
    # the partners in PART 0 and 1 are 2, the third is in PART 2: no volume, and no `Bad CHIV` (without the BIND it would be one)
    ((0, 1, 2), ['BIND 1 2'], 0),
])
def test_chiv_of_a_centre_in_a_part_with_a_partner_of_a_part_that_bind_links(partners, binds, volumes, tmp_path):
    count, block = chiv_volumes(tmp_path, 1, partners, binds)
    assert count == volumes and len(block) == volumes


SHAPES = [
    (1, (0, 1, 2)), (1, (0, 0, 2)), (1, (1, 2, 2)), (1, (2, 2, 2)), (1, (0, 2, 2)), (1, (0, 0, 1, 2)), (1, (0, 1, 2, 2)), (1, (0, 0, 0, 2)),
    (1, (0, 0, 0)), (1, (0, 0, 1)), (1, (0, 1, 2, 2, 2)), (1, (0, 0, 1, 2, 2)), (0, (0, 0, 1, 2)), (0, (0, 1, 1, 2)), (0, (1, 2, 0)),
    (0, (1, 1, 2)), (0, (0, 1, 1, 2, 2))]


@pytest.mark.slow
@pytest.mark.parametrize('binds', [['BIND 1 2'], ['BIND 1 2', 'BIND 1 3']])
@pytest.mark.parametrize('centre_part,partners', SHAPES + [(1, (2, 3, 3)), (1, (0, 2, 3)), (1, (0, 1, 3))])
def test_chiv_every_form_of_a_centre_with_partners_in_linked_parts_is_that_of_shelxl(centre_part, partners, binds, tmp_path):
    """Fewer than 3 partners in the volume where the bond table has 3 or more: no volume and no warning; 3 in the volume: one (the others
    of the table are left out).  Where the table has 2 partners or fewer, or the volume 4 or more, shelxl writes `Bad CHIV`, and takanawa
    stops the input: those are left out (the last three forms are in the table with 3 only if BIND 1 3 links the third PART)."""
    if len(binds) == 1 and (centre_part, partners) in [(1, (2, 3, 3)), (1, (0, 2, 3)), (1, (0, 1, 3))]:
        pytest.skip('the table has 2 partners or fewer')
    chiv_volumes(tmp_path, centre_part, partners, binds)


@pytest.mark.parametrize('partners,volumes', [((0, 1, 1, 2), 1), ((1, 2, 0), 0), ((1, 1, 2), 0)])
def test_chiv_of_a_centre_in_part_0_without_a_bind_leaves_out_the_parts_with_fewer_than_3_partners(partners, volumes, tmp_path):
    count, block = chiv_volumes(tmp_path, 0, partners, [])
    assert count == volumes and len(block) == volumes


def test_the_groups_of_the_summary_are_in_the_order_of_shelxl(tmp_path):
    """The block of the groups of equal distances in `Summary of restraints for`, without sorting; the inputs have SAME without PART too."""
    compared = 0
    for kind in ('plain', 'ends', 'residues'):
        for seed in range(9000, 9006):
            folder = tmp_path / (kind + str(seed))
            folder.mkdir()
            lsts = run_both(folder, probe.input_text(probe.case(kind, seed), cycles=0, more=3))
            found = [re.search(r'Sigma and equivalent \(non\)bonds for SAME, SADI and NCSY\n(.*?)\n\n\n', lst, re.S) for lst in lsts]
            # (the pairs in the order written: where the lines break is not compared, takanawa warns that it may differ)
            pairs = [re.findall(r'(\S+) - (\S+)', ' '.join(line for line in one[1].splitlines() if '**' not in line)) if one else [] for one in found]
            assert pairs[0] == pairs[1], (kind, seed)
            compared += len(pairs[0]) > 4
    assert compared >= 12
