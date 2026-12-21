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


@pytest.mark.parametrize('kind', ['binds', 'flat'])
def test_binds_over_three_to_five_parts_make_the_lists_of_shelxl(kind, tmp_path):
    """PARTs with numbers that do not follow each other, 2 to 5 `BIND m n` in a random graph: the distance groups of SAME (`binds`) and
    the atoms of each plane of FLAT, in their order (`flat`), where takanawa takes the input; it refuses a chain of more than 3 PARTs."""
    found = [probe.compare_faces(seed, tmp_path) if kind == 'flat' else probe.compare_groups(kind, seed, tmp_path) for seed in range(5000, 5014)]
    compared = [one for one in found if one[2] is not None]
    assert not [one for one in compared if one[1] != one[2]]
    assert len(compared) >= 6 and sum(bool(theirs) for _, theirs, _ in compared) >= 6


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
