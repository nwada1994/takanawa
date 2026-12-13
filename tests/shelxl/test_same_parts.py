"""SAME over atoms of several PARTs against shelxl: the distance groups, and refinements that they pull (docs/findings/same.md)."""
import re
import sys
from pathlib import Path

import pytest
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
