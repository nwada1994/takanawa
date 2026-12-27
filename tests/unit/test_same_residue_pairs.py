"""SAME with a residue number, a class or `*`: the correspondences and the groups, independent of SHELXL.

The inputs are the synthetic chains of the SAME order study (scripts/dev/probe_same_order.py); the counts and the
order of the groups agree with the tables of SHELXL 2025/1 (tests/shelxl/test_same_residues.py).
"""
import sys
from pathlib import Path

import pytest

from takanawa.shelx import insfile
from test_distance_restraints import refinement

sys.path.insert(0, str(Path(__file__).resolve().parents[2]/'scripts/dev'))
import probe_same_order as study


def chain(copies, mode='suffix_class', seed=700, shape='chain5', edit=lambda line: line, every_line=False):
    text, _ = study.make(shape, seed, mode, copies)
    lines, first = [], True
    for line in text.splitlines():
        if line.startswith('SAME'):
            if not first and not every_line:
                continue
            first = False
        lines.append(edit(line))
    return '\n'.join(lines) + '\n'


def groups(r):
    return [(g.sigma, [tuple(ref.index for ref in pair) for pair in g.pairs]) for g in r.model.sadi_restraints]


def test_class_with_two_residues_matches_the_later_to_the_earlier():
    r = refinement(text=chain(2, edit=lambda l: l.replace('C1_1', 'C1').replace('C2_1', 'C2')
                              .replace('C3_1', 'C3').replace('C4_1', 'C4').replace('C5_1', 'C5')))
    # 4 distances of 1,2 and 3 of 1,3 in each residue, the pairs of residue 2 (atoms 5 to 9) the targets
    assert r.ls.sadi_rows.reported_count == 7
    assert sorted(g.sigma for g in r.model.sadi_restraints) == [.02]*4 + [.04]*3
    for sigma, pairs in groups(r):
        (a, b), (c, d) = pairs
        assert (a + 5, b + 5) == (c, d) or (a, b) == (c + 5, d + 5)


def test_explicit_residue_names_make_every_group_of_two_residues_degenerate():
    # the reference C1_1 ... is residue 1 whatever the residue of the expansion is: with two residues the
    # reference and the target are the same atoms and there is no restraint (class-equal c2_q1_e0)
    r = refinement(text=chain(2))
    assert r.ls.sadi_rows.reported_count == 0


@pytest.mark.parametrize('copies,qualified,count', [(3, False, 21), (3, True, 7), (4, True, 21), (4, False, 42)])
def test_counts_for_three_and_four_residues(copies, qualified, count):
    edit = (lambda l: l) if qualified else (lambda l: l.replace('_1', '') if l.startswith('SAME') else l)
    r = refinement(text=chain(copies, edit=edit))
    assert r.ls.sadi_rows.reported_count == count


def test_star_and_class_are_the_same_residues_without_residue_zero():
    by_class = refinement(text=chain(3, edit=lambda l: l.replace('_1', '') if l.startswith('SAME') else l))
    by_star = refinement(text=chain(3, edit=lambda l: l.replace('_1', '').replace('_LIG', '_*')
                                    if l.startswith('SAME') else l))
    assert groups(by_class) == groups(by_star)


def test_class_ignores_the_residue_numbers_and_the_place_of_the_line():
    # residue numbers 30, 10, 40: the order of the residues is the order of their atoms in the file
    def numbers(line):
        if line.startswith('RESI'):
            parts = line.split()
            parts[1] = {'1': '30', '2': '10', '3': '40'}[parts[1]]
            return ' '.join(parts)
        return line.replace('_1', '') if line.startswith('SAME') else line
    plain = refinement(text=chain(3, edit=lambda l: l.replace('_1', '') if l.startswith('SAME') else l))
    renumbered = refinement(text=chain(3, edit=numbers))
    assert groups(plain) == groups(renumbered)


def test_numbered_suffix_uses_the_atoms_that_follow_the_line():
    # SAME_2 and SAME_3 name residue 1 atoms and match the atoms that follow each line: the two correspondences share
    # the reference distances, 7 groups of three distances, 3 pairs each (suffix_number of the study, 21 restraints)
    r = refinement(text=chain(3, mode='suffix_number', every_line=True))
    assert r.ls.sadi_rows.reported_count == 21
    assert sorted(len(g.pairs) for g in r.model.sadi_restraints) == [3] * 7


def test_class_without_a_second_residue_makes_nothing():
    r = refinement(text=chain(3, edit=lambda l: l.replace('RESI 1 LIG', 'RESI 1 OLD').replace('RESI 2 LIG', 'RESI 2 OLD')
                              .replace('SAME_LIG', 'SAME_LIG').replace('_1', '')))
    assert r.ls.sadi_rows.reported_count == 0


def test_class_names_missing_in_a_residue_skip_that_residue():
    # residue 2 lacks the atom C5: only the other pair of residues is matched
    def edit(line):
        return line.replace('_1', '') if line.startswith('SAME') else line
    text = chain(3, edit=edit)
    lines = text.splitlines()
    index = [i for i, l in enumerate(lines) if l.startswith('RESI 2')][0]
    del lines[index + 5]            # the 5th atom of residue 2 (after the SAME line)
    r = refinement(text='\n'.join(lines).replace('UNIT 15', 'UNIT 14'))
    assert r.ls.sadi_rows.reported_count > 0


def flat_text(flat, numbers=(30, 10, 40, 20), classes=None):
    text, _ = study.make('hexagon', 1300, 'suffix_class', 4)
    lines = []
    for line in text.splitlines():
        if line.startswith('SAME'):
            continue
        if line.startswith('RESI'):
            k = int(line.split()[1])
            line = 'RESI %d %s' % (numbers[k - 1], (classes or {}).get(k, 'LIG'))
        lines.append(line)
    i = next(i for i, line in enumerate(lines) if line.startswith('RESI'))
    lines.insert(i, flat)
    return '\n'.join(lines) + '\n'


def test_flat_class_makes_a_plane_for_each_residue_in_file_order():
    r = refinement(text=flat_text('FLAT_LIG C1 > C6'))
    assert [f.atoms[0].index for f in r.model.flat_restraints] == [0, 6, 12, 18]
    assert [len(f.atoms) for f in r.model.flat_restraints] == [6] * 4
    # residue numbers 30, 10, 40, 20: the first residue of the file is 30
    assert [r.model.ins.atoms[f.atoms[0].index].residue_number for f in r.model.flat_restraints] == [30, 10, 40, 20]


def test_flat_star_and_a_class_with_one_residue_of_another_class():
    star = refinement(text=flat_text('FLAT_* C1 > C6'))
    assert len(star.model.flat_restraints) == 4
    one_less = refinement(text=flat_text('FLAT_LIG C1 > C6', classes={2: 'OLD'}))
    assert [one_less.model.ins.atoms[f.atoms[0].index].residue_number
            for f in one_less.model.flat_restraints] == [30, 40, 20]


def test_flat_class_takes_no_residue_number_on_a_name():
    def planes(line):
        return [[a.index for a in f.atoms] for f in refinement(text=flat_text(line)).model.flat_restraints]
    assert planes('FLAT_LIG C1_10 C2_10 C3_10 C4_10') == planes('FLAT_LIG C1 C2 C3 C4')
    assert len(planes('FLAT_LIG C1 C2 C3 C4')) == 4
