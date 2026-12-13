"""CHIV with a class or `*` over several residues, and with PART, compared with SHELXL at the initial structure.

SHELXL makes the volumes of a class in the order of the residues in the file, naming in turn each atom of the instruction
(C1 of every residue, then C2 of every residue), and it makes one volume for each PART that the centre or its partners are
in: the partners of a centre in PART 0 are those in PART 0 and in that PART.
"""
import io
import re
import sys
from pathlib import Path

import pytest
from takanawa import job
from takanawa.dev import shelxl

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[1] / 'scripts/dev'))
import probe_restraints_survey as survey
from residue_synth import Builder, chiral_centre, placed, rotation

pytestmark = [pytest.mark.shelxl,
              pytest.mark.skipif(shelxl.find() is None, reason='shelxl not installed')]

BLOCK = re.compile(r'(?: Disagreeable restraints before cycle\s+\d+\n.*?\n\n\n)?'
                   r' Summary of restraints applied in cycle\s+\d+\n.*?\n\n\n', re.S)
R = [rotation((1, 2, 3), .7), rotation((3, 1, 2), 1.9), rotation((0, 1, 1), 2.8), rotation((1, 0, 2), 4.0)]
SITES = [(3, 3, 3), (9, 3, 4), (3, 9, 5), (9, 9, 6)]


def residues(six=False):
    b = Builder('chiv residues', shake=.05)
    for number, matrix, site in zip((30, 10, 40, 20), R, SITES):
        b.raw('RESI %d CHI' % number).atoms(placed(chiral_centre(six=six), matrix, site))
    return b


def disordered(arrangement):
    b = Builder('chiv part', shake=.05)
    a = placed(chiral_centre(), R[0], (6, 6, 6))
    c = placed(chiral_centre(), R[1], (6.4, 6.3, 6.2))
    if arrangement == 'two_parts':
        b.raw('PART 1').atoms(a).raw('PART 2').atoms(c).raw('PART 0')
    elif arrangement == 'elsewhere':
        b.atoms(placed(chiral_centre(), R[2], (3, 3, 3))).raw('PART 1')
        b.atoms(placed(chiral_centre(('C11', 'C12', 'C13', 'C14')), R[0], (9, 9, 9))).raw('PART 2')
        b.atoms(placed(chiral_centre(('C21', 'C22', 'C23', 'C24')), R[1], (9.4, 9.2, 9.3))).raw('PART 0')
    elif arrangement == 'partners_in_part_0':
        b.raw('PART 1').atoms(a[:3]).raw('PART 0').atoms(a[3:]).raw('PART 2')
        b.atoms(placed(chiral_centre(('C1', 'C2', 'C3', 'C5')), R[1], (6.5, 6.2, 6.1))[:3]).raw('PART 0')
    elif arrangement == 'centre_in_part_0':
        b.atoms(a[:3]).raw('PART 1').atoms(a[3:]).raw('PART 2')
        b.atoms(placed(chiral_centre(('X', 'Y', 'Z', 'C4')), R[0], (6.1, 6.1, 6.2))[3:]).raw('PART 0')
    elif arrangement == 'negative':
        b.raw('PART -1').atoms(a).raw('PART -2').atoms(c).raw('PART 0')
    elif arrangement == 'residue_each':
        b.raw('RESI 1 CHI', 'PART 1').atoms(a).raw('RESI 2 CHI', 'PART 2').atoms(c).raw('PART 0', 'RESI 0')
    return b


CASES = {
    'class': (lambda: residues(), ['CHIV_CHI 2.5 C1']),
    'star': (lambda: residues(), ['CHIV_* 2.5 C1']),
    'the_same_name_twice': (lambda: residues(), ['CHIV_CHI 2.5 C1 C1']),
    'number': (lambda: residues(), ['CHIV_10 2.5 C1']),
    'two_centres_in_turn': (lambda: residues(True), ['CHIV_CHI 2.5 C1 C2']),
    'two_instructions': (lambda: residues(True), ['CHIV_CHI 2.5 C1', 'CHIV_CHI 2.7 C2']),
    'two_parts': (lambda: disordered('two_parts'), ['CHIV 2.5 C1']),
    'one_atom_of_a_part': (lambda: disordered('two_parts'), ['CHIV 2.5 C1^a', 'CHIV 2.9 C1^b']),
    'part_elsewhere': (lambda: disordered('elsewhere'), ['CHIV 2.5 C1']),
    'partners_in_part_0': (lambda: disordered('partners_in_part_0'), ['CHIV 2.5 C1']),
    'centre_in_part_0': (lambda: disordered('centre_in_part_0'), ['CHIV 2.5 C1']),
    'negative_parts': (lambda: disordered('negative'), ['CHIV 2.5 C1']),
    'residue_each_in_a_part': (lambda: disordered('residue_each'), ['CHIV_CHI 2.5 C1']),
    'residue_each_in_a_part_star': (lambda: disordered('residue_each'), ['CHIV_* 2.5 C1']),
}


@pytest.mark.parametrize('name', sorted(CASES))
def test_volumes_agree_with_shelxl(name, tmp_path):
    make, restraints = CASES[name]
    text = make().text(restraints)
    hkl = survey.probe.hkl_text(make().text(), d_min=1.0, seed=41)
    result = survey.run_one(tmp_path / 'shelxl', name, text, hkl)
    dest = tmp_path / 'takanawa' / name
    dest.mkdir(parents=True)
    (dest / 't.ins').write_text(text, encoding='latin-1')
    (dest / 't.hkl').write_text(hkl, encoding='latin-1')
    assert job.run(str(dest / 't'), threads=1, stream=io.StringIO()) == 0
    expected = BLOCK.findall((tmp_path / 'shelxl' / name / 't.lst').read_text(encoding='latin-1'))
    actual = BLOCK.findall((dest / 't.lst').read_text(encoding='latin-1'))
    assert len(expected) == len(actual) == 1
    # the printed volume of one input is on the boundary of the 4th decimal (2.6513 and 2.6514): compare the names and
    # the numbers with that rounding
    def parse(block):
        rows = [re.match(r'\s+(\S+)\s+(\S+)\s+(\S+)\s+(\S+)\s+CHIV (.*)', line) for line in block.splitlines()]
        return [(m[5], [float(v) for v in m.groups()[:4]]) for m in rows if m]
    left, right = parse(expected[0]), parse(actual[0])
    assert [n for n, _ in left] == [n for n, _ in right]
    assert all(abs(a - b) < 1.5e-4 for (_, x), (_, y) in zip(left, right) for a, b in zip(x, y))
    assert re.sub(r'\d\.\d{4}', 'N', expected[0].split('Summary')[1]) == re.sub(r'\d\.\d{4}', 'N', actual[0].split('Summary')[1])
    count = re.search(r'Restrained GooF =\s+\S+ for\s+(\d+) restraints', (dest / 't.lst').read_text(encoding='latin-1'))
    assert int(count[1]) == result['n_restraints']
