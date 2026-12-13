"""FLAT with a class or `*` over several residues, compared with SHELXL at the initial structure.

Four residues of one class numbered 30, 10, 40, 20 in the file (the synthetic hexagons of the SAME order study): SHELXL
makes one plane for each residue, in the order of the residues in the file, wherever the line is.
"""
import io
import re
import sys
from pathlib import Path

import pytest
from takanawa import job
from takanawa.dev import shelxl

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'scripts/dev'))
import probe_restraints_survey as survey
import probe_same_order as study

pytestmark = [pytest.mark.shelxl,
              pytest.mark.skipif(shelxl.find() is None, reason='shelxl not installed')]

BLOCK = re.compile(r'(?: Disagreeable restraints before cycle\s+\d+\n.*?\n\n\n)?'
                   r' Summary of restraints applied in cycle\s+\d+\n.*?\n\n\n', re.S)


def residues(flat, numbers=(30, 10, 40, 20), place='top', classes=None):
    text, _ = study.make('hexagon', 1300, 'suffix_class', 4)
    lines = []
    for line in text.splitlines():
        if line.startswith('SAME'):
            continue
        if line.startswith('RESI'):
            k = int(line.split()[1])
            line = 'RESI %d %s' % (numbers[k - 1], (classes or {}).get(k, 'LIG'))
        lines.append(line)
    where = {'top': 0, 'last': -1}[place]
    positions = [i for i, line in enumerate(lines) if line.startswith('RESI')]
    lines.insert(positions[where] + (1 if place == 'last' else 0), flat)
    return '\n'.join(lines) + '\n'


CASES = {
    'class': dict(flat='FLAT_LIG C1 > C6'),
    'star': dict(flat='FLAT_* C1 > C6'),
    'names': dict(flat='FLAT_LIG C1 C2 C3 C4 C5 C6'),
    'inside_a_residue': dict(flat='FLAT_LIG C1 > C6', place='last'),
    'in_order': dict(flat='FLAT_LIG C1 > C6', numbers=(1, 2, 3, 4)),
    'one_residue_of_another_class': dict(flat='FLAT_LIG C1 > C6', classes={2: 'OLD'}),
}


@pytest.mark.parametrize('name', sorted(CASES))
def test_planes_of_the_residues_agree_with_shelxl(name, tmp_path):
    text = residues(**CASES[name])
    hkl = survey.probe.hkl_text(residues('REM none'), d_min=2.0, seed=41)
    result = survey.run_one(tmp_path / 'shelxl', name, text, hkl)
    dest = tmp_path / 'takanawa' / name
    dest.mkdir(parents=True)
    (dest / 't.ins').write_text(text, encoding='latin-1')
    (dest / 't.hkl').write_text(hkl, encoding='latin-1')
    assert job.run(str(dest / 't'), threads=1, stream=io.StringIO()) == 0
    expected = BLOCK.findall((tmp_path / 'shelxl' / name / 't.lst').read_text(encoding='latin-1'))
    actual = BLOCK.findall((dest / 't.lst').read_text(encoding='latin-1'))
    assert len(expected) == len(actual) == 1
    assert expected[0] == actual[0]
    count = re.search(r'Restrained GooF =\s+\S+ for\s+(\d+) restraints',
                      (dest / 't.lst').read_text(encoding='latin-1'))
    assert int(count[1]) == result['n_restraints']
