"""SAME with a residue number, a class or `*`, compared with SHELXL at the initial structure.

The inputs are the synthetic chains of the SAME order study (scripts/dev/probe_same_order.py, docs/findings/same-order.md):
the groups, their order, the representative rows and the number of restraints are those of the table of SHELXL.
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
TABLE = re.compile(r'(?: Disagreeable restraints before cycle\s+1\n.*?\n\n\n)', re.S)


def variant(shape, seed, mode, copies, edit):
    """The study's input; a class or * is written once (the study writes it before every residue)."""
    text, _ = study.make(shape, seed, mode, copies)
    lines, first = [], True
    for line in text.splitlines():
        if line.startswith('SAME') and mode == 'suffix_class':
            if not first:
                continue
            first = False
        lines.append(edit(line))
    return '\n'.join(lines) + '\n'


def unqualified(line):
    return line.replace('_1', '') if line.startswith('SAME') else line


def star(line):
    return unqualified(line).replace('_LIG', '_*') if line.startswith('SAME') else line


def renumbered(line):
    if line.startswith('RESI'):
        parts = line.split()
        parts[1] = {'1': '30', '2': '10', '3': '40', '4': '20'}[parts[1]]
        return ' '.join(parts)
    return unqualified(line)


CASES = {
    'class_three_explicit': ('chain5', 700, 'suffix_class', 3, lambda line: line),
    'class_three': ('chain5', 700, 'suffix_class', 3, unqualified),
    'class_four': ('chain5', 800, 'suffix_class', 4, unqualified),
    'star_four': ('chain5', 800, 'suffix_class', 4, star),
    'class_four_numbers': ('chain5', 800, 'suffix_class', 4, renumbered),
    'class_hexagon': ('hexagon', 1210, 'suffix_class', 3, unqualified),
    'class_branch': ('branch3', 1217, 'suffix_class', 4, star),
    'numbers': ('chain5', 300, 'suffix_number', 3, lambda line: line),
}


@pytest.mark.parametrize('name', sorted(CASES))
def test_residue_forms_agree_with_shelxl(name, tmp_path):
    shape, seed, mode, copies, edit = CASES[name]
    text = variant(shape, seed, mode, copies, edit)
    hkl = survey.probe.hkl_text(text, d_min=2.0, seed=41)
    result = survey.run_one(tmp_path / 'shelxl', name, text, hkl)
    dest = tmp_path / 'takanawa' / name
    dest.mkdir(parents=True)
    (dest / 't.ins').write_text(text, encoding='latin-1')
    (dest / 't.hkl').write_text(hkl, encoding='latin-1')
    stream = io.StringIO()
    assert job.run(str(dest / 't'), threads=1, stream=stream) == 0
    assert 'residue suffix' not in stream.getvalue()
    expected = BLOCK.findall((tmp_path / 'shelxl' / name / 't.lst').read_text(encoding='latin-1'))
    actual = BLOCK.findall((dest / 't.lst').read_text(encoding='latin-1'))
    assert len(expected) == len(actual) == 1
    assert expected[0] == actual[0]
    count = re.search(r'Restrained GooF =\s+\S+ for\s+(\d+) restraints',
                      (dest / 't.lst').read_text(encoding='latin-1'))
    assert int(count[1]) == result['n_restraints']
