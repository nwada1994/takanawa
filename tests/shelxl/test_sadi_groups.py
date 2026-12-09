"""Compare native groups with the SHELXL equivalent-distance listing."""
import re
import sys
from pathlib import Path
import pytest
from takanawa.dev import shelxl
from takanawa.shelx import insfile
from takanawa.restraints import compile_sadi

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT/'scripts/dev'))
import probe_dfix_weights as p

pytestmark = [pytest.mark.shelxl,
              pytest.mark.skipif(shelxl.find() is None, reason='shelxl not installed')]


@pytest.mark.parametrize('lines', [
    ['SADI .02 C1 C2 C2 C3', 'SADI .02 C3 C4 C3 C5', 'SADI .02 C3 C2 C4 C3'],
    ['SADI .02 C1 C2 C2 C3', 'SADI .03 C3 C2 C3 C4'],
])
def test_groups_against_listing(lines, tmp_path):
    text = p.shelxl.edited(p.micro(), ls_cycles=1, add=['MORE 3']+lines)
    hkl = p.data(p.micro())
    p.survey.run_one(tmp_path, 'case', text, hkl, False)
    lst = (tmp_path/'case'/'t.lst').read_text(encoding='latin-1')
    section = lst.split('Sigma and equivalent (non)bonds for SAME, SADI and NCSY', 1)[1].split('\n\n', 1)[0]
    printed = []
    for line in section.splitlines():
        match = re.match(r'\s*(0\.\d+)\s+(.*)', line)
        if match:
            pairs = re.findall(r'(C\d+)\s*-\s*(C\d+)', match.group(2))
            printed.append((float(match.group(1)), frozenset(frozenset(x) for x in pairs)))
    ins = insfile.read(text)
    expected = [(g.sigma, frozenset(frozenset(ins.atoms[r.index].name for r in pair)
                                  for pair in g.pairs)) for g in compile_sadi(ins)]
    assert sorted(printed, key=lambda x:x[0]) == sorted(expected, key=lambda x:x[0])
