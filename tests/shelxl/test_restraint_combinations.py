"""Mixed restraints on a twelve-atom synthetic structure."""
import io
import re
import sys
from pathlib import Path

import pytest
from takanawa import job
from takanawa.dev import shelxl

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'scripts/dev'))
import probe_restraint_combo_synthetic as combo
import probe_dfix_final as final

pytestmark = [pytest.mark.shelxl,
              pytest.mark.skipif(shelxl.find() is None, reason='shelxl not installed')]


@pytest.mark.parametrize('angles,cycles', [('90 90 90', 0), ('90 90 90', 100),
                                         ('90 110 90', 100), ('75 105 80', 0),
                                         ('75 105 80', 100)])
def test_mixed_restraints(tmp_path, angles, cycles):
    text, hkl = combo.case(angles, cycles)
    result = final.run_case(tmp_path, 'mixed', text, hkl, statistics_only=cycles == 0)
    assert result['n_restraints'] == result['shelxl']['n_restraints'] == 17
    assert not result['failures']
    if cycles:
        assert result['converged']
        assert any(row.get('ok') is True and not row.get('summary') for row in result['rows'])
    if angles == '90 90 90':
        dest = tmp_path / 'takanawa' / 'mixed'
        job.run(str(dest / 't'), threads=1, stream=io.StringIO())
        def blocks(path):
            text = path.read_text(encoding='latin-1')
            return re.findall(r'(?: Disagreeable restraints before cycle\s+\d+\n.*?\n\n\n)?'
                              r' Summary of restraints applied in cycle\s+\d+\n.*?\n\n\n', text, re.S)
        expected = blocks(tmp_path / 'shelxl' / 'mixed' / 't.lst')
        actual = blocks(dest / 't.lst')
        assert expected and actual
        assert (expected[0], expected[-1]) == (actual[0], actual[-1])


def test_distance_table_target_and_sigma_order(tmp_path):
    import probe_restraint_combo_order as order
    from takanawa.dev import shelxl as sh
    _, text, hkl, commands = next(case for case in order.cases() if case[0] == 'sort_keys')
    text = sh.edited(text, add=commands)
    final.run_case(tmp_path, 'ordered', text, hkl, statistics_only=True)
    dest = tmp_path / 'takanawa' / 'ordered'
    job.run(str(dest / 't'), threads=1, stream=io.StringIO())
    pattern = r' Disagreeable restraints before cycle\s+1\n.*? Summary of restraints applied'
    reference = (tmp_path / 'shelxl' / 'ordered' / 't.lst').read_text(encoding='latin-1')
    actual = (dest / 't.lst').read_text(encoding='latin-1')
    assert re.search(pattern, reference, re.S)[0] == re.search(pattern, actual, re.S)[0]
