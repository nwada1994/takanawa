"""Native RIGU rows compared with SHELXL in orthogonal and skew cells."""
from pathlib import Path
import sys
import numpy as np
import pytest
from takanawa.dev import compare, shelxl

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT/'scripts/dev'))
import probe_dfix_weights as probe
import probe_dfix_final as final

pytestmark = [pytest.mark.shelxl,
              pytest.mark.skipif(shelxl.find() is None, reason='shelxl not installed')]


@pytest.mark.parametrize(('angles','cycles'), [('90 90 90',0), ('90 110 90',0), ('75 105 80',0), ('90 110 90',100)])
def test_rigu_against_shelxl(angles, cycles, tmp_path, monkeypatch):
    import probe_sadi_final
    monkeypatch.setattr(compare, '_parameters', probe_sadi_final.checked_parameters)
    text = probe.micro('centric', 2).replace('90 90 90', angles, 1)
    hkl = probe.data(text, dmin=1.1)
    _, eq = probe.state(text, hkl)
    text = probe.base.scenarios.with_osf(text, np.sqrt(eq['k']))
    text = shelxl.edited(text, ls_cycles=cycles, add=['RIGU .004 .008 C1 > C5', 'MORE 3'])
    result = final.run_case(tmp_path, 'rigu', text, hkl, statistics_only=cycles == 0)
    assert result['n_restraints'] == result['shelxl']['n_restraints'] > 0
    assert not result['failures']
    if cycles:
        assert result['converged']
        assert any(row['item'].upper().endswith(' SU') and row['ok'] is not None for row in result['rows'])


@pytest.mark.parametrize('cycles', [0, 100])
def test_rigu_zz_left_out_against_shelxl(cycles, tmp_path, monkeypatch):
    """S1-O2 (1,2) and S1...C3 (1,3) differ by 8 or more in atomic number (decisions D72)."""
    import probe_sadi_final
    monkeypatch.setattr(compare, '_parameters', probe_sadi_final.checked_parameters)
    text = probe.micro('centric', 2).replace('90 90 90', '90 110 90', 1)
    text = text.replace('SFAC C\nDISP C 0 0 0\nUNIT 12',
                        'SFAC C O S\nDISP C 0 0 0\nDISP O 0 0 0\nDISP S 0 0 0\nUNIT 10 1 1')
    text = text.replace('\nC1 1 ', '\nC1 3 ').replace('\nC2 1 ', '\nC2 2 ')
    assert '\nC1 3 ' in text and '\nC2 2 ' in text and 'UNIT 10 1 1' in text
    hkl = probe.data(text, dmin=1.1)
    _, eq = probe.state(text, hkl)
    text = probe.base.scenarios.with_osf(text, np.sqrt(eq['k']))
    text = shelxl.edited(text, ls_cycles=cycles, add=['RIGU .004 .008 C1 > C5', 'MORE 3'])
    result = final.run_case(tmp_path, 'rigu_zz', text, hkl, statistics_only=cycles == 0)
    assert result['n_restraints'] == result['shelxl']['n_restraints'] > 0
    assert not result['failures']
    if cycles:
        assert result['converged']
        assert any(row['item'].upper().endswith(' SU') and row['ok'] is not None for row in result['rows'])


@pytest.mark.parametrize(('command', 'count'), [('RIGU C1 C2 C3', 9), ('RIGU', 12)])
@pytest.mark.parametrize('cycles', [0, 100])
def test_rigu_twofold_axis(command, count, cycles, tmp_path, monkeypatch):
    import re
    import probe_restraints_survey as survey
    import probe_sadi_final
    monkeypatch.setattr(compare, '_parameters', probe_sadi_final.checked_parameters)
    text = survey.micro().replace('LATT 1', 'LATT 1\nSYMM -x,y,-z')
    for name, site in [('C1', '0 .133333333 0'), ('C2', '.100000 .133333333 .020000'),
                       ('C3', '.190000 .180000 .020000')]:
        text = re.sub(r'^('+name+r' 1) \S+ \S+ \S+', lambda m: m[1]+' '+site, text, flags=re.M)
    hkl = survey.probe.hkl_text(text, d_min=1.0, seed=14)
    text = shelxl.edited(text, ls_cycles=cycles, add=[command, 'MORE 3'])
    result = final.run_case(tmp_path, 'special', text, hkl, statistics_only=cycles == 0)
    assert result['n_restraints'] == result['shelxl']['n_restraints'] == count
    assert not result['failures']
    if cycles:
        assert result['converged']
