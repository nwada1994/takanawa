"""Native DELU count and converged refinement compared with SHELXL."""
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


@pytest.mark.parametrize('angles', ['90 90 90', '90 110 90'])
@pytest.mark.parametrize('cycles', [0, 100])
def test_delu_against_shelxl(angles, cycles, tmp_path, monkeypatch):
    import probe_sadi_final
    monkeypatch.setattr(compare, '_parameters', probe_sadi_final.checked_parameters)
    text = probe.micro('nonpolar' if angles == '90 90 90' else 'centric', 2)
    text = text.replace('90 90 90', angles, 1)
    hkl = probe.data(text, dmin=1.1)
    _, eq = probe.state(text, hkl)
    text = probe.base.scenarios.with_osf(text, np.sqrt(eq['k']))
    text = shelxl.edited(text, ls_cycles=cycles, add=['DELU .02 .04 C1 > C5', 'MORE 3'])
    result = final.run_case(tmp_path, 'delu', text, hkl, statistics_only=cycles == 0)
    assert result['n_restraints'] == result['shelxl']['n_restraints']
    assert result['n_restraints'] > 0
    assert not result['failures']
    if cycles:
        assert result['converged']


@pytest.mark.parametrize('sigmas', ['.01 .02', '.02 .01', '.01 0', '0 .01'])
def test_triangle_sigma_against_shelxl(sigmas, tmp_path):
    import probe_restraints_survey as survey
    text = survey.micro()
    hkl = survey.probe.hkl_text(text, d_min=1.0, seed=14)
    text = shelxl.edited(text, ls_cycles=0, add=['MORE 3', f'DELU {sigmas} C1 > C5'])
    result = final.run_case(tmp_path, 'triangle', text, hkl, statistics_only=True)
    assert result['n_restraints'] == result['shelxl']['n_restraints'] == 8
    assert not result['failures']


def test_square_delu_against_shelxl(tmp_path):
    # a 4-membered ring C2-C3-C4-C5, with C2 and C5 bonded directly (BIND C2 C5); the 1,3 pairs
    # C2-C4 and C3-C5 are each joined by two two-bond paths, so the DELU restraints of the pair overlap
    import probe_restraints_survey as survey
    text = survey.micro()
    hkl = survey.probe.hkl_text(text, d_min=1.0, seed=14)
    text = shelxl.edited(text, ls_cycles=0,
                         add=['MORE 3', 'FREE C3 C5', 'BIND C2 C5', 'DELU .01 .02 C2 > C5'])
    result = final.run_case(tmp_path, 'square', text, hkl, statistics_only=True)
    assert result['n_restraints'] == result['shelxl']['n_restraints'] == 6
    assert round(result['restrained_goof'], 3) == result['shelxl']['restrained_goof'] == 0.652
    assert not result['failures']


@pytest.mark.parametrize('kind', ['axis', 'inversion'])
@pytest.mark.parametrize('cycles', [0, 100])
def test_delu_special_pair(kind, cycles, tmp_path, monkeypatch):
    import re
    import probe_restraints_survey as survey
    import probe_sadi_final
    monkeypatch.setattr(compare, '_parameters', probe_sadi_final.checked_parameters)
    sym, site = ('SYMM -x,y,-z', '0 .133333333 0') if kind == 'axis' else ('', '0 0 0')
    text = survey.micro().replace('LATT 1', 'LATT 1\n' + sym)
    text = re.sub(r'^(C1 1) \S+ \S+ \S+', lambda m: m[1]+' '+site, text, flags=re.M)
    site2 = '.100000 .133333333 .020000' if kind == 'axis' else '.100000 .040000 .020000'
    text = re.sub(r'^(C2 1) \S+ \S+ \S+', lambda m: m[1]+' '+site2, text, flags=re.M)
    hkl = survey.probe.hkl_text(text, d_min=1.0, seed=54)
    text = shelxl.edited(text, ls_cycles=cycles, add=['DELU C1 C2', 'MORE 3'])
    result = final.run_case(tmp_path, 'special', text, hkl, statistics_only=cycles == 0)
    assert result['n_restraints'] == result['shelxl']['n_restraints'] == 1
    assert not result['failures']
    if cycles:
        assert result['converged']
