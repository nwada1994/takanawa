"""Converged CHIV rows against SHELXL on a nonpolar synthetic structure."""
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


@pytest.mark.parametrize('target', [0, .05])
def test_converged_chiv(target, tmp_path, monkeypatch):
    import probe_sadi_final
    monkeypatch.setattr(compare, "_parameters", probe_sadi_final.checked_parameters)
    text = probe.micro('nonpolar', 2)
    hkl = probe.data(text, dmin=1.1)
    _, eq = probe.state(text, hkl)
    text = probe.base.scenarios.with_osf(text, np.sqrt(eq['k']))
    text = shelxl.edited(text, ls_cycles=100,
                         add=['CHIV %s .02 C3' % target, 'MORE 3'])
    result = final.run_case(tmp_path, 'chiv', text, hkl)
    assert result['converged']
    assert result['n_restraints'] == result['shelxl']['n_restraints'] == 1
    assert not result['failures']


@pytest.mark.parametrize('cycles', [0, 100])
def test_chiv_twofold_neighbour(cycles, tmp_path, monkeypatch):
    import re
    import probe_restraints_survey as survey
    import probe_sadi_final
    monkeypatch.setattr(compare, '_parameters', probe_sadi_final.checked_parameters)
    text = survey.micro().replace('LATT 1', 'LATT 1\nSYMM -x,y,-z')
    for name, site in [('C1', '0 .133333333 0'), ('C2', '.100000 .133333333 .020000'),
                       ('C3', '.190000 .180000 .020000'), ('C4', '.100000 .230000 .020000')]:
        text = re.sub(r'^('+name+r' 1) \S+ \S+ \S+', lambda m: m[1]+' '+site, text, flags=re.M)
    hkl = survey.probe.hkl_text(text, d_min=1.0, seed=14)
    text = shelxl.edited(text, ls_cycles=cycles, add=['CHIV .05 .1 C2', 'MORE 3'])
    result = final.run_case(tmp_path, 'special', text, hkl, statistics_only=cycles == 0)
    assert result['n_restraints'] == result['shelxl']['n_restraints'] == 1
    assert not result['failures']
    if cycles:
        assert result['converged']
