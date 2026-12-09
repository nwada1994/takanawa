"""Native FLAT count and converged refinement compared with SHELXL."""
from pathlib import Path
import sys
import numpy as np
import pytest
from takanawa.dev import compare, shelxl
from takanawa import job
from takanawa.shelx import insfile

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT/'scripts/dev'))
import probe_dfix_weights as probe
import probe_dfix_final as final

pytestmark = [pytest.mark.shelxl,
              pytest.mark.skipif(shelxl.find() is None, reason='shelxl not installed')]


FORMS = {
    'explicit': (lambda t: t, 'FLAT .02 C1 C2 C3 C4 C5'),
    'all_residues': (lambda t: t.replace('C1 1', 'RESI 1 LIG\nC1 1'), 'FLAT_* .1 C1 C2 C3 C4 C5'),
    'range': (lambda t: t, 'FLAT .1 C1 > C5'),
}


@pytest.mark.parametrize('form', sorted(FORMS))
@pytest.mark.parametrize('cycles', [0, 100])
def test_flat_against_shelxl(cycles, form, tmp_path, monkeypatch):
    import probe_sadi_final
    monkeypatch.setattr(compare, '_parameters', probe_sadi_final.checked_parameters)
    text = probe.micro('nonpolar', 2)
    hkl = probe.data(text, dmin=1.1)
    _, eq = probe.state(text, hkl)
    text = probe.base.scenarios.with_osf(text, np.sqrt(eq['k']))
    edit, flat = FORMS[form]
    text = shelxl.edited(edit(text), ls_cycles=cycles, add=[flat, 'MORE 3'])
    result = final.run_case(tmp_path, 'flat', text, hkl, statistics_only=cycles == 0)
    assert result['n_restraints'] == result['shelxl']['n_restraints'] == 2
    assert not result['failures']
    if cycles:
        assert result['converged']
        plain = tmp_path / 'without_flat'
        plain.mkdir()
        (plain / 't.ins').write_text(shelxl.edited(text, drop={'FLAT'}))
        (plain / 't.hkl').write_text(hkl)
        job.refine_files(plain / 't.ins', strict=True)
        a = insfile.read((plain / 't.res').read_text())
        b = insfile.read((tmp_path / 'takanawa' / 'flat' / 't.res').read_text())
        assert any(np.linalg.norm(np.array([v.written for v in x.site]) - np.array([v.written for v in y.site])) > 1e-5
                   for x, y in zip(a.atoms, b.atoms))


@pytest.mark.parametrize('kind', ['axis', 'mirror'])
@pytest.mark.parametrize('cycles', [0, 100])
def test_flat_special_position(kind, cycles, tmp_path, monkeypatch):
    import re
    import probe_restraints_survey as survey
    import probe_sadi_final
    monkeypatch.setattr(compare, '_parameters', probe_sadi_final.checked_parameters)
    if kind == 'axis':
        text = survey.micro().replace('LATT 1', 'LATT 1\nSYMM -x,y,-z')
        for name, site in [('C1', '0 .133333333 0'), ('C2', '.100000 .133333333 .020000'),
                           ('C3', '.190000 .180000 .020000')]:
            text = re.sub(r'^('+name+r' 1) \S+ \S+ \S+', lambda m: m[1]+' '+site, text, flags=re.M)
    else:
        text = survey.micro().replace('LATT 1', 'LATT 1\nSYMM x,-y,z')
        for name in ('C1', 'C2', 'C3', 'C4'):
            text = re.sub(r'^('+name+r' 1) (\S+) \S+ (\S+)', r'\1 \2 0 \3', text, flags=re.M)
    hkl = survey.probe.hkl_text(text, d_min=1.0, seed=14)
    text = shelxl.edited(text, ls_cycles=cycles, add=['FLAT C1 C2 C3 C4', 'MORE 3'])
    result = final.run_case(tmp_path, 'special', text, hkl, statistics_only=cycles == 0)
    assert result['n_restraints'] == result['shelxl']['n_restraints'] == 1
    assert not result['failures']
    if cycles:
        assert result['converged']
