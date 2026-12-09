"""SAME native rows compared with SHELXL at the initial structure."""
from pathlib import Path
import sys
import numpy as np
import pytest
from takanawa.dev import shelxl

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT/'scripts/dev'))
import probe_restraint_weight_rule as p

pytestmark = [pytest.mark.shelxl,
              pytest.mark.skipif(shelxl.find() is None, reason='shelxl not installed')]

SITES = np.array([(2,2,2),(3.4,2,2),(4.7,2.5,2),
                  (8,7,6),(9.45,7,6),(10.8,7.55,6)])

@pytest.mark.parametrize('command,count', [
    ('SAME C1 > C3', 3),
    ('SADI .02 C1 C2 C2 C3\nSAME C1 > C3', 7),
    ('FREE C4 C5\nBIND C4 C6\nSAME .03 C1 C2 C3', 3),
])
def test_initial_esds_and_count(command, count, tmp_path):
    text, hkl = p.micro_inputs(SITES, None, 1)
    text = shelxl.edited(text, ls_cycles=1, add=['MORE 3'])
    text = text.replace('\nC4 1 ', '\n'+command+'\nC4 1 ', 1)
    result = p.survey.run_one(tmp_path, 'case', text, hkl, False)
    directory = tmp_path/'case'
    printed = p.base.printed_shifts((directory/'t.lst').read_text(encoding='latin-1'))
    su = p.takanawa_su(directory)
    keys = {f'{parameter} C{atom}' for atom in range(1, 7)
            for parameter in ('X', 'Y', 'Z', 'U11', 'U22', 'U33', 'U23', 'U13', 'U12')}
    assert keys <= printed.keys()
    assert keys <= su.keys()
    # The intensity scale is solved separately and has no takanawa su.
    assert 'OSF' in printed
    assert result['n_restraints'] == count
    r = p.base.refinement(text, hkl)
    r._setup(); r._set_weighting(); r.ls.build_up()
    assert r.n_restraints == count
    assert all(abs(su[k]-printed[k][1]) <=
               (.01*printed[k][1] if printed[k][1] >= .0005 else 0) + .000005
               for k in keys)


@pytest.mark.parametrize('cycles,cell,unverified', [
    (0, '90 90 90', False),
    (1, '90 105 90', False),
    (0, '75 105 80', True),
])
def test_same_table_and_summary(cycles, cell, unverified, tmp_path):
    import io
    import re
    from takanawa import job
    text, hkl = p.micro_inputs(SITES, None, 1)
    text = text.replace('90 90 90', cell, 1)
    if unverified:
        text = text.replace('LATT ', 'EQIV $1 x+1,y,z\nLATT ', 1)
    text = shelxl.edited(text, ls_cycles=cycles, add=['MORE 3',
        'DFIX 2 .04 C1 C2', 'DANG 1.8 .03 C2 C3'])
    text = text.replace('\nC4 1 ', '\nSADI .02 C1 C2 C2 C3\nSAME C1 > C3\nC4 1 ', 1)
    p.survey.run_one(tmp_path/'shelxl', 'case', text, hkl)
    dest = tmp_path/'takanawa'
    dest.mkdir()
    (dest/'t.ins').write_text(text)
    (dest/'t.hkl').write_text(hkl)
    stream = io.StringIO()
    assert job.run(str(dest/'t'), threads=1, stream=stream) == 0
    pattern = re.compile(r'(?: Disagreeable restraints before cycle\s+\d+\n.*?\n\n\n)?'
                         r' Summary of restraints applied in cycle\s+\d+\n.*?\n\n\n', re.S)
    expected = pattern.findall((tmp_path/'shelxl/case/t.lst').read_text(encoding='latin1'))
    actual = pattern.findall((dest/'t.lst').read_text(encoding='latin1'))
    assert expected and actual and expected[0] == actual[0]
    if cycles == 0:
        assert len(expected) == len(actual) == 1
    else:
        assert len(expected) == len(actual) == 2
        assert 'Summary of restraints applied' in actual[-1]
    assert actual[0].index('DANG C2 C3') < actual[0].index('DFIX C1 C2') < actual[0].index('SAME/SADI')
    assert 'restraint tables omitted' not in stream.getvalue()
    # After one monoclinic cycle, value differences can change the representative.
    assert 'SAME/SADI' in actual[-1]
    warning = 'SAME restraint table order may differ from SHELXL'
    assert stream.getvalue().count(warning) == int(unverified)
    assert (dest/'t.lst').read_text().count(warning) == int(unverified)


@pytest.mark.parametrize('special', ['reference', 'target'])
@pytest.mark.parametrize('cycles', [0, 100])
def test_same_special_correspondence(special, cycles, tmp_path, monkeypatch):
    import re
    from takanawa.dev import compare
    import probe_dfix_final as final
    import probe_sadi_final
    import probe_restraints_survey as survey
    monkeypatch.setattr(compare, '_parameters', probe_sadi_final.checked_parameters)
    text = survey.micro().replace('LATT 1', 'LATT 1\nSYMM -x,y,-z')
    sites = {'C1': '0 .133333333 0', 'C2': '.100000 .133333333 .020000',
             'C3': '.190000 .180000 .020000', 'C4': '.4 .4 .4',
             'C5': '.5 .4 .42', 'C6': '.59 .446666667 .42'}
    if special == 'target':
        for a, b in [('C1', 'C4'), ('C2', 'C5'), ('C3', 'C6')]:
            sites[a], sites[b] = sites[b], sites[a]
    for name, site in sites.items():
        text = re.sub(r'^('+name+r' 1) \S+ \S+ \S+', lambda m: m[1]+' '+site, text, flags=re.M)
    hkl = survey.probe.hkl_text(text, d_min=1.0, seed=14)
    text = shelxl.edited(text, ls_cycles=cycles, add=['MORE 3'])
    text = text.replace('C4 1 ', 'SAME C1 C2 C3\nC4 1 ', 1)
    result = final.run_case(tmp_path, 'special', text, hkl, statistics_only=cycles == 0)
    assert result['n_restraints'] == result['shelxl']['n_restraints'] == 3
    assert not result['failures']
    if cycles:
        assert result['converged']
