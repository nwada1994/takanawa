"""Native SIMU and ISOR compared with SHELXL."""
from pathlib import Path
import sys
import numpy as np
import pytest
from takanawa.dev import compare, shelxl

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'scripts/dev'))
import probe_dfix_weights as probe
import probe_dfix_final as final

pytestmark = [pytest.mark.shelxl,
              pytest.mark.skipif(shelxl.find() is None, reason='shelxl not installed')]


@pytest.mark.parametrize('angles', ['90 90 90', '90 110 90', '75 105 80'])
@pytest.mark.parametrize('command', ['SIMU .004 .008 1.7 C1 > C5', 'ISOR .005 .01 C1 > C5'])
@pytest.mark.parametrize('cycles', [0, 100])
def test_against_shelxl(angles, command, cycles, tmp_path, monkeypatch):
    import probe_sadi_final
    monkeypatch.setattr(compare, '_parameters', probe_sadi_final.checked_parameters)
    text = probe.micro('centric', 2).replace('90 90 90', angles, 1)
    hkl = probe.data(text, dmin=1.1)
    _, eq = probe.state(text, hkl)
    text = probe.base.scenarios.with_osf(text, np.sqrt(eq['k']))
    text = shelxl.edited(text, ls_cycles=cycles, add=[command, 'MORE 3'])
    if angles == '75 105 80':
        # C4--C5 lies between the default radius cutoffs (spec 6.5, D-22).
        text = shelxl.edited(text, add=['BIND C4 C5'])
    result = final.run_case(tmp_path, 'adp', text, hkl, statistics_only=cycles == 0)
    assert result['n_restraints'] == result['shelxl']['n_restraints'] > 0
    assert not result['failures']
    if cycles:
        assert result['converged']


@pytest.mark.parametrize('angles', ['90 90 90', '90 110 90', '75 105 80'])
@pytest.mark.parametrize('isotropic', ['C1 C2 C3 C4 C5', 'C2 C3'])
@pytest.mark.parametrize('cycles', [0, 100])
def test_isotropic_atoms_against_shelxl(angles, isotropic, cycles, tmp_path, monkeypatch):
    """A pair of isotropic atoms has one row (`SIMU Uiso C1 C2`), one with an anisotropic atom six; the rows pull (the U of the data differ
    by much more than the sigma), so the weight of a row shows in the U and in their su."""
    import re
    import probe_sadi_final
    monkeypatch.setattr(compare, '_parameters', probe_sadi_final.checked_parameters)
    text = probe.micro('centric', 2).replace('90 90 90', angles, 1)
    for k, name in enumerate(isotropic.split()):
        text = re.sub(r'(?m)^(%s +1 +\S+ +\S+ +\S+ +\S+) .*=\n.*$' % name, r'\1 %.3f' % (.03 + .012 * (k % 3)), text)
    hkl = probe.data(text, dmin=1.1)
    _, eq = probe.state(text, hkl)
    text = probe.base.scenarios.with_osf(text, np.sqrt(eq['k']))
    text = shelxl.edited(text, ls_cycles=cycles, add=['SIMU .004 .008 1.7 C1 > C5', 'MORE 3'])
    if angles == '75 105 80':
        text = shelxl.edited(text, add=['BIND C4 C5'])
    result = final.run_case(tmp_path, 'adp', text, hkl, statistics_only=cycles == 0)
    assert result['n_restraints'] == result['shelxl']['n_restraints'] > 0
    assert not result['failures']
    if cycles:
        assert result['converged']
        return
    from takanawa import job
    folder = tmp_path / 'takanawa' / 'adp'
    job.run(str(folder / 't'), threads=1)
    table = [re.findall(r'(?m)^ +(-?\d\.\d{4} +\d\.\d{4} +SIMU \S+ \S+ \S+) *$', (d / 't.lst').read_text(encoding='latin-1'))
             for d in (tmp_path / 'shelxl' / 'adp', folder)]
    # (the order of the pairs may differ: a warning says so)
    assert sorted(table[0]) == sorted(table[1]) and any('Uiso' in row for row in table[0]), table


@pytest.mark.parametrize('names', ['C1 > C5', 'C5 C4 C3 C2 C1'])
@pytest.mark.parametrize('riding', ['', 'C3'])
@pytest.mark.parametrize('cycles', [0, 100])
def test_order_of_the_names_and_a_riding_u_against_shelxl(names, riding, cycles, tmp_path, monkeypatch):
    """The order of the two atoms that counts is that of the file, not that of the instruction; an isotropic atom may have a U that rides
    on the atom before it (-1.3)."""
    import re
    import probe_sadi_final
    monkeypatch.setattr(compare, '_parameters', probe_sadi_final.checked_parameters)
    text = probe.micro('centric', 2).replace('90 90 90', '90 110 90', 1)
    for name, u in (('C2', '0.03'), ('C3', '-1.3' if riding else '0.045')):
        text = re.sub(r'(?m)^(%s +1 +\S+ +\S+ +\S+ +\S+) .*=\n.*$' % name, r'\1 ' + u, text)
    hkl = probe.data(text, dmin=1.1)
    _, eq = probe.state(text, hkl)
    text = probe.base.scenarios.with_osf(text, np.sqrt(eq['k']))
    text = shelxl.edited(text, ls_cycles=cycles, add=['SIMU .004 .008 1.7 ' + names, 'MORE 3'])
    result = final.run_case(tmp_path, 'adp', text, hkl, statistics_only=cycles == 0)
    assert result['n_restraints'] == result['shelxl']['n_restraints'] > 0
    assert not result['failures']
    assert not cycles or result['converged']


@pytest.mark.parametrize('cycles', [0, 100])
def test_triclinic_isor_boundary_connectivity(cycles, tmp_path):
    import re
    import probe_isor_triclinic as diagnostic
    text, hkl = diagnostic.case('75 105 80', cycles, 'ISOR .02 .04 C5', ['BIND C4 C5'])
    result = final.run_case(tmp_path, 'boundary', text, hkl, statistics_only=cycles == 0)
    assert result['n_restraints'] == result['shelxl']['n_restraints'] == 6
    assert not result['failures']
    if cycles:
        assert result['converged']
    else:
        listing = (tmp_path/'shelxl'/'boundary'/'t.lst').read_text(encoding='latin-1')
        matches = re.findall(r'^\s*(-?\d+\.\d+)\s+(\d+\.\d+)\s+ISOR U(\d\d) C5\s*$', listing, re.M)
        assert len(matches) == 6
        r = probe.base.refinement(text, hkl)
        r.ls.build_up()
        rows = r.ls.similar_adp_rows
        components = {'11': 0, '22': 1, '33': 2, '12': 3, '13': 4, '23': 5}
        for value, sigma, component in matches:
            index = components[component]
            assert rows.delta[index] == pytest.approx(float(value), abs=.00005)
            assert rows.weights[index] == pytest.approx(1/float(sigma)**2)


def test_simu_rigu_combined(tmp_path):
    import probe_restraints_survey as survey
    text = survey.micro()
    hkl = survey.probe.hkl_text(text, d_min=1.0, seed=14)
    text = shelxl.edited(text, ls_cycles=0, add=['MORE 3', 'SIMU .004 .008 2 C1 C2', 'RIGU .004 .008 C1 C2'])
    result = final.run_case(tmp_path, 'combined', text, hkl, statistics_only=True)
    assert result['n_restraints'] == result['shelxl']['n_restraints'] == 9
    assert not result['failures']


def test_simu_distance_cutoff(tmp_path):
    import probe_restraints_survey as survey
    text = survey.micro()
    hkl = survey.probe.hkl_text(text, d_min=1.0, seed=14)
    text = shelxl.edited(text, ls_cycles=0, add=['MORE 3', 'SIMU .004 .008 1.4 C1 > C5'])
    result = final.run_case(tmp_path, 'short', text, hkl, statistics_only=True)
    assert result['n_restraints'] == result['shelxl']['n_restraints'] == 6
    assert not result['failures']


@pytest.mark.parametrize(('angles', 'mixed'), [
    ('75 105 80', False), ('75 105 80', True), ('90 110 90', True),
])
def test_skew_cell_rows_against_listing(angles, mixed, tmp_path):
    import re
    text = probe.micro().replace('90 90 90', angles, 1)
    if mixed:
        lines = text.splitlines()
        i = next(i for i, line in enumerate(lines) if line.startswith('C2 1 '))
        lines[i] = ' '.join(lines[i].split()[:6] + ['.035'])
        del lines[i + 1]
        text = '\n'.join(lines) + '\n'
    hkl = probe.data(text, dmin=1.1)
    _, eq = probe.state(text, hkl)
    text = probe.base.scenarios.with_osf(text, np.sqrt(eq['k']))
    text = shelxl.edited(text, ls_cycles=0, add=['MORE 3', 'SIMU .004 .008 2 C1 C2', 'ISOR .005 .01 C1'])
    result = final.run_case(tmp_path, 'skew', text, hkl, statistics_only=True)
    assert result['n_restraints'] == result['shelxl']['n_restraints'] == 12
    assert not result['failures']
    listing = (tmp_path/'shelxl'/'skew'/'t.lst').read_text(encoding='latin-1')
    matches = re.findall(r'^\s*(-?\d+\.\d+)\s+\d+\.\d+\s+(SIMU|ISOR) U(11|22|33|12|13|23)\b', listing, re.M)
    assert len(matches) == 12
    r = probe.base.refinement(text, hkl)
    r.ls.build_up()
    delta = r.ls.similar_adp_rows.delta
    components = {'11': 0, '22': 1, '33': 2, '12': 3, '13': 4, '23': 5}
    for value, kind, component in matches:
        offset = 0 if kind == 'SIMU' else 6
        actual = delta[offset + components[component]] * (-1 if kind == 'SIMU' else 1)
        assert actual == pytest.approx(float(value), abs=.000051)


@pytest.mark.parametrize(('symmetry', 'site'), [
    ('SYMM -x,y,-z', '0 .133333333 0'),
    ('', '0 0 0'),
    ('SYMM x,-y,z', '.142857143 0 .125'),
])
@pytest.mark.parametrize('cycles', [0, 100])
def test_isor_on_special_position(symmetry, site, cycles, tmp_path, monkeypatch):
    import re
    import probe_restraints_survey as survey
    import probe_sadi_final
    monkeypatch.setattr(compare, '_parameters', probe_sadi_final.checked_parameters)
    text = survey.micro().replace('LATT 1', 'LATT 1\n' + symmetry)
    text = re.sub(r'^(C1 1) \S+ \S+ \S+', lambda m: m[1] + ' ' + site, text, flags=re.M)
    hkl = survey.probe.hkl_text(text, d_min=1.0, seed=54)
    text = shelxl.edited(text, ls_cycles=cycles, add=['ISOR .02 .02 C1', 'MORE 3'])
    result = final.run_case(tmp_path, 'special', text, hkl, statistics_only=cycles == 0)
    assert result['n_restraints'] == result['shelxl']['n_restraints'] == 6
    assert not result['failures']
    if cycles:
        assert result['converged']
    else:
        listing = (tmp_path/'shelxl'/'special'/'t.lst').read_text(encoding='latin-1')
        matches = re.findall(r'^\s*(-?\d+\.\d+)\s+(\d+\.\d+)\s+ISOR U(11|22|33|12|13|23) C1\s*$', listing, re.M)
        assert len(matches) == 6
        r = probe.base.refinement(text, hkl)
        r.ls.build_up()
        rows = r.ls.similar_adp_rows
        components = {'11': 0, '22': 1, '33': 2, '12': 3, '13': 4, '23': 5}
        for value, sigma, component in matches:
            index = components[component]
            assert rows.delta[index] == pytest.approx(float(value), abs=.000051)
            assert rows.weights[index] == pytest.approx(1/float(sigma)**2)


@pytest.mark.parametrize('command', ['SIMU C1 C2 C3', 'SIMU'])
@pytest.mark.parametrize('cycles', [0, 100])
def test_simu_twofold_axis(command, cycles, tmp_path, monkeypatch):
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
    assert result['n_restraints'] == result['shelxl']['n_restraints'] == 12
    assert not result['failures']
    if cycles:
        assert result['converged']


@pytest.mark.parametrize(('command', 'count'), [('ISOR .02 .02 C1', 6), ('SIMU .02 .02 2 C1 C2', 6)])
@pytest.mark.parametrize('cycles', [0, 100])
def test_positive_part_special_adp(command, count, cycles, tmp_path, monkeypatch):
    import re
    import probe_restraints_survey as survey
    import probe_sadi_final
    monkeypatch.setattr(compare, '_parameters', probe_sadi_final.checked_parameters)
    text = survey.micro().replace('LATT 1', 'LATT 1\nSYMM -x,y,-z')
    text = re.sub(r'^(C1 1) \S+ \S+ \S+', r'\1 0 .133333333 0', text, flags=re.M)
    text = re.sub(r'^(C2 1) \S+ \S+ \S+', r'\1 .100000 .133333333 .020000', text, flags=re.M)
    text = text.replace('C1 1 ', 'PART 1\nC1 1 ', 1).replace('C2 1 ', 'PART 0\nC2 1 ', 1)
    hkl = survey.probe.hkl_text(text, d_min=1.0, seed=54)
    text = shelxl.edited(text, ls_cycles=cycles, add=[command, 'MORE 3'])
    result = final.run_case(tmp_path, 'special', text, hkl, statistics_only=cycles == 0)
    assert result['n_restraints'] == result['shelxl']['n_restraints'] == count
    assert not result['failures']
    if cycles:
        assert result['converged']


@pytest.mark.parametrize('angles', ['90 90 90', '90 110 90'])
@pytest.mark.parametrize('first', ['anisotropic', 'isotropic'])
@pytest.mark.parametrize('cycles', [0, 100])
def test_simu_special_mixed_adp(cycles, first, angles, tmp_path, monkeypatch):
    """An anisotropic atom on a twofold axis and an isotropic one beside it, in either order in the file (the isotropic atom first has the
    rows of its own: docs/findings/simu-isor.md)."""
    import re
    import probe_restraints_survey as survey
    import probe_sadi_final
    monkeypatch.setattr(compare, '_parameters', probe_sadi_final.checked_parameters)
    text = survey.micro().replace('LATT 1', 'LATT 1\nSYMM -x,y,-z')
    text = re.sub(r'^(C1 1) \S+ \S+ \S+', r'\1 0 .133333333 0', text, flags=re.M)
    text = re.sub(r'^(C2 1) \S+ \S+ \S+ 11 [^\n]+\n [^\n]+',
                  r'\1 .100000 .133333333 .020000 11 .035', text, flags=re.M)
    text = text.replace('90 90 90', angles, 1)
    if first == 'isotropic':
        lines = text.split('\n')
        at = next(i for i, line in enumerate(lines) if line.startswith('C1 1'))
        lines[at:at + 3] = [lines[at + 2], lines[at], lines[at + 1]]
        text = '\n'.join(lines)
    hkl = survey.probe.hkl_text(text, d_min=1.0, seed=54)
    text = shelxl.edited(text, ls_cycles=cycles, add=['SIMU .02 .02 2 C1 C2', 'MORE 3'])
    result = final.run_case(tmp_path, 'special', text, hkl, statistics_only=cycles == 0)
    assert result['n_restraints'] == result['shelxl']['n_restraints'] == 6
    assert not result['failures']
    if cycles:
        assert result['converged']
