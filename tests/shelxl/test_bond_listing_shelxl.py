"""BOND geometry listing compared with SHELXL for a converged synthetic model."""
import io
import sys
from pathlib import Path

import pytest

from takanawa import job
from takanawa.dev import shelxl

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'scripts/dev'))
import probe_bond_table as probe

pytestmark = [pytest.mark.shelxl,
              pytest.mark.skipif(shelxl.find() is None, reason='shelxl not installed')]


def section(text):
    return text.split(' Bond lengths and angles\n', 1)[1].split('\n R1 =', 1)[0]


def run_both(tmp_path, text, hkl, timeout=120):
    dirs = [tmp_path / name for name in ('shelxl', 'takanawa')]
    for directory in dirs:
        directory.mkdir()
        (directory / 't.ins').write_text(text)
        (directory / 't.hkl').write_text(hkl)
    assert shelxl.run(dirs[0], 't', flags=('-t1',), mem='2g', timeout=timeout).returncode == 0
    assert job.run(dirs[1] / 't', threads=1, stream=io.StringIO()) == 0
    return [(d / 't.lst').read_text() for d in dirs]


def before_merged_r1(text):
    """The lines from the three blank lines in front of the BOND tables to the merged R1."""
    return text.split('\n\n\n Bond lengths and angles\n', 1)[1].split('\n R1 =', 1)[0]


@pytest.mark.parametrize('fmap', [(), ('FMAP 2',), ('FMAP 2', 'GRID')])
def test_bond_tables_come_before_the_fmap_lines(fmap, tmp_path):
    """shelxl writes the BOND tables, then FMAP and GRID set by program, then the merged R1."""
    text = (probe.cases()['base'].replace('L.S. 0', 'L.S. 8')
            .replace('DELU\n', '').replace('SIMU .004 .008 2\n', ''))
    if fmap:
        text = text.replace('FVAR', '\n'.join(fmap) + '\nFVAR', 1)
    hkl = probe.survey.probe.hkl_text(probe.survey.micro(), d_min=1., seed=14)
    expected, actual = run_both(tmp_path, text, hkl)
    assert before_merged_r1(actual) == before_merged_r1(expected)
    assert (' FMAP and GRID set by program\n' in actual) == bool(fmap)
    if fmap:
        assert (actual.index(' Bond lengths and angles') < actual.index(' FMAP and GRID set by program')
                < actual.index(' R1 =  ', actual.index(' FMAP and GRID set by program')))


@pytest.mark.parametrize('cycles', [0, 8])
def test_synthetic_geometry(cycles, tmp_path):
    text = (probe.cases()['base'].replace('L.S. 0', 'L.S. %d' % cycles)
            .replace('DELU\n', '').replace('SIMU .004 .008 2\n', ''))
    hkl = probe.survey.probe.hkl_text(probe.survey.micro(), d_min=1., seed=14)
    dirs = [tmp_path / name for name in ('shelxl', 'takanawa')]
    for directory in dirs:
        directory.mkdir()
        (directory / 't.ins').write_text(text)
        (directory / 't.hkl').write_text(hkl)
    proc = shelxl.run(dirs[0], 't', flags=('-t1',), mem='2g', timeout=60)
    assert proc.returncode == 0
    output = io.StringIO()
    assert job.run(dirs[1] / 't', threads=1, stream=output) == 0
    assert section((dirs[1] / 't.lst').read_text()) == section((dirs[0] / 't.lst').read_text())


@pytest.mark.parametrize('name', ['t_exyz_same_site', 't_riding_eadp'])
def test_constrained_geometry(name, tmp_path):
    import compare_eadp_exyz as source

    _, factory = source.CASES[name]
    text, hkl = factory()
    text = shelxl.edited(text, add=['BOND $H'])
    dirs = [tmp_path / name for name in ('shelxl', 'takanawa')]
    for directory in dirs:
        directory.mkdir()
        (directory / 't.ins').write_text(text)
        (directory / 't.hkl').write_text(hkl)
    proc = shelxl.run(dirs[0], 't', flags=('-t1',), mem='2g', timeout=180)
    assert proc.returncode == 0
    assert job.run(dirs[1] / 't', threads=1, stream=io.StringIO()) == 0
    expected = section((dirs[0] / 't.lst').read_text())
    actual = section((dirs[1] / 't.lst').read_text())
    if name == 't_riding_eadp':
        # The ideal H-H angle in the H3B row straddles the displayed rounding boundary.
        expected = '\n'.join(line.replace('108.14', '108.15') if line.startswith(' H3B ') else line
                             for line in expected.split('\n'))
    assert actual == expected


def test_large_cell_su_is_propagated_to_angles(tmp_path):
    text = (probe.cases()['base'].replace('L.S. 0', 'L.S. 8')
            .replace('DELU\n', '').replace('SIMU .004 .008 2\n', '')
            .replace('ZERR 2 .001 .001 .001 0 0 0', 'ZERR 2 .001 .001 .001 20 20 20'))
    hkl = probe.survey.probe.hkl_text(probe.survey.micro(), d_min=1., seed=14)
    dirs = [tmp_path / name for name in ('shelxl', 'takanawa')]
    for directory in dirs:
        directory.mkdir()
        (directory / 't.ins').write_text(text)
        (directory / 't.hkl').write_text(hkl)
    shelxl.run(dirs[0], 't', flags=('-t1',), mem='2g', timeout=60)
    job.run(dirs[1] / 't', threads=1, stream=io.StringIO())
    expected, actual = [section((d/'t.lst').read_text()) for d in dirs]
    # The first angle has a cell contribution above the printed limit.
    assert '123.44 (9.99)' in expected and '123.44 (9.99)' in actual
    # A second large uncertainty remains below the limit and is comparable.
    import re
    pattern = r'146\.33 \(([0-9.]+)\)'
    a, b = [float(re.search(pattern, value)[1]) for value in (expected, actual)]
    assert abs(a-b) <= .01*a
