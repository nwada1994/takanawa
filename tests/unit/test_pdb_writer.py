"""name.pdb (WPDB), on a made-up structure at L.S. 0.  The lines are as SHELXL writes them (compared with it in
tests/shelxl/test_wpdb.py; SHELXL is not needed here)."""
import io
import sys
from pathlib import Path

import pytest

from takanawa import job
from takanawa.shelx import insfile

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'shelxl'))
import probe
import wpdb_synth


def pdb(tmp_path, line):
    text = wpdb_synth.text(line)
    (tmp_path / 't.ins').write_text(text)
    (tmp_path / 't.hkl').write_text(probe.hkl_text(wpdb_synth.text('WPDB 0', cycles=2), d_min=1.2, seed=1))
    assert job.run(str(tmp_path / 't'), threads=1, stream=io.StringIO()) == 0
    path = tmp_path / 't.pdb'
    return path.read_text().splitlines() if path.exists() else None


def test_the_header_and_the_atoms(tmp_path):
    lines = pdb(tmp_path, 'WPDB -2')
    assert lines[0] == 'CRYST1   12.345   13.456   14.567  90.00 101.50  90.00 P 1 21/c 1     4'
    assert lines[1] == 'SCALE1      0.081004  0.000000  0.016481       0.000000'
    assert lines[4] == 'ATOM      1 CO1          0       2.360   3.364   3.569 1.000  1.95          CO'
    assert lines[5].startswith('ANISOU    1 CO1          0  ') and lines[5].endswith('      CO')
    assert any(line.startswith('ATOM      8  CB AALA     7 ') and ' 0.600' in line for line in lines)
    assert any(line.startswith('ATOM      9  CB BALA     7 ') and ' 0.400' in line for line in lines)
    assert any(line.startswith('ATOM     13 HA2A GLY    12 ') for line in lines)
    assert lines[-1] == 'END' and all(len(line) == 78 for line in lines[4:-1])


@pytest.mark.parametrize('line, atoms, anisotropic', [
    ('WPDB', 12, 2), ('WPDB 2', 12, 2), ('WPDB 1', 12, 0), ('WPDB -1', 14, 0), ('WPDB -2', 14, 2), ('WPDB 3', 12, 0)])
def test_the_number_chooses_hydrogen_atoms_and_anisou(line, atoms, anisotropic, tmp_path):
    lines = pdb(tmp_path, line)
    assert sum(x.startswith('ATOM') for x in lines) == atoms
    assert sum(x.startswith('ANISOU') for x in lines) == anisotropic


def test_wpdb_0_writes_no_file(tmp_path):
    assert pdb(tmp_path, 'WPDB 0') is None


def test_two_numbers_are_refused():
    with pytest.raises(insfile.ShelxError, match='WRONG NUMBER OF NUMERICAL PARAMETERS'):
        insfile.read(wpdb_synth.text('WPDB 2 1'))
