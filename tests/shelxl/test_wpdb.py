"""name.pdb (WPDB) compared with SHELXL, whole files, at L.S. 0 (docs/findings/macromolecules.md)."""
import io
import sys
from pathlib import Path

import pytest
from takanawa import job
from takanawa.dev import shelxl

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import probe
import wpdb_synth

pytestmark = [pytest.mark.shelxl,
              pytest.mark.skipif(shelxl.find() is None, reason='shelxl not installed')]


@pytest.mark.parametrize('line', ['WPDB', 'WPDB 1', 'WPDB -1', 'WPDB -2', 'WPDB 3', 'WPDB 0'])
def test_the_file_is_shelxl_s(line, tmp_path):
    text = wpdb_synth.text(line)
    hkl = probe.hkl_text(wpdb_synth.text('WPDB 0', cycles=2), d_min=.9, seed=1)
    for part in ('shelxl', 'takanawa'):
        (tmp_path / part).mkdir()
        (tmp_path / part / 't.ins').write_text(text)
        (tmp_path / part / 't.hkl').write_text(hkl)
    shelxl.run(tmp_path / 'shelxl', 't', flags=('-t1',), mem='2g')
    assert job.run(str(tmp_path / 'takanawa' / 't'), threads=1, stream=io.StringIO()) == 0
    expected, actual = (tmp_path / part / 't.pdb' for part in ('shelxl', 'takanawa'))
    assert expected.exists() == actual.exists() == (line != 'WPDB 0')
    if expected.exists():
        assert actual.read_text() == expected.read_text()
