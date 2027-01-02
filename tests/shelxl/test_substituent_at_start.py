"""The substituent that orients a =CH2 or a CH3 stays the one that is nearest at the start, as in SHELXL, when another
one comes nearer during the refinement (docs/findings/macromolecules.md)."""
import io
import sys
from pathlib import Path

import pytest
from takanawa import job
from takanawa.dev import shelxl

sys.path.insert(0, str(Path(__file__).resolve().parent))
import swapping_synth

pytestmark = [pytest.mark.shelxl,
              pytest.mark.skipif(shelxl.find() is None, reason='shelxl not installed')]


@pytest.mark.parametrize('instruction', ['HFIX 93 CB', 'HFIX 33 CB'])
def test_hydrogen_atoms_agree_with_shelxl(instruction, tmp_path):
    ins, hkl = swapping_synth.job(instruction)
    for part in ('shelxl', 'takanawa'):
        (tmp_path / part).mkdir()
        (tmp_path / part / 't.ins').write_text(ins)
        (tmp_path / part / 't.hkl').write_text(hkl)
    shelxl.run(tmp_path / 'shelxl', 't', flags=('-t1',), mem='2g')
    assert job.run(str(tmp_path / 'takanawa' / 't'), threads=1, stream=io.StringIO()) == 0
    expected, actual = (swapping_synth.hydrogens((tmp_path / part / 't.res').read_text())
                        for part in ('shelxl', 'takanawa'))
    assert sorted(actual) == sorted(expected) and len(expected) >= 2
    for name, site in expected.items():
        assert actual[name] == pytest.approx(site, abs=3e-4), name
