"""The substituent of a =CH2 is the one nearest at the start, whatever is nearest later (as SHELXL, compared with it in
tests/shelxl/test_substituent_at_start.py; SHELXL is not needed here)."""
import io
import sys
from pathlib import Path

import numpy as np

from takanawa import job

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'shelxl'))
import swapping_synth


def test_the_plane_of_a_ch2_stays_on_the_substituent_of_the_start(tmp_path):
    ins, hkl = swapping_synth.job('HFIX 93 CB')
    (tmp_path / 't.ins').write_text(ins)
    (tmp_path / 't.hkl').write_text(hkl)
    assert job.run(str(tmp_path / 't'), threads=1, stream=io.StringIO()) == 0
    res = (tmp_path / 't.res').read_text()
    site = {line.split()[0]: 12. * np.array([float(v) for v in line.split()[2:5]])
            for line in res.splitlines() if line.split()[:1] and line.split()[0] in ('CA', 'CB', 'N', 'C', 'HB1', 'HB2')}
    assert np.linalg.norm(site['N'] - site['CA']) > np.linalg.norm(site['C'] - site['CA'])     # they have changed places
    normal = np.cross(site['CB'] - site['CA'], site['N'] - site['CA'])
    normal /= np.linalg.norm(normal)
    for name in ('HB1', 'HB2'):
        assert abs(normal @ (site[name] - site['CB'])) < 2e-3
