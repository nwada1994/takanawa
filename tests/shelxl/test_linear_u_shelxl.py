"""Coded U and partial fixed ADPs against SHELXL."""

from pathlib import Path
import sys

import pytest

from takanawa.dev import compare, shelxl

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'scripts/dev'))
import probe_linear_compare as probe

pytestmark = [pytest.mark.shelxl,
              pytest.mark.skipif(shelxl.find() is None, reason='shelxl not installed')]


@pytest.mark.parametrize('case', ['basic', 'half', 'negative', 'negative_half', 'fixed',
                                  'iso', 'iso_half', 'iso_negative', 'multi', 'all',
                                  'shared_occ', 'sump', 'delu', 'heldout',
                                  'heldout_fixed', 'heldout_iso', 'riding'])
@pytest.mark.parametrize('cycles', [0, 40])
def test_coded_u(case, cycles, tmp_path):
    result = probe.run(case + ('_ls0' if cycles == 0 else ''), tmp_path)
    assert not result.failures, compare.format_comparison(result)
    if cycles:
        shift = next(row for row in result.rows if row.item == 'max shift/su, last cycle')
        assert shift.shelxl is not None and shift.shelxl <= .001
        assert shift.takanawa == 0.0
