"""Ranges over PARTs and AFIX 66 rings of real structures, as they are deposited (spec §2): COD 2023025 (two AFIX 66 rings that
overlap in PART 1 and 2, with `SIMU .01 C15 > C21a` and `DELU .01 C15 > C21a` from PART 1 to PART 2; only ACTA is taken out) and COD 2023091
(HKLF 5, `SIMU 0.02 0.04 C3 > O1A` and `ISOR` over PARTs, not used for any rule).  The Restrained GooF and the number of restraints
agree; the coordinates of the two overlapping rings differ by up to 0.0005 A (docs/findings/owner-reports.md, correction 4).

Slow and only where shelxl is installed:  env/bin/python -m pytest -m slow tests/shelxl/test_part_ranges_cod.py
"""
import math
from pathlib import Path

import pytest
from takanawa.dev import cifref, compare, shelxl

DATA = Path(__file__).parents[1] / 'data' / 'cod'

pytestmark = [pytest.mark.shelxl, pytest.mark.slow,
              pytest.mark.skipif(shelxl.find() is None, reason='shelxl not installed')]


RING_ATOMS = {'C%d%s' % (n, part) for n in range(15, 21) for part in ('', 'A')} | {'H%d%s' % (n, p) for n in (16, 17, 19, 20) for p in 'AB'}


def ring_coordinate(row, cell=(19.7046, 15.3891, 14.1279), beta=113.801, limit=0.0006):
    """A coordinate of an atom of the overlapping rings of 2023025 that differs by up to `limit` A."""
    parts = row.item.split()
    if len(parts) != 2 or parts[1] not in 'xyz' or not isinstance(row.shelxl, (int, float)):
        return False
    axis = 'xyz'.index(parts[1])
    length = cell[axis] * (math.sin(math.radians(beta)) if axis != 1 else 1)
    return parts[0] in RING_ATOMS and abs(row.shelxl - row.takanawa) * length <= limit


@pytest.mark.parametrize('cycles', [0, 10])
def test_2023025_with_the_ranges_over_parts_and_the_rings(cycles, tmp_path):
    path = DATA / 'stage3' / '2023025.cif'
    if not path.exists():
        pytest.skip('COD 2023025 is not in tests/data')
    deposit = cifref.read_deposit(path)
    text = shelxl.with_disp(shelxl.edited(deposit.res_text, drop=('ACTA',), ls_cycles=cycles), deposit.reference.dispersion)
    c = compare.compare(text, deposit.hkl_text, tmp_path, name='t', mem='2g')
    structural = [r for r in c.rows if r.item in ('parameters', 'restraints', 'reflections') and not r.ok]
    assert not structural, compare.format_comparison(c)
    # the 361 restraints (SIMU and DELU over the ranges with them) and the 332 parameters
    assert {r.item: r.takanawa for r in c.rows if r.item in ('parameters', 'restraints')} == {'parameters': 332, 'restraints': 361}
    unexpected = [r for r in c.failures if not ring_coordinate(r, limit=0.0006 if cycles else 0.0001)]
    assert not unexpected, compare.format_comparison(c)


def test_2023091_with_the_ranges_over_parts(tmp_path):
    path = DATA / 'hklf5' / '2023091.cif'
    if not path.exists():
        pytest.skip('COD 2023091 is not in tests/data')
    deposit = cifref.read_deposit(path)
    text = shelxl.with_disp(shelxl.edited(deposit.res_text, drop=('ACTA',), ls_cycles=0), deposit.reference.dispersion)
    c = compare.compare(text, deposit.hkl_text, tmp_path, name='t', mem='2g')
    assert not c.failures, compare.format_comparison(c)
