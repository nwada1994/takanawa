"""With every restrained atom held fixed and the restraints dropped, SHELXL's
converged model must also be converged for takanawa's data term: the first
cycle's shifts are a small fraction of an su (SHELXL reports 0.001 at its last
cycle).  This tests weights, merging, scattering, constraints and riding
hydrogens together.  Slow: one full cycle per structure."""

from pathlib import Path

import pytest

from takanawa.dev import cifref, regression

DATA = Path(__file__).parent.parent / "data"
CIFS = sorted(DATA.glob("*.cif"))


@pytest.mark.regression
@pytest.mark.slow
@pytest.mark.parametrize("path", CIFS, ids=[p.stem for p in CIFS])
def test_converged_where_unrestrained(path):
    deposit = cifref.read_deposit(path)
    result = regression.run_case(deposit, n_cycles=1, restrained="fixed")
    assert result.cycles[0].max_shift_over_su < 0.05
