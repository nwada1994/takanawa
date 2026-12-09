"""Statistics of deposited SHELXL models, recomputed from their CIFs.

Runs on every *.cif in tests/data (not in git; see tests/data/README.md).
Only the deposited model is evaluated here (no refinement cycles), which
checks model building and reflection handling; values must agree with the
CIF to the number of decimals given there.
"""

from pathlib import Path

import pytest

from takanawa.dev import cifref, regression

DATA = Path(__file__).parent.parent / "data"
CIFS = sorted(DATA.glob("*.cif"))

# Known residual difference, see docs/findings/merging.md: the wR2 (all) of 2506278 is
# outside the printing noise of D-52 (weak reflections, not the printing); listed so that new
# regressions stand out.
KNOWN = {("ccdc2506278", "wR2 (all)")}


@pytest.mark.regression
@pytest.mark.parametrize("path", CIFS, ids=[p.stem for p in CIFS])
def test_deposited_model_statistics(path):
    deposit = cifref.read_deposit(path)
    result = regression.run_case(deposit, n_cycles=0)
    print(regression.format_result(result))
    failures = []
    for name, ref, decimals, ours, _, stats, _ in regression.statistics_rows(result):
        ok = regression.agrees_row(name, ref, decimals, ours, stats)
        if ok is False and (deposit.name, name) not in KNOWN:
            failures.append("%s: CIF %s, ours %s" % (name, ref, ours))
    assert not failures, "\n".join(failures)
    assert result.hydrogens.max_distance < 0.005
