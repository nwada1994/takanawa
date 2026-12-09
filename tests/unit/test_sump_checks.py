"""The audited comparison of the SUMP runs must not report success for an incomplete table."""
from pathlib import Path
import types

import pytest

from takanawa.dev import compare


@pytest.fixture
def checks(monkeypatch):
    scripts = Path(__file__).resolve().parents[2] / 'scripts/dev'
    monkeypatch.syspath_prepend(str(scripts))
    import probe_sump_checks
    return probe_sump_checks


def test_atoms_of_one_label_stop_the_comparison(checks):
    atoms = [types.SimpleNamespace(label='C5'), types.SimpleNamespace(label='c5')]
    ins = types.SimpleNamespace(atoms=atoms, fvar=[1.0])
    with pytest.raises(RuntimeError, match='labels are not unique'):
        checks.checked_parameters(compare.Comparison('x'), None, ins, ins, types.SimpleNamespace())
