"""The inputs of the comparison with SHELXL for partly fixed coordinates (step 22c), without
SHELXL: policy and build must not refuse a form that was compared, and must refuse the forms
the probes name as not compared.  The probes build their input and hand it to
`takanawa.dev.compare.compare`; here that function only checks the input."""
import sys
from pathlib import Path
from types import SimpleNamespace

import pytest

from takanawa.dev import compare
from takanawa.shelx import build, insfile, policy

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'scripts/dev'))
sys.path.insert(0, str(ROOT / 'tests/shelxl'))
import probe_partly_fixed_combinations as combinations
import probe_partly_fixed_compare as general
import probe_partly_fixed_holdout as holdout
import probe_partly_fixed_special as special

COMPARED = [
    (general, 'x'), (general, 'y'), (general, 'z'), (general, 'xy'), (general, 'xz'),
    (general, 'yz'), (general, 'x_ls0'),
    (special, 'axis_sym'), (special, 'axis_free'), (special, 'mirror_sym'),
    (special, 'mirror_free'),
    (combinations, 'dfix'), (combinations, 'sadi'), (combinations, 'delu'),
    (combinations, 'rigu'), (combinations, 'eadp'), (combinations, 'part'),
    (combinations, 'afix13'), (combinations, 'afix23'), (combinations, 'afix43'),
    (holdout, 'general'), (holdout, 'mono'), (holdout, 'inversion'), (holdout, 'fourfold'),
    (holdout, 'noncentro_tuning'),
]


def _inputs(module, case, monkeypatch):
    seen = []

    def check(text, hkl, root, **kwargs):
        seen.append(text)
        return SimpleNamespace(failures=[])

    monkeypatch.setattr(compare, 'compare', check)
    module.run(case, Path('unused'))
    return seen[0]


@pytest.mark.parametrize('module,case', COMPARED, ids=[c for _, c in COMPARED])
def test_compared_form_is_not_refused(module, case, monkeypatch):
    text = _inputs(module, case, monkeypatch)
    assert policy.check(insfile.read(text)).errors == []
    assert build.build(text).unsupported == []


def test_afix_137_parent_is_refused(monkeypatch):
    """Compared once (111 items, one outside the criteria, an open difference), not accepted."""
    text = _inputs(combinations, 'afix137', monkeypatch)
    assert policy.check(insfile.read(text)).errors
