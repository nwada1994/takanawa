"""Partially fixed coordinates against SHELXL."""
from pathlib import Path
import sys

import pytest
from takanawa.dev import compare, shelxl

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'scripts/dev'))
import probe_partly_fixed_compare as general
import probe_partly_fixed_combinations as combinations
import probe_partly_fixed_special as special

pytestmark = [pytest.mark.shelxl,
              pytest.mark.skipif(shelxl.find() is None, reason='shelxl not installed')]


@pytest.mark.parametrize('case', ['x', 'y', 'z', 'xy', 'xz', 'yz', 'x_ls0'])
def test_general(case, tmp_path):
    result = general.run(case, tmp_path)
    assert not result.failures, compare.format_comparison(result)


@pytest.mark.parametrize('case', ['axis_sym', 'axis_free', 'mirror_sym', 'mirror_free'])
def test_special(case, tmp_path):
    result = special.run(case, tmp_path)
    assert not result.failures, compare.format_comparison(result)


@pytest.mark.parametrize('case', ['dfix', 'sadi', 'delu', 'rigu', 'eadp', 'part',
                                  'afix13', 'afix23', 'afix43'])
def test_combinations(case, tmp_path):
    result = combinations.run(case, tmp_path)
    assert not result.failures, compare.format_comparison(result)
