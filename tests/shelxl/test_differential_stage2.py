"""Reproducible stage-2 restraint combinations against SHELXL."""
import sys
from pathlib import Path

import pytest
from takanawa.dev import shelxl

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'scripts' / 'dev'))
import differential_stage2 as differential

pytestmark = [pytest.mark.shelxl,
              pytest.mark.skipif(shelxl.find() is None, reason='shelxl not installed')]


@pytest.mark.parametrize('seed', [3, 4, 6, 7, 8, 102, 103, 108, 111, 114, 164, 187])
@pytest.mark.parametrize('cycles', [0, 100])
def test_generated_combinations(tmp_path, seed, cycles):
    result = differential.run(seed, cycles, tmp_path)
    assert result['passed'], result


def test_hfix_general_position_name_difference_is_bounded(tmp_path):
    # The three named positions fail spec §2; these bounds only detect regressions.
    from probe_dfix_weights import data
    from probe_dfix_final import run_case
    text = 'TITL synthetic\nCELL 0.71073 30 30 30 90 90 90\nZERR 1 .001 .001 .001 0 0 0\nLATT 1\nSFAC C H\nDISP C 0 0 0\nDISP H 0 0 0\nUNIT 20 6\nL.S. 100\nWGHT .1\nFVAR .9\nHFIX 137 C4\nC1 1 .100000 .100000 .100000 11 .0300\nZ001 1 .129445 .129445 .129445 11 .0300\nZ002 1 .129637 .070363 .070363 11 .0300\nZ003 1 .070170 .129830 .070170 11 .0300\nC2 1 .300000 .100000 .100000 11 .0300\nZ004 1 .329252 .129252 .129252 11 .0300\nZ005 1 .329637 .070363 .070363 11 .0300\nC4 1 .700000 .100000 .100000 11 .0300\nZ008 1 .729252 .129252 .129252 11 .0300\nZ009 1 .767093 .162780 .132589 11 .0300\nHKLF 4\nEND\n'
    hkl = data(text, dmin=2.0, seed=10201)
    result = run_case(tmp_path, 'hfix-reduce-3-100', text, hkl)
    assert result['converged']
    assert result['n_restraints'] == result['shelxl']['n_restraints'] == 0
    limits = {'H4A position (A)': 1.567722,
              'H4B position (A)': 1.567710,
              'H4C position (A)': 1.567719}
    failures = {row['item']: row for row in result['failures']}
    assert set(failures) == set(limits), failures
    for name, limit in limits.items():
        assert 0.001 <= failures[name]['takanawa'] <= limit


def test_polar_case_is_not_a_pass(monkeypatch, tmp_path):
    monkeypatch.setattr(differential, 'generate',
                        lambda seed: ('L.S. 1', '', {'known': 'I-9'}))
    monkeypatch.setattr(differential.final, 'run_case', lambda *args, **kwargs: {
        'rows': [{'ok': True}], 'failures': [], 'n_restraints': 0,
        'shelxl': {'n_restraints': 0}, 'converged': True})
    assert not differential.run(201, 100, tmp_path)['passed']
