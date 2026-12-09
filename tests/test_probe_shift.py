"""Numerical guards for the development-only shift-history experiment."""

import sys
import os
from pathlib import Path

import numpy as np

_path, _environment = sys.path[:], dict(os.environ)
try:
    sys.path.insert(0, str(Path(__file__).parents[1] / "scripts" / "dev"))
    from probe_shift_cycles import history_step, tables
finally:
    sys.path[:] = _path
    os.environ.clear()
    os.environ.update(_environment)


def test_division_free_history_matches_the_ratio_rule():
    rng = np.random.default_rng(52)
    current = rng.normal(size=2000)
    previous = rng.normal(size=2000)
    expected = np.clip(.75 + .25 * previous / current, .5, 1) * current
    np.testing.assert_allclose(history_step(current, previous), expected, atol=1e-15)


def test_history_handles_zero_and_subnormal_shifts_without_division():
    current = np.array([0., -0., 1e-320, -1e-320])
    previous = np.array([1., -1., -1., 1.])
    with np.errstate(all="raise", under="ignore"):
        result = history_step(current, previous)
    np.testing.assert_array_equal(result, np.array([0., 0., .5e-320, -.5e-320]))


def test_component_history_can_leave_the_constraint_tangent_space():
    tangent = np.array([[1., 0.], [0., 1.], [1., 1.]])
    current, previous = np.array([1., 1.]), np.array([10., 0.])
    clipped = history_step(tangent @ current, tangent @ previous)
    projected, *_ = np.linalg.lstsq(tangent, clipped, rcond=None)
    assert np.max(abs(tangent @ projected - clipped)) > .08
    assert not np.allclose(clipped, tangent @ history_step(current, previous))


def test_cycle_table_parser_keeps_osf_torsion_and_all_cycles():
    header = "N      value        esd    shift/esd  parameter\n"
    body = ("     1     1.00000     0.01000     2.000    OSF\n"
            "     2    -0.00100     0.02000    -0.050   tors H1\n"
            " Mean shift/esd =   1.025  Maximum =     2.000 for  OSF\n")
    parsed = tables(header + body + header + body)
    assert len(parsed) == 2
    assert set(parsed[0]["rows"]) == {"OSF", "TORS H1"}
    assert parsed[0]["maximum_label"] == "for  OSF"
