"""The damping of oscillating shifts (docs/findings/convergence-29.md, docs/findings/shift-rule.md).

From the second cycle on, the shift of each independent parameter (after the limse scaling) becomes
0.75 d + 0.25 d(last cycle), kept between 0.5 d and d; the first cycle applies its shift as it is.
No shelxl here: the end-to-end check against shelxl is the comparison of COD 2020017 and 2237875
(tests/shelxl/test_convergence.py)."""

import numpy as np
import pytest
from cctbx.array_family import flex

from takanawa import refine, reflections
from takanawa.refine import Refinement, damped_shift
from takanawa.shelx import build

from test_build import RES
from test_job import write_hkl


# ------------------------------------------------------------------ the rule

def test_the_first_cycle_has_no_history_and_keeps_its_shift():
    shift = np.array([0.3, -2.0, 0.0])
    assert np.array_equal(damped_shift(shift, None), shift)


def test_a_shift_that_reverses_a_shift_of_the_same_size_is_halved():
    assert damped_shift([1.0, -2.0], [-1.0, 2.0]) == pytest.approx([0.5, -1.0], abs=1e-15)


@pytest.mark.parametrize("previous, expected", [
    (1.0, 1.0),         # the same shift again: as it is
    (3.0, 1.0),         # a smaller shift than the last one of the same sign: as it is (factor 1)
    (0.5, 0.875),       # a larger one: 0.75 d + 0.25 previous
    (0.0, 0.75),
    (-0.2, 0.7),        # a reversal of a smaller shift
    (-1.0, 0.5),
    (-7.0, 0.5),        # of a larger one: the factor does not go below 0.5
])
def test_the_applied_shift_is_075_d_plus_025_previous_between_half_d_and_d(previous, expected):
    assert damped_shift([1.0], [previous])[0] == pytest.approx(expected, abs=1e-15)
    assert damped_shift([-1.0], [-previous])[0] == pytest.approx(-expected, abs=1e-15)


def test_a_shift_of_zero_stays_zero_whatever_the_last_one_was():
    assert list(damped_shift([0.0, 0.0, 0.0], [4.0, -4.0, 0.0])) == [0.0, 0.0, 0.0]


def test_the_rule_is_the_factor_clip_075_plus_025_previous_over_d_between_05_and_1():
    rng = np.random.default_rng(29)
    d = rng.normal(size=500)
    previous = rng.normal(size=500) * 3
    factor = np.clip(0.75 + 0.25 * previous / d, 0.5, 1.0)
    assert damped_shift(d, previous) == pytest.approx(factor * d, rel=1e-12, abs=1e-15)
    assert np.all(np.abs(damped_shift(d, previous)) <= np.abs(d) + 1e-15)
    assert np.all(np.abs(damped_shift(d, previous)) >= 0.5 * np.abs(d) - 1e-15)


def _iterate(x, curvature_ratio, rule, n):
    """A one-parameter least squares whose true curvature is `curvature_ratio` times the
    Gauss-Newton one: the shift is -ratio x, so x goes to (1 - ratio) x each cycle (a period of two
    cycles for the ratio 2).  The shifts as the solver gives them are those of `rule`."""
    previous = None
    for _ in range(n):
        d = np.array([-curvature_ratio * x])
        applied = damped_shift(d, previous) if rule else d
        previous = d
        x += applied[0]
    return x


def test_a_two_cycle_oscillation_is_not_kept_without_the_rule_and_dies_out_with_it():
    assert abs(_iterate(1.0, 2.0, rule=False, n=40)) == pytest.approx(1.0)
    assert abs(_iterate(1.0, 2.1, rule=False, n=40)) > 10          # it grows
    for ratio in (2.0, 2.1, 2.3):
        assert abs(_iterate(1.0, ratio, rule=True, n=40)) < 1e-6, ratio


# ------------------------------------------------------------------ the cycles of a refinement

@pytest.fixture
def shifts(monkeypatch):
    """(what, the shift before the rule, the shift after it) of every call of the rule."""
    seen = []
    original = Refinement._damp_oscillation

    def numbers(step):
        return np.array(step if isinstance(step, np.ndarray) else step.as_numpy_array(), dtype=float)

    def spy(self, step, what):
        before = numbers(step)
        original(self, step, what)
        seen.append((what, before, numbers(step)))

    monkeypatch.setattr(Refinement, "_damp_oscillation", spy)
    return seen


def _refinement(tmp_path, text=None, limse=15.0):
    true_res = RES.replace("WGHT 0.05 1.2", "WGHT 0")
    write_hkl(build.build(true_res), tmp_path / "x.hkl")
    start = (text or true_res).replace("FVAR 1.0 0.7", "FVAR 1.0 0.6").replace(
        "O1 4 0.2 0.3 0.575", "O1 4 0.203 0.302 0.572").replace(
        "CO1 3 0.2 0.3 0.4 11.0 0.02", "CO1 3 0.201 0.299 0.402 11.0 0.02")
    model = build.build(start)
    raw = reflections.read_hklf4((tmp_path / "x.hkl").read_text(),
                                 model.xray_structure.crystal_symmetry())
    fo, _ = reflections.prepare(raw, model.wavelength)
    r = Refinement(model, fo, may_parallelise=False, limse=limse)
    r.evaluate()
    return r


def test_cycle_one_applies_the_shift_as_it_is_and_the_later_ones_the_damped_shift(tmp_path, shifts):
    r = _refinement(tmp_path, limse=2.0)
    r.run(5)
    assert len(shifts) == 5
    assert all(what == ("independent",) for what, _, _ in shifts)
    assert np.array_equal(shifts[0][1], shifts[0][2])
    for last, now in zip(shifts, shifts[1:]):
        # the history is the shift before the rule (not the applied one) of the cycle before
        assert now[2] == pytest.approx(damped_shift(now[1], last[1]), rel=1e-12, abs=1e-15)
    # the rule does change a shift here (a test that never touched one would test nothing)
    assert any(not np.array_equal(before, after) for _, before, after in shifts[1:])


def test_the_parameters_move_by_the_shift_the_rule_gives(tmp_path, shifts, monkeypatch):
    r = _refinement(tmp_path)
    r.cycle()                                   # the first cycle: as the solver gives it
    names = r._parameter_names()
    atom = next(sc for sc in r.model.xray_structure.scatterers() if sc.label.upper() == "CO1")
    index = [names.index((axis, "Co1")) for axis in "xyz"]
    monkeypatch.setattr(refine, "damped_shift", lambda shift, previous: 0.5 * np.asarray(shift, dtype=float))
    site = np.array(atom.site)
    r.cycle()
    _, before, after = shifts[1]
    assert after == pytest.approx(0.5 * before, rel=1e-12, abs=1e-15)
    assert np.array(atom.site) - site == pytest.approx(after[index], rel=1e-9, abs=1e-12)
    assert np.abs(after[index]).max() > 1e-6


def _without_osf(cycle):
    """(the largest |shift/su| signed, the mean |shift/su|) of the cycle over the rows of its table other than OSF: the
    shifts that the solver applies.  The listing's own figures include OSF, whose shift is not one of them
    (`Refinement._make_cycle_tables`)."""
    shifts = [p.shift for p in cycle.parameters if p.label != "OSF"]
    return max(shifts, key=abs), sum(abs(x) for x in shifts) / len(shifts)


def test_the_printed_shift_over_su_is_that_of_the_shift_as_applied(tmp_path, monkeypatch):
    """The same state before cycle 2 (cycle 1 applies its shift as it is); the rule halves the shift
    of cycle 2 in one run: the shift/su of the listing is half of that of the other run."""
    printed = []
    for factor in (1.0, 0.5):
        monkeypatch.setattr(refine, "damped_shift",
                            lambda shift, previous, factor=factor: factor * np.asarray(shift, dtype=float))
        r = _refinement(tmp_path)
        r.cycle()
        printed.append(r.cycle())
    first, second = _without_osf(printed[0]), _without_osf(printed[1])
    assert abs(second[0]) == pytest.approx(0.5 * abs(first[0]), rel=1e-9)
    assert second[1] == pytest.approx(0.5 * first[1], rel=1e-9)
    assert abs(second[0]) > 0


def test_the_history_is_dropped_when_the_parameters_change(tmp_path):
    r = _refinement(tmp_path)
    first = flex.double([1.0, -2.0])
    r._damp_oscillation(first, ("independent",))
    assert list(first) == [1.0, -2.0]
    second = flex.double([-1.0, 2.0])
    r._damp_oscillation(second, ("independent",))
    assert list(second) == pytest.approx([-0.5, 1.0])
    # another number of parameters, or other parameters: a first cycle again
    third = flex.double([3.0, 3.0, 3.0])
    r._damp_oscillation(third, ("independent",))
    assert list(third) == [3.0, 3.0, 3.0]
    fourth = np.array([-3.0, -3.0, -3.0])
    r._damp_oscillation(fourth, ("linear", (0, 1, 2)))
    assert list(fourth) == [-3.0, -3.0, -3.0]
    fifth = np.array([3.0, 3.0, 3.0])
    r._damp_oscillation(fifth, ("linear", (0, 1, 2)))
    assert list(fifth) == [1.5, 1.5, 1.5]          # 0.75 * 3 + 0.25 * -3, the lower bound
    sixth = np.array([3.0, 3.0, 3.0])
    r._damp_oscillation(sixth, ("linear", (0, 1, 3)))
    assert list(sixth) == [3.0, 3.0, 3.0]


def test_the_linear_constraint_path_is_damped_too(tmp_path, shifts):
    from test_linear_constraints import _review_refinement
    r = _review_refinement(tmp_path, "21.0")
    r.evaluate()
    r.run(4)
    assert r._linear_transform is not None
    assert len(shifts) == 4
    what = shifts[0][0]
    assert what[0] == "linear" and what[1] == r._linear_keep
    assert all(entry[0] == what for entry in shifts)
    assert np.array_equal(shifts[0][1], shifts[0][2])
    for last, now in zip(shifts, shifts[1:]):
        assert now[2] == pytest.approx(damped_shift(now[1], last[1]), rel=1e-12, abs=1e-15)
    # the rule does change a shift here (a test that never touched one would test nothing)
    assert any(not np.array_equal(before, after) for _, before, after in shifts[1:])


def test_the_printed_shift_over_su_of_the_linear_constraint_path_is_that_of_the_shift_as_applied(tmp_path, monkeypatch):
    """As the test of the standard path above, through `_linear_step`: the state before cycle 2 is
    the same (cycle 1 applies its shift as it is); the rule halves the shift of cycle 2 in one run,
    and the shift/su of the listing, the mean and the largest, is half of that of the other run."""
    from test_linear_constraints import _review_refinement
    printed = []
    for factor in (1.0, 0.5):
        monkeypatch.setattr(refine, "damped_shift",
                            lambda shift, previous, factor=factor: factor * np.asarray(shift, dtype=float))
        r = _review_refinement(tmp_path, "21.0")
        r.evaluate()
        r.cycle()
        printed.append(r.cycle())
        assert r._linear_transform is not None
    first, second = _without_osf(printed[0]), _without_osf(printed[1])
    assert abs(second[0]) > 0
    assert second[0] == pytest.approx(0.5 * first[0], rel=1e-9)
    assert second[1] == pytest.approx(0.5 * first[1], rel=1e-9)
