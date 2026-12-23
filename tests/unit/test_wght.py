"""The suggestion for the next WGHT (weighting.py) and how the .res carries it."""

import numpy as np
import pytest

from takanawa import job, weighting
from takanawa.dev import shelxl
from takanawa.shelx import build, insfile, write_res

from test_build import RES
from test_job import write_hkl


def synthetic(a0, b0, n=6000, seed=0, scale=1.0, noise="exact"):
    """Fo^2 = Fc^2 + d with d^2 = sigma^2 + (a0 P)^2 + b0 P (the variance of
    the weighting scheme a0, b0), P from Fo^2 itself.  Returns fo_sq, sigma,
    fc_sq as the Refinement has them (Fo^2 and sigma on the scale `scale`)."""
    rng = np.random.default_rng(seed)
    fc_sq = rng.gamma(0.6, 4000.0, n)
    sigma = 0.02 * fc_sq + 2.0
    sign = rng.choice([-1.0, 1.0], n) if noise == "exact" else rng.normal(size=n)
    fo_sq = fc_sq.copy()
    for _ in range(50):
        p = (np.maximum(fo_sq, 0) + 2 * fc_sq) / 3
        fo_sq = fc_sq + sign * np.sqrt(sigma**2 + (a0 * p) ** 2 + b0 * p)
    return fo_sq * scale, sigma * scale, fc_sq


# ---------------------------------------------------------------- groups

def test_groups_are_ordered_by_fc_and_about_equal_in_size():
    fc_sq = np.linspace(0.0, 1.0, 1000) ** 2 * 1e4
    g = weighting.fc_groups(fc_sq)
    assert g.min() == 0 and g.max() == 9
    assert np.all(np.diff(g) >= 0)
    counts = np.bincount(g)
    assert all(95 <= c <= 105 for c in counts)


def test_reflections_with_the_same_fc_stay_together():
    fc_sq = np.concatenate([np.full(300, 1.0), np.linspace(2.0, 100.0, 700)])
    g = weighting.fc_groups(fc_sq)
    assert len(set(g[:300])) == 1


def test_a_group_ends_where_0_999_of_its_share_is_counted():
    """1573263: 2406 reflections up to Fc/Fc(max) = 0.051, of 4816; shelxl
    ends its fifth group there, although 4816/2 = 2408."""
    x = np.concatenate([np.full(2406, 0.0495), np.full(2409, 0.0505), [1.0]])
    g = weighting.fc_groups((100 * x) ** 2)
    assert set(g[:2406]) == {0} and set(g[2406:4815]) == {5} and g[-1] == 9


def test_groups_do_not_depend_on_the_scale_of_fc():
    fc_sq = np.random.default_rng(1).gamma(1.0, 50.0, 2000)
    assert np.array_equal(weighting.fc_groups(fc_sq), weighting.fc_groups(7.5 * fc_sq))


# ---------------------------------------------------------------- suggestion

@pytest.mark.parametrize("a0, b0", [(0.04, 0.5), (0.08, 0.1), (0.02, 2.0)])
def test_weights_of_the_data_are_found_to_a_few_per_cent(a0, b0):
    fo_sq, sigma, fc_sq = synthetic(a0, b0)
    a, b = weighting.suggest(fo_sq, sigma, fc_sq, 1.0, 50)
    assert a == pytest.approx(a0, abs=0.005)
    assert b == pytest.approx(b0, rel=0.2)


def test_the_scale_factor_is_taken_out():
    """Fo^2 and sigma on the scale of the data, Fc^2 as calculated: the same
    a and b as with everything on one scale (b is the b of Fc^2)."""
    fo_sq, sigma, fc_sq = synthetic(0.05, 0.8)
    one = weighting.suggest(fo_sq, sigma, fc_sq, 1.0, 50)
    k = 0.0034
    assert weighting.suggest(k * fo_sq, k * sigma, fc_sq, k, 50) == pytest.approx(one, abs=1e-4)


def test_a_above_0_2_gives_0_2_and_no_b():
    fo_sq, sigma, fc_sq = synthetic(0.4, 0.0)
    assert weighting.suggest(fo_sq, sigma, fc_sq, 1.0, 50) == (0.2, 0.0)


@pytest.mark.parametrize("a, limited", [(0.19999, False), (0.2, False), (0.20001, True)])
def test_limit_is_decided_before_rounding(monkeypatch, a, limited):
    monkeypatch.setattr(weighting, "search", lambda groups: (a, 0.7, 0.01, 0.01))
    suggestion, _, actual = weighting._suggest_details(np.ones(20), np.ones(20), np.ones(20), 1, 2)
    assert suggestion == (0.2, 0.0 if limited else 0.7)
    assert actual is limited


def test_failed_search_returns_input_weights_without_limit(monkeypatch):
    from types import SimpleNamespace
    refinement = SimpleNamespace(a=0.2, b=0.7, model=SimpleNamespace(notes=[]))
    monkeypatch.setattr(weighting, "_data", lambda _: (np.ones(5), np.ones(5), np.ones(5), 1, 5))
    assert weighting.suggest_for_with_limit(refinement) == ((0.2, 0.7), False)
    assert refinement.model.notes


def test_sigmas_that_are_too_large_give_zero():
    """Errors well inside the sigmas: no weight can be lowered further."""
    rng = np.random.default_rng(2)
    fc_sq = rng.gamma(0.6, 4000.0, 3000)
    sigma = 0.1 * fc_sq + 20.0
    fo_sq = fc_sq + rng.normal(size=3000) * 0.3 * sigma
    assert weighting.suggest(fo_sq, sigma, fc_sq, 1.0, 50) == (0.0, 0.0)


def test_a_only_and_b_only_data():
    fo_sq, sigma, fc_sq = synthetic(0.0, 1.0)
    a, b = weighting.suggest(fo_sq, sigma, fc_sq, 1.0, 50)
    assert a < 0.005 and b == pytest.approx(1.0, rel=0.2)
    fo_sq, sigma, fc_sq = synthetic(0.1, 0.0)
    a, b = weighting.suggest(fo_sq, sigma, fc_sq, 1.0, 50)
    assert a == pytest.approx(0.1, abs=0.01) and b < 0.1


def test_four_decimals_and_not_negative():
    fo_sq, sigma, fc_sq = synthetic(0.04, 0.5, noise="normal")
    a, b = weighting.suggest(fo_sq, sigma, fc_sq, 1.0, 50)
    assert a >= 0 and b >= 0
    assert a == round(a, 4) and b == round(b, 4)


def test_fewer_reflections_than_parameters_is_refused():
    with pytest.raises(ValueError):
        weighting.suggest(np.ones(5), np.ones(5), np.ones(5), 1.0, 10)


# ---------------------------------------------------------------- .res

def test_wght_line_is_shelxls():
    assert write_res.wght_line(0.0157, 0.4001) == "WGHT      0.0157      0.4001 "
    assert write_res.wght_line(0.0, 0.0) == "WGHT      0.0000      0.0000 "


def test_tail_has_the_order_of_a_shelxl_res():
    class S:
        wr2, goof, r1_gt, n_gt, r1_all, n_all, n_parameters = (
            0.0762, 0.861, 0.0303, 2073, 0.0496, 2661, 65)
    tail = write_res.tail_lines("probe in P2(1)/c", stats=S, n_restraints=0,
                                restrained_goof=0.861, wght=(0.0157, 0.4001))
    assert tail == [
        "", "", "", "",
        "REM  probe in P2(1)/c",
        "REM wR2 = 0.0762, GooF = S = 0.861, Restrained GooF = 0.861 for all data",
        "REM R1 = 0.0303 for 2073 Fo > 4sig(Fo) and 0.0496 for all 2661 data",
        "REM 65 parameters refined using 0 restraints",
        "",
        "END  ",
        "     ",
        "WGHT      0.0157      0.4001 "]


def test_read_suggestion_takes_the_wght_after_end():
    text = "L.S. 10\nWGHT    0.100000    0.000000\nHKLF 4\n\nEND  \n     \nWGHT      0.0157      0.4001 \n"
    assert shelxl.read_suggestion(text) == (0.0157, 0.4001)
    assert shelxl.read_suggestion("WGHT 0.1\nEND\n") is None


def test_the_job_writes_the_suggestion_not_the_input_weights(tmp_path):
    true_res = RES.replace("WGHT 0.05 1.2", "WGHT 0")
    write_hkl(build.build(true_res), tmp_path / "x.hkl")
    (tmp_path / "x.ins").write_text(true_res.replace("WGHT 0", "WGHT 0.123 4.5"))
    result = job.refine_files(tmp_path / "x.ins", n_cycles=2)
    text = result.res_path.read_text()
    lines = text.split("\n")
    end = lines.index("END  ")
    assert lines[end + 1] == " " * 5
    a, b = shelxl.read_suggestion(text)
    assert (a, b) == weighting.suggest_for(result.refinement)
    assert (a, b) != (0.123, 4.5)
    assert lines[end + 2] == write_res.wght_line(a, b)
    assert text.endswith(write_res.wght_line(a, b) + "\n")
    # the WGHT before FVAR is still the one the run used
    assert insfile.read(text).wght[:2] == (0.123, 4.5)


def test_a_sigma_of_zero_does_not_break_the_search():
    fo_sq, sigma, fc_sq = synthetic(0.04, 0.5)
    expected = weighting.suggest(fo_sq, sigma, fc_sq, 1.0, 50)
    sigma = sigma.copy()
    sigma[::500] = 0.0
    a, b = weighting.suggest(fo_sq, sigma, fc_sq, 1.0, 50)
    assert np.isfinite(a) and np.isfinite(b)
    assert a == pytest.approx(expected[0], abs=0.002)



# ---------------------------------------------------------------- the search

SNAPSHOT = (0.0385, 0.4323)


def test_snapshot_of_the_search():
    """Fixed synthetic data, exact answer: any change to the groups, the
    objective or the search shows here (shelxl's answers: tests/shelxl)."""
    fo_sq, sigma, fc_sq = synthetic(0.04, 0.5, n=3000, seed=7, noise="normal")
    (a, b), (a_step, b_step) = weighting.suggest_with_steps(fo_sq, sigma, fc_sq, 1.0, 50)
    assert (a, b) == SNAPSHOT
    assert a_step <= 4 * weighting.A_STOP and b_step <= 4 * weighting.B_STOP


@pytest.mark.parametrize("j, k, a, b, expected", [
    (3, 3, 0.05, 0.5, (0.0025, 0.025)),         # inside: both / 4
    (3, 8, 0.05, 0.5, (0.02, 0.1)),             # a on the upper edge: a x 2, b left
    (8, 3, 0.05, 0.5, (0.0025, 0.2)),           # b on the upper edge: a / 4, b x 2
    (0, 0, 0.05, 0.5, (0.01, 0.1)),             # lower edges: kept
    (3, 0, 0.0, 0.5, (0.0025, 0.025)),          # a has reached 0: / 4
    (0, 3, 0.05, 0.0, (0.0025, 0.025)),         # b has reached 0: / 4
    (3, 3, 0.00005, 0.0005, (0.000625, 0.00625)),  # both inside and at 0: / 16
])
def test_step_rules(j, k, a, b, expected):
    assert weighting.next_steps(j, k, a, b, 0.01, 0.1) == pytest.approx(expected)


def test_steps_stay_finite_on_degenerate_data():
    fc_sq = np.linspace(1.0, 100.0, 500)
    with np.errstate(all="raise"):
        weighting.suggest(fc_sq, np.zeros(500), fc_sq, 1.0, 10)
        weighting.suggest(fc_sq * 1.5, np.ones(500), fc_sq, 1.0, 10)


@pytest.mark.parametrize("f, refused", [(0.33333, False), (0.3334, False),
                                         (0.334, True), (0.3332, True)])
def test_wght_f_away_from_one_third_is_refused(f, refused):
    from takanawa.shelx import policy
    text = RES.replace("WGHT 0.05 1.2", "WGHT 0.05 1.2 0 0 0 %s" % f)
    errors = policy.check(insfile.read(text)).errors
    assert bool(errors) == refused, errors


def _refinement_with_wght(text, hkl_text):
    from takanawa import reflections
    from takanawa.refine import Refinement
    model = build.build(text)
    raw = reflections.read_hklf4(hkl_text, model.xray_structure.crystal_symmetry())
    fo, _ = reflections.prepare(raw, model.wavelength)
    return Refinement(model, fo, may_parallelise=False)


def test_f_within_the_tolerance_of_one_third_is_refined_with_one_third(tmp_path):
    """The acceptance (policy) and the refinement take the same tolerance for f: an f within it
    is the default and is refined with 1/3; one outside it stops (silent-input-audit-3.md, D32)."""
    write_hkl(build.build(RES), tmp_path / "x.hkl")
    hkl = (tmp_path / "x.hkl").read_text()
    wr2 = _refinement_with_wght(RES, hkl).evaluate().wr2
    for f in ("0.33339", "0.33326"):
        within = RES.replace("WGHT 0.05 1.2", "WGHT 0.05 1.2 0 0 0 " + f)
        assert _refinement_with_wght(within, hkl).evaluate().wr2 == pytest.approx(wr2, rel=1e-12)
    outside = RES.replace("WGHT 0.05 1.2", "WGHT 0.05 1.2 0 0 0 0.3335")
    with pytest.raises(NotImplementedError):
        _refinement_with_wght(outside, hkl)


def test_the_grid_of_the_search_is_the_same_numbers_one_pair_at_a_time_or_as_one_array(monkeypatch):
    """With many reflections the grid is evaluated for one (a, b) at a time (the arrays stay in the cache): the arithmetic is the
    one of the whole array, so the same bits."""
    import numpy as np
    from takanawa import weighting
    rng = np.random.default_rng(3)
    n = 20000
    fc = rng.gamma(0.7, 30, n)
    fo = fc * rng.normal(1, 0.1, n) + rng.normal(0, 3, n)
    groups = weighting._Groups(weighting.fc_groups(fc), fo, 1 + rng.random(n) * 5, fc, 40)
    a, b = rng.random(81) * 0.1, rng.random(81) * 3
    a[0], b[1], a[2], b[2] = 0.0, 0.0, 0.0, 0.0       # a weight that has only sigma, or nothing in its denominator
    monkeypatch.setattr(weighting, "WHOLE_ARRAY_LIMIT", 10 ** 12)
    whole, one = groups.goof_sq(a, b), groups.goof_sq(0.05, 1.2)
    monkeypatch.setattr(weighting, "WHOLE_ARRAY_LIMIT", 0)
    assert np.array_equal(groups.goof_sq(a, b), whole, equal_nan=True)
    assert np.array_equal(groups.goof_sq(0.05, 1.2), one) and one.shape == (1, 10)
