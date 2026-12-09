"""The comparison rules for shelxl's printed statistics (D-52: wR2, GooF and Restrained GooF within
the printing noise; D-53: the Fo > 4 sigma count within the ties at 2 sigma), without shelxl."""

import math
import types

import pytest
from cctbx.array_family import flex

from takanawa.dev import compare, listing_check, regression

N_2022811 = 1693                # n - p of COD 2022811
WR2_2022811 = 0.0216
A_2022811 = 1.06538 ** 2 * N_2022811 / WR2_2022811 ** 2     # about 4.1e6, ulp 0.25


# --- ulp(A) and the band of one printed value (D-52) ---

def test_ulp_is_the_single_precision_unit_of_a():
    assert compare.ulp_single(2.0 ** 22) == 0.5          # a power of 2 is in its own binade
    assert compare.ulp_single(2.0 ** 22 * (1 - 2.0 ** -40)) == 0.25
    assert compare.ulp_single(2.0 ** 22 * (1 + 2.0 ** -40)) == 0.5
    assert compare.ulp_single(4.1e6) == 0.25


def test_the_printed_value_2022811_passes_and_a_difference_beyond_the_noise_does_not():
    # shelxl prints GooF 1.063, takanawa 1.06538 (n - p = 1693, wR2 0.0216)
    assert compare.within_printed_noise(1.063, 1.06538, 3, N_2022811, A_2022811)
    top = compare.printed_range(1.063, 3, N_2022811, A_2022811)[1]
    assert compare.within_printed_noise(1.063, top - 1e-6, 3, N_2022811, A_2022811)
    assert not compare.within_printed_noise(1.063, top + 1e-5, 3, N_2022811, A_2022811)


def test_the_edges_are_100_ulp_of_a_beyond_the_printed_rounding():
    ulp = compare.ulp_single(A_2022811)
    d = 0.0005
    lo, hi = compare.printed_band(1.063, 3, N_2022811, A_2022811)
    assert lo == pytest.approx((1.063 - d) ** 2 * N_2022811 - 100 * ulp, abs=1e-9)
    assert hi == pytest.approx((1.063 + d) ** 2 * N_2022811 + 100 * ulp, abs=1e-9)
    assert hi - (1.063 + d) ** 2 * N_2022811 == pytest.approx(25.0)


def test_the_band_is_asymmetric_in_the_value_because_the_square_is():
    # with the printed value 1.0 and one digit (d = 0.5) the band is [0.25, 2.25] times the factor:
    # 0.75 below the value squared and 1.25 above, not symmetric
    lo, hi = compare.printed_band(1.0, 0, 1.0, 1.0)
    below, above = 1.0 - lo, hi - 1.0
    assert below == pytest.approx(0.75, abs=1e-4)
    assert above == pytest.approx(1.25, abs=1e-4)


def test_a_printed_value_below_the_half_unit_has_no_lower_edge_above_zero():
    # GooF 0.0002 printed: x - d is negative, so the lower edge is the margin below 0 and every
    # sum of squares from zero up passes on that side
    lo, hi = compare.printed_band(0.0002, 3, N_2022811, A_2022811)
    assert lo == pytest.approx(-100 * compare.ulp_single(A_2022811))
    assert compare.within_printed_noise(0.0002, 0.0, 3, N_2022811, A_2022811)
    assert compare.printed_range(0.0002, 3, N_2022811, A_2022811)[0] == 0.0


def test_wr2_is_judged_in_units_of_a():
    # the same rule for wR2 with factor A: the printed 0.0216 (A about 4.1e6, ulp 0.25) lets through
    # takanawa's 0.021601 and about 1.4e-4 more on either side (100 ulp at this wR2); 0.0221 is
    # beyond it
    a = A_2022811
    assert compare.within_printed_noise(0.0216, 0.021601, 4, a, a)
    assert compare.within_printed_noise(0.0216, 0.0217, 4, a, a)
    assert not compare.within_printed_noise(0.0216, 0.0221, 4, a, a)


def test_the_estimate_of_a_takes_the_larger_ulp_when_a_power_of_2_lies_in_its_error():
    # A_mid just below 2^22, A_top (the largest A the printed digits allow) just above it
    a_mid, a_top = compare.sum_w_fo4_estimate(1.0, 0.0154, 1000)
    target = 2.0 ** 22 * 0.998
    w = 0.0154 * math.sqrt(a_mid / target)
    a_mid, a_top = compare.sum_w_fo4_estimate(1.0, w, 1000)
    assert a_mid < 2.0 ** 22 < a_top
    assert compare.ulp_single(a_top) == 2 * compare.ulp_single(a_mid)


def test_two_printed_values_agree_when_their_bands_overlap_with_the_noise():
    a = A_2022811
    assert compare.printed_pair_agrees(1.063, 1.063, 3, N_2022811, a)
    assert compare.printed_pair_agrees(1.063, 1.066, 3, N_2022811, a)      # within the noise
    assert not compare.printed_pair_agrees(1.063, 1.080, 3, N_2022811, a)


# --- the Fo > 4 sigma count and the ties at 2 sigma (D-53) ---

def test_a_reflection_exactly_at_2_sigma_is_a_tie_and_one_just_beyond_is_not():
    fo_sq = flex.double([1.86, 1.86, 1.86, 1.86])
    tol = 1e-6 * 1.86
    sigmas = flex.double([0.93,                         # exactly 2 sigma
                          (1.86 - 0.5 * tol * 0.99) / 2,  # inside the tolerance
                          (1.86 - 2.0 * tol) / 2,         # just outside
                          (1.86 + 0.5 * tol * 0.99) / 2])  # inside, on the other side
    # index 1 is on the positive side at 0.99 tol: above the gt cut (1e-9 |Fo^2|), so takanawa
    # counts it as Fo > 4 sigma already and it is not a tie it leaves out (D-63): T is 2, not 3
    assert compare.two_sigma_ties(fo_sq, sigmas) == 2
    assert compare.ties_left_out(fo_sq, sigmas) == [0, 3]


def test_a_tie_on_the_gt_side_within_the_band_is_counted_by_takanawa_not_as_a_tie():
    # 1e-9 < (Fo^2 - 2 sigma) / Fo^2 <= 1e-6 is gt for takanawa: no tie left out, for T and R1 alike
    fo_sq = flex.double([1000.0])
    sigmas = flex.double([(1000.0 - 5e-4) / 2])      # Fo^2 - 2 sigma = 5e-4, relative 5e-7
    assert compare.two_sigma_ties(fo_sq, sigmas) == 0
    assert compare.ties_left_out(fo_sq, sigmas) == []
    # the count row and the R1 row judge the same thing: shelxl counting one more fails both
    assert not compare.fo4sig_agrees(2, 1, compare.two_sigma_ties(fo_sq, sigmas))
    # Fc^2 = 250 makes the recomputed R1 0.5, so the self-check passes and the tie count decides
    ok, basis = compare.fo4sig_r1_agrees(0.5, 2, 1, 0.5, fo_sq, sigmas, flex.double([250.0]), 1.0)
    assert not ok
    assert 'k = 1 outside 0..0' in basis


def test_the_tie_tolerance_is_relative_to_fo_squared():
    # the same absolute offset (5e-7) is a tie for a large Fo^2 and not for a small one
    assert compare.two_sigma_ties(flex.double([1e-3]), flex.double([0.5e-3 + 2.5e-7])) == 0
    assert compare.two_sigma_ties(flex.double([1e3]), flex.double([500.0 + 2.5e-7])) == 1


def test_the_fo4sig_count_may_exceed_takanawa_only_by_the_ties():
    assert compare.fo4sig_agrees(2663, 2662, 1)         # 1572657: one tie, shelxl counts it
    assert compare.fo4sig_agrees(2662, 2662, 0)
    assert not compare.fo4sig_agrees(2663, 2662, 0)     # no ties: the counts must be equal
    assert not compare.fo4sig_agrees(2661, 2662, 1)     # shelxl below takanawa is never allowed
    assert not compare.fo4sig_agrees(2664, 2662, 1)     # more than the ties


# --- the rules at the level of the comparison and the listing ---

def test_the_regression_judges_the_cif_goof_and_wr2_with_the_noise_and_the_rest_as_printed():
    stats = types.SimpleNamespace(goof=1.06538, wr2=WR2_2022811, n_all=1693 + 65, n_parameters=65)
    assert regression.agrees_row("GooF", 1.063, 3, 1.06538, stats)
    assert not regression.agrees_row("GooF", 1.063, 3, 1.0800, stats)
    # the wR2 of the fo > 4 sigma reflections is not one of the final statistics: printed digits
    assert not regression.agrees_row("wR2 (Fo>4sig)", 0.0216, 4, 0.0217, stats)
    assert regression.agrees_row("R1 (all)", 0.0775, 4, 0.0775, stats)


def statistics_text(final_wr2, final_goof, final_rgoof, n_gt=2073, r1_gt="0.0303"):
    """The statistics of one run as listing.py prints them: the final block of cycle 11 (2661
    data, 65 parameters, no restraints), and the final lines."""
    return "\n".join([
        " wR2 =  0.0763 before cycle  11 for    2661 data and      0 /     65 parameters",
        " GooF = S =     0.861;     Restrained GooF =      0.861 for       0 restraints",
        "",
        " wR2 = %s, GooF = S = %s, Restrained GooF = %s for all data" % (
            final_wr2, final_goof, final_rgoof),
        " R1 = %s for %d Fo > 4sig(Fo) and 0.0496 for all 2661 data" % (r1_gt, n_gt),
        "",
    ])


def check(shelxl, takanawa, ties=0):
    return listing_check.check(shelxl, "", takanawa, "", "t", ties=ties)


def pair(report, kind):
    return [p for p in report.pairs if p.kind == kind]


def test_the_final_line_agrees_within_the_noise_and_a_real_difference_does_not():
    shelxl = statistics_text("0.0762", "0.861", "0.861")
    agreeing = check(shelxl, statistics_text("0.0763", "0.861", "0.861"))
    assert pair(agreeing, "final wR2")[0].values_ok
    report = check(shelxl, statistics_text("0.0762", "0.880", "0.861"))
    p = pair(report, "final wR2")[0]
    assert p.values_ok is False and "GooF" in p.note
    report = check(shelxl, statistics_text("0.0762", "0.861", "0.900"))
    assert pair(report, "final wR2")[0].values_ok is False


def test_the_count_of_fo4sig_is_judged_with_the_ties_and_r1_as_printed():
    shelxl = statistics_text("0.0762", "0.861", "0.861", n_gt=2073)
    takanawa = statistics_text("0.0762", "0.861", "0.861", n_gt=2072)
    assert pair(check(shelxl, takanawa, ties=1), "final R1")[0].values_ok
    assert pair(check(shelxl, takanawa, ties=0), "final R1")[0].values_ok is False
    assert pair(check(shelxl, takanawa, ties=None), "final R1")[0].values_ok is False
    other_r1 = statistics_text("0.0762", "0.861", "0.861", n_gt=2073, r1_gt="0.0304")
    assert pair(check(shelxl, other_r1, ties=1), "final R1")[0].values_ok is False


def test_the_last_cycle_wr2_and_gooF_are_judged_and_the_others_are_not():
    def cycles(wr2, goof):
        return "\n".join([
            " wR2 =  0.0770 before cycle   1 for    2661 data and     65 /     65 parameters",
            " GooF = S =     0.870;     Restrained GooF =      0.870 for       0 restraints",
            " wR2 =  %s before cycle   2 for    2661 data and     65 /     65 parameters" % wr2,
            " GooF = S =     %s;     Restrained GooF =      %s for       0 restraints"
            % (goof, goof),
            "",
        ])
    # cycle 1 differs a lot: it is not converged and not compared; the last cycle agrees
    ok = check(cycles("0.0763", "0.861"), cycles("0.0762", "0.861"))
    assert all(p.values_ok for p in pair(ok, "cycle wR2"))
    assert all(p.values_ok for p in pair(ok, "cycle GooF"))
    bad = check(cycles("0.0763", "0.861"), cycles("0.0763", "0.900"))
    assert pair(bad, "cycle GooF")[-1].values_ok is False


# --- takanawa's A (decisions D48), and the printed values whose A cannot be estimated (D-52) ---

def test_the_wr2_is_judged_with_takanawas_a_not_with_the_a_of_the_values_shelxl_prints():
    # shelxl prints wR2 0.1000 and GooF 1.000 (n - p = 1000): its A would be about 1e5.  takanawa
    # prints wR2 0.0010 and GooF 100.000: A is about 1e13 (ulp 2^20), so the wR2 is far beyond the
    # noise and the two bands do not overlap
    wr2, _, _ = listing_check._block_verdicts(("0.1000", "1.000", "1.000"),
                                              ("0.0010", "100.000", "100.000"), 1000, 1000)
    assert not wr2


def test_the_printed_values_of_2022811_agree_within_the_noise_in_all_three_statistics():
    # shelxl 1.063 and takanawa 1.06538 (n - p = 1693, wR2 0.0216): their bands overlap
    wr2, goof, rgoof = listing_check._block_verdicts(("0.0216", "1.063", "1.063"),
                                                     ("0.0216", "1.06538", "1.06538"),
                                                     N_2022811, N_2022811)
    assert wr2 and goof and rgoof


def test_a_wr2_printed_as_zero_has_no_upper_estimate_of_a_and_is_judged_by_the_rounding():
    # the printed 0.0000 is a wR2 below 0.00005 (or 0): A has no upper estimate, and A is not
    # divided by zero (it is inf); the rounding alone is judged, in the units of wR2
    assert compare.sum_w_fo4_estimate(1.0, 0.0, 1000) == (math.inf, math.inf)
    a_mid, a_top = compare.sum_w_fo4_estimate(1.0, 0.00004, 1000)   # prints 0.0000
    assert math.isfinite(a_mid) and a_top == math.inf
    assert compare.noise_margin(math.inf) == 0.0 and compare.noise_margin(0.0) == 0.0
    assert compare.printed_range(0.0, 4, math.inf, math.inf) == pytest.approx((0.0, 0.00005))
    assert compare.within_printed_noise(0.0, 0.00004, 4, math.inf, math.inf)
    assert not compare.within_printed_noise(0.0, 0.0001, 4, math.inf, math.inf)
    assert compare.printed_pair_agrees(0.0, 0.0, 4, math.inf, math.inf)
    assert not compare.printed_pair_agrees(0.0, 0.0003, 4, math.inf, math.inf)


def zero_wr2_listing(n_data, n_params):
    """The statistics of one run whose final wR2 is printed 0.0000 and GooF 0.000."""
    return "\n".join([
        " wR2 =  0.0000 before cycle  11 for    %d data and      0 /   %d parameters"
        % (n_data, n_params),
        " GooF = S =     0.000;     Restrained GooF =      0.000 for       0 restraints",
        "",
        " wR2 = 0.0000, GooF = S = 0.000, Restrained GooF = 0.000 for all data",
        " R1 = 0.0000 for 0 Fo > 4sig(Fo) and 0.0000 for all %d data" % n_data,
        "",
    ])


def test_a_listing_with_a_final_wr2_printed_as_zero_is_judged_without_error():
    # n - p = 1000 (1200 data, 200 parameters) in both programs: no division by zero, and agreement
    report = check(zero_wr2_listing(1200, 200), zero_wr2_listing(1200, 200))
    assert pair(report, "final wR2")[0].values_ok is True
    assert report.failures == []


def test_a_takanawa_wr2_of_exactly_zero_gives_the_rows_without_error():
    # takanawa's own wR2 is 0, so A = goof^2 (n - p) / wR2^2 is not defined: the rows are judged
    # with the printed rounding alone (D-52)
    tk = types.SimpleNamespace(
        final=types.SimpleNamespace(wr2=0.0, goof=0.0, r1_gt=0.0, r1_all=0.0, n_all=1200,
                                    n_gt=0, n_parameters=200, scale=1.0, r1_scale=1.0),
        refinement=types.SimpleNamespace(
            restrained_goof=lambda s: 0.0, n_restraints=0, extinction=None,
            ls=types.SimpleNamespace(observations=types.SimpleNamespace(
                fo_sq=types.SimpleNamespace(
                    data=lambda: flex.double([10.0]), sigmas=lambda: flex.double([1.0]))),
            fc_sq=types.SimpleNamespace(data=lambda: flex.double([0.0])))),
        cycles=[])
    lst = types.SimpleNamespace(r1_gt=0.0, r1_all=0.0, wr2=0.0, goof=0.0, restrained_goof=0.0,
                                n_all=1200, n_gt=0, n_parameters=200, n_restraints=0,
                                max_shift_over_su=0.0)
    result = compare.Comparison("zero")
    compare._statistics(result, lst, tk)
    rows = {r.item: r for r in result.rows}
    assert rows["wR2"].ok is True and rows["GooF"].ok is True
    assert rows["Restrained GooF"].ok is True
    assert "wR2" in compare.format_comparison(result)


def test_the_regression_judges_a_takanawa_wr2_of_zero_without_error():
    stats = types.SimpleNamespace(goof=0.5, wr2=0.0, n_all=1065, n_parameters=65)
    assert regression.agrees_row("wR2 (all)", 0.0, 4, 0.0, stats)
    assert not regression.agrees_row("wR2 (all)", 0.0002, 4, 0.0, stats)
    assert regression.agrees_row("GooF", 0.500, 3, 0.5, stats)


def test_restrained_goof_converts_to_data_residual_with_strong_restraints():
    n, p, r, restraint_r = 5288, 109, 18, 4000004.0
    factor = compare._restrained_factor(n, p, r, restraint_r)
    assert factor == pytest.approx((n - p + r) / (1 + restraint_r / n))
    assert compare.within_printed_noise(26.026, 26.02679046, 3, factor, 100000.0)
    assert not compare.within_printed_noise(26.026, 26.02679046, 3, n-p+r, 100000.0)
