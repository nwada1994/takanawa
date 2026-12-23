"""R1(Fo>4sig) with the ties at 2 sigma that shelxl may count (D-63, spec §2)."""

from cctbx.array_family import flex

from takanawa.dev import compare

# gt: Fo^2 = 100, sigma 10 -> Fo 10, Fc 9: |diff| 1, Fo 10
GT = (100.0, 10.0, 81.0)
# a tie at 2 sigma: Fo^2 = 4, sigma 2 -> Fo 2, Fc 1: |diff| 1, Fo 2
TIE_A = (4.0, 2.0, 1.0)
# another tie: Fo^2 = 9, sigma 4.5 -> Fo 3, Fc 2: |diff| 1, Fo 3
TIE_B = (9.0, 4.5, 4.0)


def _arrays(*refls):
    fo_sq = flex.double([r[0] for r in refls])
    sig = flex.double([r[1] for r in refls])
    fc_sq = flex.double([r[2] for r in refls])
    return fo_sq, sig, fc_sq


def _check(printed, shelxl_count, takanawa_count, takanawa_r1, *refls, r1_scale=1.0):
    fo_sq, sig, fc_sq = _arrays(*refls)
    return compare.fo4sig_r1_agrees(printed, shelxl_count, takanawa_count, takanawa_r1,
                                    fo_sq, sig, fc_sq, r1_scale)


def test_no_ties_compares_takanawa_value_as_before():
    ok, basis = _check(0.1, 1, 1, 0.1, GT)
    assert ok and basis == "4 digits"


def test_no_ties_and_a_different_printed_value_fails():
    ok, _ = _check(0.1667, 1, 1, 0.1, GT)
    assert not ok


def test_one_tie_added_matches_the_printed_value():
    # (1 + 1) / (10 + 2) = 0.1667; takanawa alone is 1 / 10 = 0.1000
    ok, basis = _check(0.1667, 2, 1, 0.1, GT, TIE_A)
    assert ok
    assert basis == "4 digits (+1 of 1 ties at 2 sigma)"


def test_value_matching_neither_choice_fails():
    ok, _ = _check(0.1234, 2, 1, 0.1, GT, TIE_A)
    assert not ok


def test_k_beyond_the_ties_fails():
    # T = 1 but shelxl counts two more
    ok, _ = _check(0.1667, 3, 1, 0.1, GT, TIE_A)
    assert not ok


def test_shelxl_counting_fewer_fails():
    ok, _ = _check(0.1, 0, 1, 0.1, GT, TIE_A)
    assert not ok


def test_two_ties_one_added_matches_either_choice():
    # adding TIE_A: 2/12 = 0.1667; adding TIE_B: 2/13 = 0.1538
    ok_a, basis = _check(0.1667, 2, 1, 0.1, GT, TIE_A, TIE_B)
    ok_b, _ = _check(0.1538, 2, 1, 0.1, GT, TIE_A, TIE_B)
    assert ok_a and ok_b
    assert basis == "4 digits (+1 of 2 ties at 2 sigma)"


def test_too_many_choices_fails():
    # C(30, 15) is far above R1_TIE_CHOICES; the value would otherwise be tried
    ties = [TIE_A] * 30
    ok, basis = _check(0.1667, 16, 1, 0.1, GT, *ties)
    assert not ok
    assert "more than" in basis


def test_missing_printed_value_or_count_fails():
    assert not _check(None, 2, 1, 0.1, GT, TIE_A)[0]
    assert not _check(0.1667, None, 1, 0.1, GT, TIE_A)[0]


def test_a_tie_is_only_a_tie_within_the_tolerance():
    # Fo^2 - 2 sigma = 1e-3 on 4: not a tie, so k = 1 has no candidate
    near = (4.0, 1.9995, 1.0)
    ok, _ = _check(0.1667, 2, 1, 0.1, GT, near)
    assert not ok


# --- D-63 with the scale R1 was taken with (P1): L.S. 0 with an osf of the input ---

def test_the_recomputed_r1_must_agree_with_takanawas_value():
    # the example: Fc^2 on scale 4 gives 8 / 10 = 0.8; with scale 1 the arrays give 0.1, not 0.8
    fo_sq, sig, fc_sq = _arrays(GT, (4.0, 2.0, 1.0))
    ok, basis = compare.fo4sig_r1_agrees(0.6667, 2, 1, 0.8, fo_sq, sig, fc_sq, 1.0)
    assert not ok
    assert "recomputed R1 does not match takanawa's" in basis


def test_the_self_check_also_applies_when_k_is_zero():
    ok, basis = _check(0.1, 1, 1, 0.1, GT, r1_scale=4.0)
    assert not ok
    assert "does not match" in basis


def test_l_s_0_with_an_osf_uses_k_res_for_r1_and_adds_the_tie():
    # L.S. 0, FVAR 2 (osf 2, k_res = 4), Fo^2 [100, 4], sigma [10, 2], Fc^2 [81, 1], WGHT 0 0.
    # R1 with Fc^2 * 4: gt 8 / 10 = 0.8; with the tie added: 8 / 12 = 0.6667.  The least squares
    # scale K is not the R1 scale.  This goes through the real statistics_at_osf.
    from types import SimpleNamespace
    from takanawa import refine
    fo_sq = flex.double([100.0, 4.0])
    sig = flex.double([10.0, 2.0])
    fc_sq = flex.double([81.0, 1.0])
    ls = SimpleNamespace(observations=SimpleNamespace(
        fo_sq=SimpleNamespace(data=lambda: fo_sq, sigmas=lambda: sig)),
        fc_sq=SimpleNamespace(data=lambda: fc_sq))
    refinement = SimpleNamespace(ls=ls, a=0.0, b=0.0, n_parameters=1, n_parameters_counted=1, n_extra=0.0, extinction=None)
    final = refine.Refinement.statistics_at_osf(refinement, 4.0)
    assert final.r1_scale == 4.0
    assert abs(final.r1_gt - 0.8) < 1e-12
    assert final.scale != 4.0                       # K, the least squares scale, is not k_res
    tk = SimpleNamespace(final=final, cycles=[],
                         refinement=SimpleNamespace(ls=ls, n_restraints=0, extinction=None,
                                                    restrained_goof=lambda s: 0.0))
    lst = SimpleNamespace(r1_gt=0.6667, n_gt=2, r1_all=0.0, n_all=2, wr2=final.wr2,
                          goof=final.goof, restrained_goof=0.0, n_parameters=1, n_restraints=0,
                          max_shift_over_su=0.0, atoms=[], errors=[])
    result = compare.Comparison("osf")
    compare._statistics(result, lst, tk)
    row = {r.item: r for r in result.rows}["R1(Fo>4sig)"]
    assert row.ok is True
    assert row.tolerance == "4 digits (+1 of 1 ties at 2 sigma)"


def test_the_same_example_with_the_wrong_scale_fails_rather_than_using_it():
    # K (the least squares scale) in place of k_res: the self-check refuses the row
    fo_sq, sig, fc_sq = _arrays((100.0, 10.0, 81.0), (4.0, 2.0, 1.0))
    ok, basis = compare.fo4sig_r1_agrees(0.6667, 2, 1, 0.8, fo_sq, sig, fc_sq, 1.0)
    assert not ok and "does not match" in basis


# the line of the listing and its check (listing_check): shelxl's count may be higher by some of the ties, and R1(Fo>4sig) is not read there
def _final(r1_gt, n_gt, r1_all, n_all):
    return " R1 = %.4f for %6d Fo > 4sig(Fo) and %.4f for all %6d data\n" % (r1_gt, n_gt, r1_all, n_all)


def test_the_final_r1_line_has_r1_of_the_ties_left_to_the_comparison_of_the_statistics():
    from takanawa.dev import listing_check
    shelxl_line, takanawa_line = _final(0.0993, 1775, 0.1224, 1909), _final(0.0991, 1774, 0.1224, 1909)
    assert listing_check._final_r1_values(shelxl_line, takanawa_line, 1) == (True, "")
    assert listing_check._final_r1_values(shelxl_line, takanawa_line, 0) == (False, "R1 or the count of data differs; "
                                                                            "Fo > 4 sigma count outside the ties at 2 sigma")
    assert listing_check._final_r1_values(shelxl_line, takanawa_line, None)[0] is False
    # the same count: R1 as printed; R1(all) and the data count as printed in every case
    assert listing_check._final_r1_values(_final(0.0993, 1775, 0.1224, 1909), _final(0.0991, 1775, 0.1224, 1909), 3)[0] is False
    assert listing_check._final_r1_values(shelxl_line, _final(0.0991, 1774, 0.1225, 1909), 1)[0] is False
    assert listing_check._final_r1_values(shelxl_line, _final(0.0991, 1774, 0.1224, 1908), 1)[0] is False
