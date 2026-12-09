"""nextra, the third number of L.S. and CGLS (issue takanawa_private#16, docs/findings/lsx-nextra.md): SHELXL adds it to p in GooF, Restrained GooF,
the su (the classical Flack x too), the next WGHT and the analysis of variance, and prints the parameters of the cycle lines and of
the REM line without it.  R1, wR2, the parameters and the .fcf are those of nextra 0."""
import math
import re
import sys
from pathlib import Path

import pytest
from cctbx.array_family import flex

from takanawa import job, stats, weighting
from takanawa.shelx import policy

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts" / "dev"))
import probe_lsx_nextra as probe          # noqa: E402


def run(tmp_path, tag, ins_text, hkl_text):
    directory = tmp_path / tag
    directory.mkdir()
    (directory / "x.ins").write_text(ins_text)
    (directory / "x.hkl").write_text(hkl_text)
    result = job.refine_files(directory / "x.ins", strict=True)
    return result, (directory / "x.res").read_text(encoding="latin-1")


@pytest.fixture(scope="module")
def micro():
    return probe.micro(dmin=2.0, relative=0.06, cycles=3)


def test_stats_goof_counts_nextra_in_p_and_prints_the_parameters_without_it():
    fo_sq = flex.double([100.0, 40.0, 30.0, 25.0, 12.0, 9.0])
    sigma = flex.double([5.0, 4.0, 3.0, 3.0, 2.0, 2.0])
    fc_sq = flex.double([90.0, 44.0, 33.0, 20.0, 12.5, 8.0])
    w = flex.double([1.0] * 6)
    plain = stats.compute(fo_sq, sigma, fc_sq, w, n_parameters=2)
    extra = stats.compute(fo_sq, sigma, fc_sq, w, n_parameters=2, n_extra=1.5)
    assert plain.n_extra == 0.0 and extra.n_extra == 1.5 and extra.n_parameters == 2
    assert extra.goof ** 2 / plain.goof ** 2 == pytest.approx((6 - 2) / (6 - 2 - 1.5))
    negative = stats.compute(fo_sq, sigma, fc_sq, w, n_parameters=2, n_extra=-2)
    assert negative.goof ** 2 / plain.goof ** 2 == pytest.approx((6 - 2) / (6 - 2 + 2))
    assert (extra.r1_all, extra.wr2) == (plain.r1_all, plain.wr2)


@pytest.mark.parametrize("m", [100, 25.5, -40])
def test_the_run_with_nextra_changes_goof_su_and_wght_by_p_plus_nextra_only(tmp_path, micro, m):
    ins, hkl = micro
    base, base_res = run(tmp_path, "base", probe.with_extra(ins, "0"), hkl)
    extra, extra_res = run(tmp_path, "extra", probe.with_extra(ins, str(m)), hkl)
    n, p = base.final.n_all, base.final.n_parameters
    n_f = base.refinement._n_f_of_su()
    # the statistics that p does not enter, and the numbers that are printed
    assert (extra.final.r1_all, extra.final.r1_gt, extra.final.wr2) == (base.final.r1_all, base.final.r1_gt, base.final.wr2)
    assert extra.final.n_parameters == p and extra.refinement.n_parameters == p
    # GooF and Restrained GooF: n - p - nextra
    assert extra.final.goof ** 2 / base.final.goof ** 2 == pytest.approx((n - p) / (n - p - m))
    rb, re_ = (r.refinement.restrained_goof(r.final) for r in (base, extra))
    assert re_ ** 2 / rb ** 2 == pytest.approx((n - p) / (n - p - m))
    # the su: n_F - p - nextra
    ratio = extra.refinement.su_scale() / base.refinement.su_scale()
    assert ratio ** 2 == pytest.approx((n_f - p) / (n_f - p - m))
    # the .res: the L.S. line as it is, the REM line of the parameters unchanged, GooF of the REM line with nextra
    assert "L.S. 3 0 %s" % m in extra_res.splitlines()
    assert re.search(r"^REM %d parameters refined using 0 restraints" % p, extra_res, re.M)
    goof = lambda text: float(re.search(r"GooF = S = ([\d.]+)", text).group(1))
    assert goof(extra_res) == pytest.approx(goof(base_res) * math.sqrt((n - p) / (n - p - m)), abs=2e-3)
    # the WGHT suggestion is made with p + nextra
    assert extra.refinement.n_parameters_counted == p + m
    assert weighting._data(extra.refinement)[4] == p + m and weighting._data(base.refinement)[4] == p


def test_cgls_takes_the_third_number_as_l_s_does(tmp_path, micro):
    ins, hkl = micro
    plain, _ = run(tmp_path, "plain", probe.with_extra(ins, "0", keyword="CGLS"), hkl)
    extra, text = run(tmp_path, "extra", probe.with_extra(ins, "100", keyword="CGLS"), hkl)
    assert extra.final.goof ** 2 / plain.final.goof ** 2 == pytest.approx(
        (plain.final.n_all - plain.final.n_parameters) / (plain.final.n_all - plain.final.n_parameters - 100))
    assert "CGLS 3 0 100" in text.splitlines()


def test_l_s_0_has_nextra_too(tmp_path):
    ins, hkl = probe.micro(dmin=2.0, relative=0.06, cycles=0)
    plain, _ = run(tmp_path, "plain", probe.with_extra(ins, "0"), hkl)
    extra, _ = run(tmp_path, "extra", probe.with_extra(ins, "50"), hkl)
    n, p = plain.final.n_all, plain.final.n_parameters
    assert extra.final.goof ** 2 / plain.final.goof ** 2 == pytest.approx((n - p) / (n - p - 50))
    assert extra.final.wr2 == plain.final.wr2


def test_nextra_that_leaves_one_reflection_or_less_is_refused(tmp_path, micro):
    ins, hkl = micro
    result, _ = run(tmp_path, "ok", probe.with_extra(ins, "0"), hkl)
    n, p = result.final.n_all, result.final.n_parameters
    ok = run(tmp_path, "just", probe.with_extra(ins, "%s" % (n - p - 1.5)), hkl)[0]
    assert math.isfinite(ok.final.goof)
    for m in (n - p - 1, n - p, n + 100):
        directory = tmp_path / ("refused%d" % m)
        directory.mkdir()
        (directory / "x.ins").write_text(probe.with_extra(ins, str(m)))
        (directory / "x.hkl").write_text(hkl)
        with pytest.raises(policy.Refused) as stop:
            job.refine_files(directory / "x.ins", strict=True)
        assert "nextra" in str(stop.value) and "n - p - nextra" in str(stop.value)


def test_the_su_of_a_data_set_with_friedel_pairs_counts_n_f(tmp_path):
    """n_F, the reflections after merging Friedel opposites, is smaller than n: the su has n_F - p - nextra, GooF n - p - nextra."""
    ins, hkl = probe.micro("nonpolar", dmin=2.0, relative=0.06, cycles=2)
    base, _ = run(tmp_path, "base", probe.with_extra(ins, "0"), hkl)
    extra, _ = run(tmp_path, "extra", probe.with_extra(ins, "60"), hkl)
    n, p, n_f = base.final.n_all, base.final.n_parameters, base.refinement._n_f_of_su()
    assert n_f < n
    assert (extra.refinement.su_scale() / base.refinement.su_scale()) ** 2 == pytest.approx((n_f - p) / (n_f - p - 60))
    assert extra.final.goof ** 2 / base.final.goof ** 2 == pytest.approx((n - p) / (n - p - 60))
    # n_F - p - nextra <= 1 is refused where n - p - nextra is not
    m = n_f - p - 0.5
    assert n - p - m > 1
    directory = tmp_path / "refused"
    directory.mkdir()
    (directory / "x.ins").write_text(probe.with_extra(ins, str(m)))
    (directory / "x.hkl").write_text(hkl)
    with pytest.raises(policy.Refused, match="n_F"):
        job.refine_files(directory / "x.ins", strict=True)


def test_the_classical_flack_su_has_p_plus_nextra(tmp_path):
    ins, hkl = probe.micro_flack(cycles=2)
    base, _ = run(tmp_path, "base", probe.with_extra(ins, "0"), hkl)
    extra, _ = run(tmp_path, "extra", probe.with_extra(ins, "100"), hkl)
    from takanawa import absolute_structure
    x0, su0 = absolute_structure.ordinary_classical(base.refinement)
    x1, su1 = absolute_structure.ordinary_classical(extra.refinement)
    n_friedel = base.refinement.fo_sq.size() - base.refinement.fo_sq.n_bijvoet_pairs()
    p = base.refinement.n_parameters
    assert x1 == pytest.approx(x0)
    assert (su1 / su0) ** 2 == pytest.approx((n_friedel - p) / (n_friedel - p - 100))
