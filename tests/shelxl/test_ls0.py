"""takanawa against shelxl at L.S. 0 (spec §8.1, D-30; docs/findings/ls0-and-sigma0.md).

At L.S. 0 SHELXL keeps the osf of the input (the first FVAR) for R1 and the statistics,
and writes it to the .res; the .fcf takes a single least-squares pass with the weights at
that osf.  An osf of exactly 1.0 (the default) is estimated by SHELXL instead, which is
not reproduced yet (the xfail below).  Runs shelxl only where it is installed.
"""

import sys
from pathlib import Path

import pytest

from takanawa.dev import compare, fcf_check, listing_check, shelxl

import probe

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts" / "dev"))
import hklf5_synth as hs                                    # noqa: E402

pytestmark = [
    pytest.mark.shelxl,
    pytest.mark.skipif(shelxl.find() is None, reason="shelxl not installed"),
]

STATISTICS = ("R1(Fo>4sig)", "R1(all)", "wR2", "GooF", "Restrained GooF")
# one unit of the last printed digit, at the rounding boundary: takanawa has 0.0842455 and
# 0.3140497 where shelxl prints 0.0843 and 0.3141 (the riding H z differ by 1e-6 A, which
# moves Fc by about 1e-5; docs/findings/ls0-and-sigma0.md)
KNOWN = {"0.5": {"R1(all)": "1 digit at the rounding boundary"}}


def ins_with_osf(osf):
    return probe.ins_text(ls_cycles=0).replace("FVAR 1.0 0.6", "FVAR %s 0.6" % osf)


def check(c, osf):
    """The rows that fail among the statistics and the osf (the atom table has no su
    at L.S. 0, so its rows are not judged here)."""
    known = KNOWN.get(osf, {})
    unexpected = []
    for r in c.failures:
        if r.item not in STATISTICS and not r.item.startswith("FVAR"):
            continue
        if r.item in known and abs(r.shelxl - r.takanawa) <= 1.0001e-4:
            continue
        unexpected.append(r)
    return unexpected


@pytest.mark.parametrize("osf", ["2.0", "0.5"])
def test_statistics_at_the_input_osf_agree_with_shelxl(tmp_path, osf):
    hkl = probe.hkl_text(probe.ins_text(ls_cycles=10))
    c = compare.compare(ins_with_osf(osf), hkl, tmp_path, name="ls0_" + osf.replace(".", ""),
                        mem="2g")
    print(compare.format_comparison(c, all_rows=True))
    assert check(c, osf) == [], compare.format_comparison(c, all_rows=True)


@pytest.mark.xfail(strict=True, reason="SHELXL estimates an osf of exactly 1.0 at L.S. 0; "
                   "takanawa does not reproduce the estimate (docs/findings/ls0-and-sigma0.md)")
def test_statistics_at_the_default_osf_agree_with_shelxl(tmp_path):
    hkl = probe.hkl_text(probe.ins_text(ls_cycles=10))
    c = compare.compare(ins_with_osf("1.0"), hkl, tmp_path, name="ls0_10", mem="2g")
    assert check(c, "1.0") == [], compare.format_comparison(c, all_rows=True)


def test_the_two_scales_are_named_where_the_most_disagreeable_table_differs_from_shelxls(tmp_path):
    # step L-6r (review 1-5): at L.S. 0 with an osf of the input that the least squares does not confirm, R1, wR2 and
    # GooF are on the scale of that osf and the Most Disagreeable table and the analysis of variance on the scale of the
    # least squares, and the table differs from shelxl's by more than its digits (docs/findings/ls0-and-sigma0.md,
    # I-25): the listing names it.  With the osf that the least squares gives the table agrees and nothing is named.
    from takanawa.dev import listing_check, listing_format_check as lfc
    hkl = probe.hkl_text(probe.ins_text(ls_cycles=10))
    for osf, differs in (("2.0", True), ("0.5", True), ("0.3852", False)):
        directory = tmp_path / osf.replace(".", "")
        directory.mkdir()
        out = lfc.run_both(ins_with_osf(osf), hkl, directory, "t")
        report = listing_check.check(out["shelxl"][0], out["shelxl"][1], out["takanawa"][0], out["takanawa"][1], "t")
        named = [line for line in out["takanawa"][1].splitlines() if "L.S. 0 keeps the overall scale factor" in line]
        assert bool(report.table_failures) is differs, (osf, [r.note for r in report.table_failures][:3])
        assert len(named) == (1 if differs else 0), (osf, named)
        if differs:
            assert named[0] in out["takanawa"][0].splitlines()


@pytest.mark.parametrize("lst", [4, 6])
@pytest.mark.parametrize("fvar", ["0.99", "1.4"])
def test_the_fcf_and_the_r1_after_merging_of_a_model_that_does_not_fit_agree_with_shelxl(tmp_path, fvar, lst):
    """HKLF 4 data, a model that lacks one atom, L.S. 0 and an osf of the input (0.99 and 1.4) that is far from the scale of the
    least squares: the scale K of shelxl's .fcf is that of one pass of the least squares at osf^2, not that of the fixed point
    (4.6 % higher at 0.99 in the first comparison, step T-1b), in LIST 4 (Fo^2/K) and LIST 6 (Fo'^2), and so is the scale of the
    `R1 = ... for N unique reflections after merging for Fourier` line of name.lst and the standard output (docs/findings/
    hklf5-abin-twst.md, T-1b and its section of the fix; ls0-and-sigma0.md 2.2)."""
    s = hs.structure("P 1 21/c 1", seed=7, d_min=0.9, cell=(7.914, 6.358, 10.858, 90.0, 97.5, 90.0))
    lines = [line[:28] for line in hs.raw_lines(s, [[(h, 1)] for h in s.indices], lambda b: 1.0, noise=1.0, seed=3, absolute=0.99 ** 2)]
    ins = hs.subset_ins(s, [0, 1, 2, 3, 4, 6], ls=0, hklf="HKLF 4", extra_lines=["FMAP 2", "PLAN 5"], fvar=fvar, lists=("LIST %d" % lst,))
    out = listing_check.run_both(ins, "\n".join(lines) + "\n", tmp_path, "cmp")
    report = fcf_check.compare(out["shelxl_fcf"], out["takanawa_fcf"], "cmp")
    assert out["shelxl_fcf"].strip() and report.ok and report.n_rows > 100, fcf_check.format_report(report)
    check = listing_check.check(out["shelxl"][0], out["shelxl"][1], out["takanawa"][0], out["takanawa"][1], "cmp",
                                symmetry=out["symmetry"], ties=out["ties"])
    merged = [p for p in check.pairs if p.kind == "R1 after merging"]
    assert merged and all(p.layout_ok and p.values_ok is not False for p in merged), listing_check.format_report(check)
