"""WGHT with c, d, e and f against shelxl (docs/findings/reflections-weights-0-6.md): the statistics, the .fcf, the weight
lines of the .lst, the weights of the CIF, the WGHT lines of the .res and the difference map, with the data of probe.py and
the same data with EXTI and as an inversion twin."""

import re

import pytest

from takanawa.dev import fcf_check, listing_check, shelxl

import probe
import test_hklf5 as t

pytestmark = [
    pytest.mark.shelxl,
    pytest.mark.skipif(shelxl.find() is None, reason="shelxl not installed"),
]


def inputs(wght, extra=()):
    ins = probe.ins_text(ls_cycles=4)
    hkl = probe.hkl_text(ins)
    ins = ins.replace("WGHT 0.03 0.5", "WGHT %s" % wght).replace("HKLF 4", "\n".join([*extra, "ACTA", "LIST 4", "HKLF 4"]))
    return ins, hkl


def lines_of(text, pattern):
    return [line.rstrip() for line in text.split("\n") if re.match(pattern, line)]


def run(tmp_path, ins, hkl):
    out = listing_check.run_both(ins, hkl, tmp_path, "m", mem="2g")
    listings = {program: shelxl.read_listing(out[program][1]) for program in ("shelxl", "takanawa")}
    for field in ("n_gt", "n_all", "n_parameters", "r1_gt", "r1_all"):
        assert getattr(listings["takanawa"], field) == getattr(listings["shelxl"], field), field
    for field in ("wr2", "goof"):
        assert abs(getattr(listings["takanawa"], field) - getattr(listings["shelxl"], field)) <= 0.0011, field
    report = fcf_check.compare(out["shelxl_fcf"], out["takanawa_fcf"], "wght")
    assert report.ok, fcf_check.format_report(report)
    # the weights of each cycle, as written
    weight = r" Weight = | where s = sin"
    assert lines_of(out["takanawa"][1], weight) == lines_of(out["shelxl"][1], weight)
    assert lines_of(out["shelxl"][1], weight)
    # the WGHT of the run before FVAR, and the suggestion (a search that stops a step or two of its last grid away)
    res = {p: (tmp_path / p / "m.res").read_text(encoding="latin-1") for p in ("shelxl", "takanawa")}
    ours, theirs = (lines_of(res[p], "WGHT") for p in ("takanawa", "shelxl"))
    assert ours[0] == theirs[0]
    (a, b), (c, d) = (tuple(float(v) for v in lines[-1].split()[1:]) for lines in (ours, theirs))
    assert abs(a - c) <= 0.0003 and abs(b - d) <= 0.03, (ours[-1], theirs[-1])
    cif = {p: (tmp_path / p / "m.cif").read_text(encoding="latin-1") for p in ("shelxl", "takanawa")}
    formula = {p: re.search(r"^_refine_ls_weighting_details\n(.*)$", cif[p], re.M).group(1) for p in cif}
    assert formula["takanawa"] == formula["shelxl"]
    density = r"_refine_diff_density_(max|min)"
    assert lines_of(cif["takanawa"], density) == lines_of(cif["shelxl"], density)
    return out


@pytest.mark.parametrize("wght", [
    "0.03 0.5 2", "0.03 0.5 -2", "0.03 0.5 0 50", "0.03 0.5 0 0 100", "0.03 0.5 0 0 0 0.9", "0.03 0.5 1.5 30 100 0.2",
    "0.03 0.5 0 -1 -5",
])
def test_the_six_numbers_of_wght_agree_with_shelxl(tmp_path, wght):
    run(tmp_path, *inputs(wght))


@pytest.mark.parametrize("extra", [["EXTI 0.001"], ["TWIN 1 0 0 0 -1 0 0 0 -1", "BASF 0.005"]], ids=["exti", "twin"])
def test_the_six_numbers_of_wght_with_another_correction_agree_with_shelxl(tmp_path, extra):
    run(tmp_path, *inputs("0.03 0.5 1.5 30 100 0.2", extra))


@pytest.mark.parametrize("ls", [0, 15])
def test_the_six_numbers_of_wght_of_hklf_5_data_agree_with_shelxl(tmp_path, ls):
    s = t.synth()
    ins = t.hs.ins_for(s, ls=ls, basf=[0.3], lists=("LIST 4", "FMAP 2", "PLAN 10"),
                       extra_lines=("WGHT 0.03 0.5 1.5 30 100 0.2",))
    t.assert_agrees(tmp_path, ins, t.hs.hklf5(s, [t.LAW2], [0.3], noise=1.0, seed=1)[0], table=False)
