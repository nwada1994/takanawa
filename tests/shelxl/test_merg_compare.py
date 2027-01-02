"""MERG 0, 1, 3 and 4 against shelxl (docs/findings/reflections-weights-0-6.md): the numbers of the listing, the Flack
values, the .fcf and the items of name.cif that MERG changes.

The data are made up: a non-centrosymmetric version of probe.py (P2(1)2(1)2(1), without the methyl group), every index and
its Friedel mate twice, as different symmetry equivalents.
"""

import random
import re

import pytest
from cctbx.array_family import flex

from takanawa.dev import fcf_check, listing_check, shelxl
from takanawa.shelx import build

import probe

pytestmark = [
    pytest.mark.shelxl,
    pytest.mark.skipif(shelxl.find() is None, reason="shelxl not installed"),
]

ORTHORHOMBIC = (10.0, 11.0, 12.0, 90.0, 90.0, 90.0)
SYMM = "SYMM 0.5-X,-Y,0.5+Z\nSYMM -X,0.5+Y,0.5-Z\nSYMM 0.5+X,0.5-Y,-Z"
OPERATORS = [(1, 1, 1), (-1, -1, 1), (-1, 1, -1), (1, -1, -1)]


def inputs(monkeypatch, extra):
    """(.ins, .hkl): `extra` are the lines put before HKLF."""
    monkeypatch.setattr(probe, "CELL", ORTHORHOMBIC)
    text = probe.ins_text(ls_cycles=4).replace("LATT 1", "LATT -1").replace("SYMM -X,0.5+Y,0.5-Z", SYMM)
    lines = [line for line in text.split("\n") if not line.startswith(("H3", "AFIX"))]
    k = lines.index("HKLF 4")
    ins = "\n".join(lines[:k] + extra + lines[k:])
    xs = build.build(ins).xray_structure
    i = xs.structure_factors(d_min=0.8, algorithm="direct", anomalous_flag=True).f_calc().as_intensity_array()
    scale = 3000.0 / flex.max(i.data())
    rng = random.Random(1)
    rows = []
    for h, value in zip(i.indices(), i.data()):
        for _ in range(2):
            operator = OPERATORS[rng.randrange(4)]
            sigma = 0.03 * scale * value + 2.0
            rows.append("%4d%4d%4d%8.2f%8.2f" % (*(a * b for a, b in zip(h, operator)),
                                                   scale * value + rng.gauss(0.0, sigma), sigma))
    return ins, "\n".join(rows + ["   0   0   0    0.00    0.00", ""])


def run(tmp_path, ins, hkl):
    out = listing_check.run_both(ins, hkl, tmp_path, "m", mem="2g")
    listings = {program: shelxl.read_listing(out[program][1]) for program in ("shelxl", "takanawa")}
    for field in ("n_gt", "n_all", "n_parameters", "r1_gt", "r1_all", "n_merged", "r1_merged"):
        assert getattr(listings["takanawa"], field) == getattr(listings["shelxl"], field), field
    for field in ("wr2", "goof"):
        assert abs(getattr(listings["takanawa"], field) - getattr(listings["shelxl"], field)) <= 0.0011, field
    return out


def flack(listing_text):
    return [line.split() for line in listing_text.split("\n")
            if "by classical fit" in line or "selected quotients" in line]


def cif_items(path, tags):
    text = path.read_text(encoding="latin-1")
    return {tag: re.search(r"^%s\s+(.*)$" % re.escape(tag), text, re.M).group(1).strip() for tag in tags}


def rows_of_list4(text):
    lines = text.split("\n")
    start = next(k for k, line in enumerate(lines) if line.strip() == "_refln_observed_status") + 1
    return [((line[:4], line[4:8], line[8:12]), tuple(float(v) for v in line[12:].split()[:3]))
            for line in lines[start:] if line.strip()]


CIF_TAGS = ("_reflns_number_total", "_reflns_number_gt", "_refine_ls_number_reflns", "_diffrn_reflns_number",
            "_diffrn_reflns_av_R_equivalents", "_diffrn_reflns_av_unetI/netI", "_diffrn_reflns_limit_h_max",
            "_diffrn_measured_fraction_theta_full", "_refine_ls_R_factor_all", "_refine_ls_abs_structure_Flack",
            "_reflns_Friedel_coverage")


@pytest.mark.parametrize("merg", [0, 1])
def test_data_that_are_not_merged_agree_with_shelxl(tmp_path, monkeypatch, merg):
    # OMIT 2 1 1 is a representative index and OMIT -2 -1 1 another of its class: MERG 0 takes an index as it is written,
    # MERG 1 the class of a representative
    ins, hkl = inputs(monkeypatch, ["MERG %d" % merg, "ACTA", "LIST 4", "FMAP 2", "OMIT 2 1 1", "OMIT -2 -1 1",
                                    "OMIT -2 50"])
    out = run(tmp_path, ins, hkl)
    ours, theirs = rows_of_list4(out["takanawa_fcf"]), rows_of_list4(out["shelxl_fcf"])
    assert [h for h, _ in ours] == [h for h, _ in theirs]
    # the values: the measurements of one index under MERG 1 may be in another order, so they are paired by Fo^2 (the Fc^2 of
    # two of them can differ in the last digit)
    def by_observation(rows):
        return sorted(rows, key=lambda r: (r[0], r[1][1]))
    for (_, a), (_, b) in zip(by_observation(ours), by_observation(theirs)):
        assert abs(a[1] - b[1]) <= 0.05 + 1e-5 * abs(b[1]) and abs(a[2] - b[2]) <= 0.011, (a, b)
    assert flack(out["takanawa"][1]) == flack(out["shelxl"][1]) and len(flack(out["shelxl"][1])) == 2
    assert cif_items(tmp_path / "takanawa" / "m.cif", CIF_TAGS) == cif_items(tmp_path / "shelxl" / "m.cif", CIF_TAGS)


def test_list_6_of_unmerged_data_agrees_with_shelxl(tmp_path, monkeypatch):
    ins, hkl = inputs(monkeypatch, ["MERG 0", "LIST 6"])
    out = run(tmp_path, ins, hkl)
    report = fcf_check.compare(out["shelxl_fcf"], out["takanawa_fcf"], "merg0 list 6")
    assert report.ok, fcf_check.format_report(report)


def test_merg_3_of_a_non_centrosymmetric_structure_agrees_with_shelxl(tmp_path, monkeypatch):
    ins, hkl = inputs(monkeypatch, ["MERG 3", "LIST 4"])
    out = run(tmp_path, ins, hkl)
    report = fcf_check.compare(out["shelxl_fcf"], out["takanawa_fcf"], "merg3")
    assert report.same_reflections and report.fc2_over == 0 and report.fo2_over == 0, fcf_check.format_report(report)


def test_merg_4_takes_f_second_as_zero_as_shelxl_does(tmp_path):
    ins = probe.ins_text(ls_cycles=4)
    hkl = probe.hkl_text(ins)
    ins = ins.replace("HKLF 4", "MERG 4\nACTA\nHKLF 4")
    out = run(tmp_path, ins, hkl)
    ours, theirs = (re.findall(r"^ '\S+'\s+'\S+'\s+\S+\s+\S+$", (tmp_path / p / "m.cif").read_text(encoding="latin-1"), re.M)
                    for p in ("takanawa", "shelxl"))
    assert ours == theirs and all(line.endswith("0.0000") for line in ours)
    assert out["takanawa"][1].count("R(int)") == out["shelxl"][1].count("R(int)")
