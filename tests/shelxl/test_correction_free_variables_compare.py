"""EXTI and SWAT with a U tied to a free variable, a free occupancy and FMAP -2 against shelxl
(docs/findings/reflections-weights-0-6.md): the statistics, EXTI or SWAT with its su, the FVAR, the .fcf, the Q peaks and
the CIF, with the data of probe.py multiplied by an extinction or a solvent factor."""

import math
import re

import pytest
from cctbx import miller
from cctbx.array_family import flex

from takanawa.dev import fcf_check, listing_check, shelxl
from takanawa.shelx import build

import probe

pytestmark = [
    pytest.mark.shelxl,
    pytest.mark.skipif(shelxl.find() is None, reason="shelxl not installed"),
]


def model_and_data(kind):
    """(.ins, .hkl) of probe.py with C1 isotropic and its U (and that of C3) tied to the free variable 3, the data with
    extinction (EXTI) or a solvent (SWAT)."""
    ins = probe.ins_text(ls_cycles=6)
    ins = ins.replace("FVAR 1.0 0.6", "FVAR 1.0 0.6 0.034")
    ins = re.sub(r"(?m)^(C1 1 \S+ \S+ \S+ 11\.0).*$", r"\1 31.0", ins)
    ins = re.sub(r"(?m)^(C3 1 \S+ \S+ \S+ 11\.0).*$", r"\1 31.0", ins)
    hkl = probe.hkl_text(ins)
    structure = build.build(ins).xray_structure
    uc = structure.unit_cell()
    lines = hkl.split("\n")
    indices = [tuple(int(line[k:k + 4]) for k in (0, 4, 8)) for line in lines if line.strip()]
    chosen = miller.set(structure, flex.miller_index([h for h in indices if h != (0, 0, 0)]), True)
    i = chosen.structure_factors_from_scatterers(xray_structure=structure, algorithm="direct").f_calc().as_intensity_array()
    factor = {}
    for h, value in zip(i.indices(), i.data()):
        if kind == "EXTI":
            factor[h] = (1 + 0.05 * value * 0.71073 ** 3 / (1000 * uc.sin_two_theta(h, 0.71073))) ** -0.5
        else:
            a = 1 - 0.6 * math.exp(-8 * math.pi ** 2 * 3.0 * uc.d_star_sq(h) / 4)
            factor[h] = a * a
    scale = []
    for line in lines:
        if not line.strip():
            continue
        h = tuple(int(line[k:k + 4]) for k in (0, 4, 8))
        if h == (0, 0, 0):
            scale.append(line)
            continue
        fo, sig = float(line[12:20]), float(line[20:28])
        scale.append("%s%8.2f%8.2f" % (line[:12], fo * factor[h], sig * math.sqrt(factor[h])))
    extra = ["EXTI 0.03"] if kind == "EXTI" else ["SWAT 0.5 3"]
    return ins.replace("HKLF 4", "\n".join(extra + ["ACTA", "LIST 4", "FMAP -2", "HKLF 4"])), "\n".join(scale) + "\n"


def lines_of(text, pattern):
    return [line.split() for line in text.split("\n") if re.match(pattern, line)]


@pytest.mark.parametrize("kind", ["EXTI", "SWAT"])
def test_a_correction_with_free_variables_and_the_negative_peaks_agree_with_shelxl(tmp_path, kind):
    ins, hkl = model_and_data(kind)
    out = listing_check.run_both(ins, hkl, tmp_path, "m", mem="2g")
    listings = {program: shelxl.read_listing(out[program][1]) for program in ("shelxl", "takanawa")}
    for field in ("n_gt", "n_all", "n_parameters", "r1_gt", "r1_all", "n_merged"):
        assert getattr(listings["takanawa"], field) == getattr(listings["shelxl"], field), field
    for field in ("wr2", "goof"):
        assert abs(getattr(listings["takanawa"], field) - getattr(listings["shelxl"], field)) <= 0.0021, field
    report = fcf_check.compare(out["shelxl_fcf"], out["takanawa_fcf"], kind)
    assert report.ok, fcf_check.format_report(report)
    res = {p: (tmp_path / p / "m.res").read_text(encoding="latin-1") for p in ("shelxl", "takanawa")}
    for pattern in (kind, "FVAR"):
        ours, theirs = (lines_of(res[p], pattern) for p in ("takanawa", "shelxl"))
        assert len(ours) == len(theirs) == 1
        for a, b in zip(ours[0][1:], theirs[0][1:]):
            assert float(a) == pytest.approx(float(b), abs=2e-4)
    # the Q peaks, holes among them (FMAP -2)
    peaks = {p: [float(line[-1]) for line in lines_of(res[p], r"Q\d")] for p in res}
    assert len(peaks["takanawa"]) == len(peaks["shelxl"])
    assert any(height < 0 for height in peaks["shelxl"])
    assert peaks["takanawa"] == pytest.approx(peaks["shelxl"], abs=0.011)
    cif = {p: (tmp_path / p / "m.cif").read_text(encoding="latin-1") for p in ("shelxl", "takanawa")}
    for tag in ("_refine_ls_extinction_coef", "_refine_ls_number_parameters"):
        values = [re.search(r"^%s\s+(\S+)" % tag, cif[p], re.M).group(1) for p in ("takanawa", "shelxl")]
        assert values[0] == values[1], tag
