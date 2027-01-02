"""WGHT with c, d, e and f (docs/findings/reflections-weights-0-6.md): the weights, the text of the .lst and of the CIF, the
partition P of the suggestion, and the kernel's weights against those of the route without it (their agreement with SHELXL is
in tests/shelxl/test_wght_extended_compare.py)."""

import math
from pathlib import Path

import numpy as np
import pytest
from cctbx import uctbx, xray

from takanawa import cif_writer, extinction, listing, native_rows, weighting
from takanawa.dev import cifref, shelxl
from takanawa.reflections import options_for, prepare, read_hklf4
from takanawa.refine import Refinement
from takanawa.shelx import build

COD = Path(__file__).parents[1] / "data" / "cod"
CELL = uctbx.unit_cell((10, 11, 12, 90, 100, 90))
INDICES = [(1, 0, 0), (2, 3, -4), (0, 5, 1)]
SIX = "0.03 0.5 1.5 30 100 0.2"


def parameters(*values):
    full = list(values) + [0.1, 0.0, 0.0, 0.0, 0.0, 1 / 3][len(values):]
    return dict(zip("abcdef", full))


def test_there_are_no_terms_where_the_last_four_are_their_defaults():
    assert extinction.terms(parameters(0.03, 0.5), CELL, INDICES) is None
    assert extinction.terms(parameters(0.03, 0.5, 0, 0, 0, 0.33333), CELL, INDICES) is None


@pytest.mark.parametrize("c", [0.0, 2.0, -2.0])
def test_the_weights_of_the_six_numbers(c):
    a, b, d, e, f, k = 0.03, 0.5, 30.0, 100.0, 0.2, 2.5
    terms = extinction.terms(parameters(a, b, c, d, e, f), CELL, INDICES)
    fo_sq = np.array([120.0, -3.0, 45.0])
    sigma = np.array([4.0, 2.0, 3.0])
    fc_sq = np.array([40.0, 1.5, 20.0])
    w = extinction.weights(fo_sq, sigma, fc_sq, 1.0, k, a, b, terms)
    for i, h in enumerate(INDICES):
        s = math.sqrt(CELL.d_star_sq(h)) / 2
        q = 1.0 if c == 0 else math.exp(c * s * s) if c > 0 else 1 - math.exp(c * s * s)
        p = f * max(fo_sq[i], 0) + (1 - f) * k * fc_sq[i]
        expected = q / (sigma[i] ** 2 + (a * p) ** 2 + b * k * p + (d + e * s) * k * k)
        assert w[i] == pytest.approx(expected, rel=1e-12)
    assert extinction.weights(fo_sq[1:], sigma[1:], fc_sq[1:], 1.0, k, a, b, terms[1:]) == pytest.approx(w[1:])


def test_the_text_of_the_weights_in_the_cif():
    formula = cif_writer.weighting_formula
    assert formula(parameters(0.03, 0.5, 2)) == (
        "w=exp[2.0000(sin\\q/\\l)^2^)]/[\\s^2^(Fo^2^)+(0.0300P)^2^+0.5000P] where P=(Fo^2^+2Fc^2^)/3")
    assert formula(parameters(0.03, 0.5, -2)) == (
        "w={1-exp[-2.0000(sin\\q/\\l)^2^)]}/[\\s^2^(Fo^2^)+(0.0300P)^2^+0.5000P] where P=(Fo^2^+2Fc^2^)/3")
    assert formula(parameters(0.03, 0.5, 1.5, 3, 20, 0.2)) == (
        "w=exp[1.5000(sin\\q/\\l)^2^)]/[\\s^2^(Fo^2^)+(0.0300P)^2^+0.5000P+3.0000+20.0000sin\\q/\\l]"
        " where P=(0.2000Fo^2^+0.8000Fc^2^)")
    assert formula(parameters(0.03, 0.5, 0, -1, -5)) == (
        "w=1/[\\s^2^(Fo^2^)+(0.0300P)^2^+0.5000P-1.0000-5.0000sin\\q/\\l] where P=(Fo^2^+2Fc^2^)/3")
    assert formula(parameters(0.0)) == "w=1/[\\s^2^(Fo^2^)] where P=(Fo^2^+2Fc^2^)/3"


def test_the_weight_lines_of_the_listing():
    assert listing.weight_lines(0.03, 0.5) == [listing.weight_line(0.03, 0.5)]
    assert listing.weight_lines(0.03, 0.5, -2.0) == [
        " Weight = [    1.00 +   -1.00 * exp (   -2.00*s^2 ) ] / [ sigma^2(Fo^2) + 0.0000 +   0.50*P + (0.0300*P)^2 + 0.0000*s ]",
        " where s = sin(theta)/lambda  and  P = Max (  0.33333*Fo^2, 0 ) + 0.66667*Fc^2"]
    assert listing.weight_lines(0.03, 0.5, 1.5, 30.0, 100.0, 0.2)[0] == (
        " Weight = [    0.00 +    1.00 * exp (    1.50*s^2 ) ] / [ sigma^2(Fo^2) +30.0000 +   0.50*P + (0.0300*P)^2 +*******"
        "*s ]")


def test_the_suggestion_takes_the_partition_of_wght():
    rng = np.random.default_rng(1)
    fc_sq = rng.exponential(100.0, 800)
    sigma = 1 + 0.02 * fc_sq
    fo_sq = fc_sq + rng.normal(0, 1, 800) * np.sqrt(sigma ** 2 + (0.05 * fc_sq) ** 2)
    assert weighting.suggest_with_steps(fo_sq, sigma, fc_sq, 1.0, 50)[0] == weighting.suggest_with_steps(
        fo_sq, sigma, fc_sq, 1.0, 50, f=1 / 3)[0]
    assert weighting.suggest_with_steps(fo_sq, sigma, fc_sq, 1.0, 50, f=1.0)[0] != weighting.suggest(
        fo_sq, sigma, fc_sq, 1.0, 50)


def refinement(wght, extra=""):
    deposit = cifref.read_deposit(COD / "2244034.cif")
    text = shelxl.edited(deposit.res_text, drop={"ACTA", "EXTI", "TWIN", "BASF", "WGHT"}, add=["WGHT " + wght] + extra.split("|"))
    model = build.build(text, disp_defaults=deposit.reference.dispersion)
    raw = read_hklf4(deposit.hkl_text, build.crystal_symmetry(model.ins))
    fo, _ = prepare(raw, model.wavelength, options_for(model))
    return Refinement(model, fo, riding_u="shelxl", weighting_b="smtbx", may_parallelise=False,
                      extinction=xray.shelx_extinction_correction(
                          model.xray_structure.unit_cell(), model.wavelength, 0.001) if extra else None)


@pytest.mark.skipif(native_rows.LIB is None, reason="the C++ kernel is not built")
@pytest.mark.parametrize("extra", ["", "EXTI 0.001"])
def test_the_weights_of_the_kernel_are_those_without_it(monkeypatch, extra):
    monkeypatch.setenv("TAKANAWA_DOUBLE", "1")
    results = []
    for native in (True, False):
        r = refinement(SIX, extra)
        if not native:
            r.ls.native = None
        r.ls.build_up()
        results.append((np.array(r.ls.normal_matrix_packed_u()), np.array(r.ls.weights)))
    (matrix, w), (matrix_0, w_0) = results
    assert np.abs(matrix - matrix_0).max() < 1e-11 * np.abs(matrix_0).max()
    assert np.abs(w / w_0 - 1).max() < 1e-11


@pytest.mark.parametrize("given, count", [
    ((0.03, 0.5), 2), ((0.03, 0.0), 1), ((0.03, 0.5, 0, 5), 4), ((0.03, 0.5, 0, 5, 0, 0), 4), ((0.03, 0.5, 0, 0, 0, 0), 2),
    ((0.03, 0.5, 0, 0, 0, 0.5), 6), ((0.03, 0.5, 0, 0, 0, 1 / 3), 2),
])
def test_the_wght_of_the_run_in_the_res(given, count):
    from takanawa.shelx import write_res
    assert len(write_res.input_wght_line(given).split()) == 1 + count
