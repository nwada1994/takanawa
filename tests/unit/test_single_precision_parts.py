"""The single precision switch (TAKANAWA_FP32, src/takanawa/fp32.py; docs/findings/fp32.md): the parts that it turns on do what
they are for, and nothing of it is there when it is not set.  The structures are those of tests/data/cod (in git)."""

import os
from pathlib import Path

import numpy as np
import pytest
from scitbx.array_family import flex

from takanawa import fp32, lapack, native_rows, reflections
from takanawa.dev import cifref, shelxl
from takanawa.refine import Refinement
from takanawa.shelx import build

COD = Path(__file__).parents[1] / "data" / "cod"
needs = pytest.mark.skipif(native_rows.LIB is None or lapack.functions() is None, reason="the C++ kernel is not built")


def test_the_switch_reads_its_words(monkeypatch):
    monkeypatch.delenv("TAKANAWA_FP32", raising=False)
    assert fp32.parts() == set() and not fp32.on("P") and not fp32.on("J")
    monkeypatch.setenv("TAKANAWA_FP32", "P, Cr,Jp,log=/dev/null")
    assert fp32.parts() == {"P", "Cr", "Jp"} and fp32.settings()[1] == "/dev/null"
    assert fp32.on("C") and fp32.on("J") and not fp32.on("I")
    assert fp32.on("P")
    monkeypatch.setenv("TAKANAWA_FP32", "P,Jp,final64")
    assert not fp32.on("P", final=True) and fp32.on("P", final=False)
    monkeypatch.setenv("TAKANAWA_FP32", "single")
    with pytest.raises(ValueError):
        fp32.parts()


def packed_matrix(n, seed=1, condition=1e4):
    """A positive definite matrix whose diagonal runs over 6 orders of magnitude (as the occupancies and the positions of a
    structure do), as the flex.double of its upper triangle by rows, and the dense one."""
    rng = np.random.default_rng(seed)
    q, _ = np.linalg.qr(rng.normal(size=(n, n)))
    eigenvalues = np.logspace(0, np.log10(condition), n)
    a = (q * eigenvalues) @ q.T
    scale = np.logspace(0, 3, n)[rng.permutation(n)]
    a = a * scale[:, None] * scale[None, :]
    a = 0.5 * (a + a.T)
    return flex.double(np.concatenate([a[i, i:] for i in range(n)])), a


@needs
@pytest.mark.parametrize("words, solution_error, inverse_error", [
    ("C", 1e-3, 1e-12), ("Cr", 1e-11, 1e-12), ("I", 1e-12, 1e-3), ("Ir", 1e-12, 1e-11), ("Cr,Ir", 1e-11, 1e-11)])
def test_the_factor_in_single_precision(monkeypatch, words, solution_error, inverse_error):
    n = 150
    packed, a = packed_matrix(n)
    b = np.random.default_rng(2).normal(size=n)
    exact_x, exact_inverse = np.linalg.solve(a, b), np.linalg.inv(a)
    monkeypatch.setenv("TAKANAWA_FP32", words)
    factor = lapack.factorise(packed, n)
    assert isinstance(factor, lapack.MixedFactor)
    x = factor.solve(flex.double(b)).as_numpy_array()
    assert np.abs(x - exact_x).max() / np.abs(exact_x).max() < solution_error
    inverse = factor.inverse().as_numpy_array()
    full = np.zeros((n, n))
    full[np.triu_indices(n)] = inverse
    full = full + np.triu(full, 1).T
    d = np.sqrt(np.diag(exact_inverse))
    assert (np.abs(full - exact_inverse) / d[:, None] / d[None, :]).max() < inverse_error


@needs
@pytest.mark.parametrize("condition, event", [(1e8, "solution"), (1e12, "spotrf failed")])
def test_what_single_precision_cannot_carry_goes_to_double(monkeypatch, tmp_path, condition, event):
    """A condition of 1e8 factorises in float32 but the refinement of the solution does not converge (the log says it
    fell back); 1e12 is not positive definite in float32 (spotrf fails): the double factor is the ordinary one."""
    n = 120
    packed, a = packed_matrix(n, condition=condition)
    log = tmp_path / "log.jsonl"
    monkeypatch.setenv("TAKANAWA_FP32", "Cr,Ir,log=%s" % log)
    factor = lapack.factorise(packed, n)
    assert isinstance(factor, lapack.MixedFactor) == (event == "solution")
    b = np.ones(n)
    x = factor.solve(flex.double(b)).as_numpy_array()
    assert np.abs(a @ x - b).max() < 1e-12 * (np.abs(a) @ np.abs(x)).max()       # a backward stable solution, as double gives
    assert event in log.read_text()
    if event == "solution":
        assert '"fallback": true' in log.read_text()


def refinement(cod_id):
    deposit = cifref.read_deposit(COD / ("%s.cif" % cod_id))
    text = shelxl.edited(deposit.res_text, drop={"ACTA", "EXTI", "TWIN", "BASF"})
    model = build.build(text, disp_defaults=deposit.reference.dispersion)
    raw = reflections.read_hklf4(deposit.hkl_text, build.crystal_symmetry(model.ins))
    fo, _ = reflections.prepare(raw, model.wavelength, reflections.options_for(model))
    return Refinement(model, fo, riding_u="shelxl", weighting_b="smtbx", may_parallelise=False)


@needs
@pytest.mark.parametrize("cod_id", ["2243923", "2023249"])
def test_the_rows_of_the_float_kernel(cod_id):
    r = refinement(cod_id)
    ls = r.ls
    ls.reparametrisation.linearise()
    ls.reparametrisation.store()
    indices = ls.observations.fo_sq.indices()[:400]
    jac = ls.reparametrisation.jacobian_transpose_matching_grad_fc()
    kernel = native_rows.Kernel(native_rows.Structure(ls.xray_structure, indices), ls.xray_structure, jac)
    exact = np.empty((400, jac.n_rows))
    f0, i0 = kernel.rows(0, 400, exact)
    scale = np.maximum(np.abs(exact).max(axis=0), 1e-300)
    for flags, limit in ((0, 5e-5), (native_rows.SINGLE_PHASE64, 3e-6),
                         (native_rows.SINGLE_PHASE64 | native_rows.SINGLE_SUM32, 3e-6)):
        design = np.empty_like(exact)
        f, i = kernel.rows(0, 400, design, single=flags)
        assert np.abs(f - f0).max() < limit * np.abs(f0).max()
        assert (np.abs(design - exact) / scale).max() < limit
        wide = np.empty(exact.shape, dtype=np.float32)
        kernel.rows(0, 400, wide, single=flags)
        assert (np.abs(wide - exact) / scale).max() < limit
    # the kernel without a design matrix (F only, the final statistics) stays double
    assert np.array_equal(kernel.rows(0, 400, single=0)[0], f0)


@needs
def test_the_tf32_rows_are_ten_bits_and_their_two_parts_make_the_row():
    lib = native_rows.LIB
    rng = np.random.default_rng(3)
    n, p = 5, 40
    design = rng.normal(size=(n, p)) * np.logspace(-3, 4, p)
    w, fo, fc = np.ones(n), np.ones(n), np.ones(n)
    high, low = np.empty((n, p), dtype=np.float32), np.empty((n, p), dtype=np.float32)
    yo, yc = np.zeros(p), np.zeros(p)
    lib.tk_weigh_tf32(n, p, w.ctypes.data, fo.ctypes.data, fc.ctypes.data, design.ctypes.data, yo.ctypes.data,
                      yc.ctypes.data, high.ctypes.data, low.ctypes.data, 1)
    assert not (high.view(np.uint32) & 0x1FFF).any() and not (low.view(np.uint32) & 0x1FFF).any()
    assert (np.abs(high - design) <= 2.0 ** -11 * np.abs(design) * 1.0001).all()                  # round to nearest, 10 bits
    assert (np.abs(high.astype(float) + low - design) <= 2.0 ** -22 * np.abs(design) * 1.01).all()  # H + L to about 2^-22
    assert np.allclose(yo, design.sum(axis=0))
