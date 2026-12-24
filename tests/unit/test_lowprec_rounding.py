"""The 16-bit rounding of the study of FP16 and BF16 products (TAKANAWA_FP32 F16, F16raw, F16x2, B16, B16x3;
native_rows.lowprec_product, docs/findings/fp32.md): the C++ rounding is the IEEE one (FP16: numpy's float16 is the reference),
the split into parts gives the row back, and the product of the rounded rows is what the double product of the same rows is."""

import numpy as np
import pytest

from takanawa import fp32, native_rows

needs = pytest.mark.skipif(native_rows.LIB is None, reason="the C++ kernel is not built")


def split(x, kind, e=None):
    """(a, b, c, counts) of tk_lowprec_split for the 1 x n float32 array x."""
    x = np.ascontiguousarray(x, dtype=np.float32).reshape(1, -1)
    n = x.shape[1]
    a, b, c = (np.zeros_like(x) for _ in range(3))
    counts = np.zeros(4, dtype=np.int64)
    native_rows.LIB.tk_lowprec_split(1, n, x.ctypes.data, None if e is None else e.ctypes.data, kind, a.ctypes.data,
                                     b.ctypes.data, c.ctypes.data, counts.ctypes.data)
    return a[0], b[0], c[0], counts


def sample():
    rng = np.random.default_rng(7)
    bits = rng.integers(0, 2 ** 32, size=300000, dtype=np.uint64).astype(np.uint32)
    bits = bits[(bits & 0x7F800000) != 0x7F800000]                      # no inf, no NaN
    near = np.concatenate([np.float32(2.0) ** np.arange(-30, 18, dtype=np.float32) * f
                           for f in (0.5, 0.75, 1.0, 1.0 + 2.0 ** -11, 1.0 + 2.0 ** -12, 1.5, 1.9999)]
                          + [np.array([65504, 65519.99, 65520, 65536, 1e30, 3.4e38, 1e-40, 1e-45, 0.0], dtype=np.float32)]
                          + [np.float32(2.0) ** -24 * np.arange(0, 1100, dtype=np.float32) * f for f in (1.0, 0.5, 1.5)])
    values = np.concatenate([bits.view(np.float32), near, -near]).astype(np.float32)
    return values[np.isfinite(values)]


@needs
def test_the_fp16_rounding_is_numpys_float16():
    x = sample()
    a, _, _, counts = split(x, 1)
    with np.errstate(over="ignore"):
        expected = x.astype(np.float16).astype(np.float32)
    assert np.array_equal(a.view(np.uint32), expected.view(np.uint32))
    assert counts[3] == len(x)
    assert counts[2] == int((np.isinf(expected) & np.isfinite(x)).sum())
    assert counts[0] == int(((expected == 0) & (x != 0)).sum())
    tiny = (np.abs(expected) > 0) & (np.abs(expected) < 2.0 ** -14)
    assert counts[1] == int(tiny.sum())


def bf16_reference(x):
    """BF16 by arithmetic on float64: 8 significant bits, ties to even, infinity above the float32 range."""
    m, ex = np.frexp(x.astype(np.float64))                              # x = m 2^ex, 0.5 <= |m| < 1
    r = np.ldexp(np.rint(m * 256.0) / 256.0, ex)
    return np.where(np.abs(r) > np.finfo(np.float32).max, np.sign(r) * np.inf, r).astype(np.float32)


@needs
def test_the_bf16_rounding_is_eight_bits_to_nearest_even():
    x = sample()
    x = x[np.abs(x) >= 2.0 ** -120]                                     # (BF16 subnormals are not made by this function)
    a, _, _, _ = split(x, 3)
    assert np.array_equal(a.view(np.uint32), bf16_reference(x).view(np.uint32))
    assert not (a.view(np.uint32) & 0xFFFF)[np.isfinite(a)].any()


@needs
def test_the_parts_make_the_row_back():
    rng = np.random.default_rng(1)
    x = (rng.normal(size=4000) * np.exp(rng.uniform(-3, 3, size=4000))).astype(np.float32)
    h, low, _, _ = split(x, 2)                                          # FP16: x = H + L 2^-11 (here without the powers of two)
    # (L is a subnormal where the rest is below 2^-14 / 2^11: half its quantum 2^-24 is 2^-36 of x)
    assert (np.abs(h.astype(np.float64) + low * 2.0 ** -11 - x) <= 2.0 ** -22 * np.abs(x) * 1.01 + 2.0 ** -36).all()
    h, m, low, _ = split(x, 4)                                          # BF16 x 3: H + M + L is x up to 2^-24
    assert (np.abs(h.astype(np.float64) + m + low - x) <= 2.0 ** -24 * np.abs(x) * 1.01).all()
    h, m, low, _ = split(x, 3)
    assert (np.abs(h - x) <= 2.0 ** -8 * np.abs(x)).all()                  # 8 significant bits: half a unit is 2^-8


@needs
def test_the_exponent_puts_the_largest_value_of_a_column_into_one_to_two():
    rng = np.random.default_rng(2)
    n, p = 50, 6
    rows = (rng.normal(size=(n, p)) * 10.0 ** np.arange(-4, 2)).astype(np.float32)
    rows[:, 3] = 0.0
    maxima, e = np.empty(p, dtype=np.float32), np.empty(p, dtype=np.int32)
    native_rows.LIB.tk_lowprec_exponents(n, p, rows.ctypes.data, maxima.ctypes.data, e.ctypes.data)
    top = np.abs(rows).max(axis=0) * np.ldexp(1.0, -e.astype(int))
    assert e[3] == 0 and top[3] == 0
    assert ((top[[0, 1, 2, 4, 5]] >= 1.0) & (top[[0, 1, 2, 4, 5]] < 2.0)).all()


@needs
@pytest.mark.parametrize("mode", fp32.LOWPREC)
def test_the_product_of_rounded_rows_is_the_product_of_those_rows(mode):
    rng = np.random.default_rng(5)
    n, p = 700, 30
    rows = (rng.normal(size=(n, p)) * 10.0 ** rng.uniform(-3, 3, size=p)).astype(np.float32)
    state = {"design32": np.empty((n, p), dtype=np.float32), "product32": np.empty((p, p), dtype=np.float32)}
    out = np.zeros((p, p))
    native_rows.lowprec_product(mode, rows, state, out)
    exact = rows.astype(np.float64).T @ rows.astype(np.float64)
    scale = np.sqrt(np.outer(np.diag(exact), np.diag(exact)))
    error = (np.triu(out) - np.triu(exact)) / scale
    limit = {"F16": 2e-3, "F16raw": 2e-3, "B16": 8e-3, "F16x2": 2e-6, "B16x3": 2e-6}[mode]
    if mode == "F16raw":
        assert np.isinf(out).any() or np.abs(np.triu(error)).max() > 0     # columns of 1e3 and of 1e-3 are not in FP16's range together
    else:
        assert np.abs(np.triu(error)).max() < limit
    assert fp32.COUNTS[mode][3] > 0
