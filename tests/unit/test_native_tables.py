"""The C++ kernel's functions for the tables of a cycle (native_tables.py) against the dense numpy forms they replace.  The
structures are those of tests/data/cod; without the library (scripts/build_native.sh) the tests skip themselves."""

from pathlib import Path

import numpy as np
import pytest

from takanawa import cycle_tables, native_tables, reflections
from takanawa.dev import cifref, shelxl
from takanawa.refine import Refinement
from takanawa.shelx import build

COD = Path(__file__).parents[1] / "data" / "cod"
needs = pytest.mark.skipif(not native_tables.available(), reason="the C++ kernel is not built (or is older than its tables)")


def packed_matrix(n, seed):
    """A symmetric matrix with a covariance's diagonal, its packed upper triangle by rows and its dense form."""
    rng = np.random.default_rng(seed)
    a = rng.normal(size=(n, n)) * rng.choice([0.0, 0.01, 0.4, 0.9], size=(n, n), p=[0.3, 0.4, 0.2, 0.1])
    dense = (a + a.T) / 2
    dense[np.arange(n), np.arange(n)] = 1.0 + rng.random(n)
    rows = [dense[i, i:] for i in range(n)]
    return np.concatenate(rows), dense


def numpy_pairs(dense, factor, inverse, limit, inclusive, scales=None):
    """The dense form of cycle_tables._DenseCovariance.large: numpy's `corr` and its mask above the diagonal."""
    scaled = dense * factor
    if scales is not None:
        scaled = scaled * np.outer(scales, scales)
    return cycle_tables._DenseCovariance(scaled).large(inverse, limit, inclusive)


def test_the_positions_of_the_diagonal_in_the_packed_triangle():
    packed, dense = packed_matrix(9, 1)
    assert (packed[native_tables.diagonal_positions(9)] == np.diagonal(dense)).all()


@needs
@pytest.mark.parametrize("n,seed", [(1, 0), (2, 1), (7, 2), (60, 3), (203, 4)])
@pytest.mark.parametrize("limit,inclusive", [(0.5, False), (0.25, False), (0.1 - 1e-12, True)])
@pytest.mark.parametrize("scaled", [False, True])
def test_the_large_correlations_are_those_of_the_dense_matrix_in_the_same_bits(n, seed, limit, inclusive, scaled):
    packed, dense = packed_matrix(n, seed)
    factor = 1.0000123
    scales = np.random.default_rng(seed + 5).choice([1.0, -1.0, 0.8123, -1.7, 1.3333333], size=n) if scaled else None
    full = dense * factor
    if scaled:
        full = full * np.outer(scales, scales)
    sd = np.sqrt(np.diagonal(full))
    inverse = np.divide(1.0, sd, out=np.zeros(n), where=sd > 0)
    first, second, value = numpy_pairs(dense, factor, inverse, limit, inclusive, scales)
    got = native_tables.large_correlations(packed, n, factor, inverse, limit, inclusive, scales, capacity=3)
    assert len(got[0]) == len(first)
    assert (got[0] == first).all() and (got[1] == second).all() and (got[2] == value).all()
    diagonal = cycle_tables._PackedCovariance(packed, n, factor, scales).diagonal()
    assert (diagonal == np.diagonal(full)).all()


@needs
def test_the_correlations_grow_the_buffer_that_was_too_small():
    packed, dense = packed_matrix(40, 5)
    inverse = 1.0 / np.sqrt(np.diagonal(dense))
    small = native_tables.large_correlations(packed, 40, 1.0, inverse, 0.01, False, capacity=1)
    large = native_tables.large_correlations(packed, 40, 1.0, inverse, 0.01, False, capacity=10 ** 6)
    assert len(small[0]) > 100 and all((a == b).all() for a, b in zip(small, large))


@needs
@pytest.mark.parametrize("n,seed", [(1, 0), (5, 1), (130, 2), (517, 3)])
@pytest.mark.parametrize("scaled", [False, True])
def test_the_symmetric_product_is_the_dense_product_to_the_order_of_the_additions(n, seed, scaled):
    packed, dense = packed_matrix(n, seed)
    x = np.random.default_rng(seed + 10).normal(size=n)
    scales = np.random.default_rng(seed + 5).choice([1.0, -1.0, 0.8123, -1.7], size=n) if scaled else None
    y = native_tables.symmetric_product(packed, n, 1.7, x, scales)
    full = dense * 1.7
    if scaled:
        full = full * np.outer(scales, scales)
    assert np.abs(y - full @ x).max() <= 1e-13 * np.abs(full).sum(axis=1).max() * np.abs(x).max()


def refinement(cod_id):
    deposit = cifref.read_deposit(COD / ("%s.cif" % cod_id))
    text = shelxl.edited(deposit.res_text, drop={"ACTA", "EXTI", "TWIN", "BASF"})
    model = build.build(text, disp_defaults=deposit.reference.dispersion)
    raw = reflections.read_hklf4(deposit.hkl_text, build.crystal_symmetry(model.ins))
    fo, _ = reflections.prepare(raw, model.wavelength, reflections.options_for(model))
    return Refinement(model, fo, riding_u="shelxl", weighting_b="smtbx", may_parallelise=False)


@needs
@pytest.mark.parametrize("cod_id", ["2243923", "2023249", "1571068"])      # (1571068 has rotating methyl groups: tors rows)
def test_the_tables_of_a_cycle_do_not_depend_on_the_route_of_the_covariance_matrix(cod_id, monkeypatch):
    """The packed route and the dense one list the same rows and the same correlations; the OSF row and its correlations
    (made with a product of the matrix with a vector) agree to the last digits."""
    def cycles():
        r = refinement(cod_id)
        r.run(2)
        return r.cycles

    packed_route = cycles()
    monkeypatch.setattr(native_tables, "available", lambda: False)
    dense_route = cycles()
    for a, b in zip(packed_route, dense_route):
        assert len(a.parameters) == len(b.parameters)
        for p, q in zip(a.parameters, b.parameters):
            assert (p.number, p.label, p.atom) == (q.number, q.label, q.atom)
            if p.label == "OSF":
                assert p.value == pytest.approx(q.value, rel=1e-13) and p.su == pytest.approx(q.su, rel=1e-12)
            else:
                assert (p.value, p.su, p.shift, p.change) == (q.value, q.su, q.shift, q.change)
        if a.correlation is None:
            assert b.correlation is None
            continue
        assert len(a.correlation.elements) == len(b.correlation.elements)
        for (r1, n1, m1), (r2, n2, m2) in zip(a.correlation.elements, b.correlation.elements):
            assert (n1, m1) == (n2, m2) and r1 == pytest.approx(r2, rel=1e-11)


# ---- the reading of an HKLF 4 file by the kernel

def hkl_text(rows, end=True):
    lines = ["%4d%4d%4d%8.2f%8.2f" % row for row in rows]
    return "\n".join(lines + (["   0   0   0    0.00    0.00"] if end else [])) + "\n"


def iotbx_numbers(text):
    import io

    import iotbx.shelx.hklf
    reader = iotbx.shelx.hklf.reader(file_object=io.StringIO(text))
    return np.array(list(reader.indices())), reader.data().as_numpy_array(), reader.sigmas().as_numpy_array()


@needs
def test_a_wrong_length_is_an_error_and_not_a_read_outside_the_array():
    packed = np.arange(1.0, 7.0)                                       # 3 parameters
    for call in (lambda: native_tables.symmetric_product(packed, 3, 1.0, np.ones(4)),
                 lambda: native_tables.symmetric_product(packed, 4, 1.0, np.ones(4)),
                 lambda: native_tables.symmetric_product(packed, 3, 1.0, np.ones(3), scales=np.ones(2)),
                 lambda: native_tables.large_correlations(packed, 3, 1.0, np.ones(2), 0.5, False)):
        with pytest.raises(ValueError):
            call()


def test_the_reader_of_the_kernel_is_used_where_the_kernel_has_it():
    """Without this the tests below would be skipped in silence where the reader does not make iotbx's numbers."""
    if native_tables._hklf_function() is None:
        pytest.skip("the kernel has no tk_read_hklf")
    assert native_tables._calibrated() is not None


needs_hklf = pytest.mark.skipif(native_tables._calibrated() is None,
                                reason="the kernel has no tk_read_hklf, or does not make iotbx's numbers on this machine")


@needs_hklf
def test_the_numbers_of_the_hklf_lines_are_the_ones_iotbx_makes_in_every_bit():
    rng = np.random.default_rng(11)
    m = np.concatenate([rng.integers(-999999, 9999999, 60000), rng.integers(-99, 100, 2000), rng.integers(-99999, 99999, 5000) * 100,
                        [0, -0, 1, -1, 99999999 // 10, -(99999999 // 100)]])
    rows = [(int(a) % 31 - 15, int(a) % 17 - 8, int(a) % 13 + 1, x / 100.0, abs(x) / 77.0) for a, x in enumerate(m)
            if len("%8.2f%8.2f" % (x / 100.0, abs(x) / 77.0)) == 16]
    text = hkl_text(rows)
    got = native_tables.read_hklf4(text)
    truth = iotbx_numbers(text)
    assert got is not None and len(got[1]) == len(rows)
    for a, b in zip(got, truth):
        assert np.array_equal(a, b)
    # the plain number the text says is not what iotbx makes of it (7.16 is 7.159999999999999 on x86_64): the kernel follows iotbx
    assert len(got[1]) > 1000


@needs_hklf
def test_what_stands_after_the_line_of_zeros_is_not_read_and_a_missing_one_ends_at_the_end():
    rows = [(1, 2, 3, 12.5, 0.5), (-1, 0, 4, -3.25, 1.0)]
    text = hkl_text(rows) + "_computing_structure_solution     'SHELXT 2018/2 (Sheldrick, 2018)'\nEND\n"
    got = native_tables.read_hklf4(text)
    assert got[0].tolist() == [[1, 2, 3], [-1, 0, 4]] and got[1].tolist() == [12.5, -3.25] and got[2].tolist() == [0.5, 1.0]
    without = native_tables.read_hklf4(hkl_text(rows, end=False))
    assert without[0].tolist() == [[1, 2, 3], [-1, 0, 4]]
    unfinished = hkl_text(rows, end=False)[:-1]                 # the last line has no line feed
    assert native_tables.read_hklf4(unfinished)[1].tolist() == [12.5, -3.25]


@needs_hklf
@pytest.mark.parametrize("text", [
    "",                                                              # nothing
    "   0   0   0    0.00    0.00\n",                                # no data
    "   1   2   3   12.50    0.50   1\n   0   0   0    0.00    0.00\n",          # another width in the file (28 and 32 mixed)
    "   1   2   3   12.50    0.50   x\n   0   0   0    0.00    0.00   1\n",          # a batch number that is no number
    "   1   2   3   12.50    0.50   1x\n   0   0   0    0.00    0.00   1x\n",         # a width of 33
    "   1   2   3   12.50    0.50 1 2\n   0   0   0    0.00    0.00   1\n",          # a blank inside the batch number
    "   1   2   3   12.50    0.50\r\n   0   0   0    0.00    0.00\r\n",          # carriage returns
    "   1   2   3   12.50    0.50\n   1   2\n   0   0   0    0.00    0.00\n",    # a short line
    "   1   2   3  1250      0.50\n   0   0   0    0.00    0.00\n",              # no point
    "   1   2   3   12.50     .50\n   0   0   0    0.00    0.00\n",              # no digit in front of the point
    "   1   2   3  +12.50    0.50\n   0   0   0    0.00    0.00\n",              # a plus
    "   1   2 x3   12.50    0.50\n   0   0   0    0.00    0.00\n",                # a letter
    "   1   2   3   1 2.50    0.50\n   0   0   0    0.00    0.00\n",              # a blank inside
    "   1   2   3   12.5E    0.50\n   0   0   0    0.00    0.00\n",
])
def test_a_line_that_is_not_of_the_simple_form_is_left_to_iotbx(text):
    assert native_tables.read_hklf4(text) is None


@needs_hklf
def test_the_line_of_zeros_may_be_the_last_without_a_line_feed():
    got = native_tables.read_hklf4("   1   2   3   12.50    0.50\n   0   0   0    0.00    0.00")
    assert got[0].tolist() == [[1, 2, 3]]


def test_read_hklf4_gives_the_same_array_with_and_without_the_kernel(monkeypatch):
    from cctbx import crystal
    from takanawa import reflections
    cs = crystal.symmetry(unit_cell=(10, 12, 14, 90, 100, 90), space_group_symbol="P 1 21/c 1")
    rng = np.random.default_rng(3)
    rows = [(int(a), int(b), int(c), float(f), float(abs(f)) / 9) for a, b, c, f in zip(
        rng.integers(-9, 10, 800), rng.integers(-9, 10, 800), rng.integers(1, 10, 800), np.round(rng.normal(size=800) * 300, 2))]
    text = hkl_text(rows) + "junk after the end\n"
    with_kernel = reflections.read_hklf4(text, cs)
    monkeypatch.setattr(native_tables, "read_hklf4", lambda text: None)
    without = reflections.read_hklf4(text, cs)
    assert list(with_kernel.indices()) == list(without.indices())
    assert np.array_equal(with_kernel.data().as_numpy_array(), without.data().as_numpy_array())
    assert np.array_equal(with_kernel.sigmas().as_numpy_array(), without.sigmas().as_numpy_array())
    assert with_kernel.anomalous_flag() == without.anomalous_flag() and with_kernel.is_xray_intensity_array()
    assert [str(x) for x in with_kernel.info().labels] == [str(x) for x in without.info().labels]


@needs
def test_the_su_of_the_free_variables_do_not_depend_on_the_route_of_the_covariance_matrix(monkeypatch):
    """COD 2023249 has a free variable (a PART with FVAR): its su from the packed triangle and from the dense matrix agree to the
    order of the additions."""
    r = refinement("2023249")
    r.run(2)
    r.evaluate()
    packed_route = r.free_variable_su()
    assert packed_route and all(value > 0 for value in packed_route.values())
    monkeypatch.setattr(native_tables, "available", lambda: False)
    dense_route = r.free_variable_su()
    assert packed_route.keys() == dense_route.keys()
    for number in packed_route:
        assert packed_route[number] == pytest.approx(dense_route[number], rel=1e-12)


@needs_hklf
def test_the_lines_with_a_batch_number_are_read_as_iotbx_reads_them():
    rng = np.random.default_rng(12)
    rows = [(int(a), int(b), int(c), float(f), float(abs(f)) / 9) for a, b, c, f in zip(
        rng.integers(-9, 10, 3000), rng.integers(-9, 10, 3000), rng.integers(1, 10, 3000), np.round(rng.normal(size=3000) * 300, 2))]
    batches = rng.choice(["   1", "   2", "  -1", "    ", "  12", "-100", "   0"], size=len(rows))
    text = "\n".join("%4d%4d%4d%8.2f%8.2f%s" % (*row, batch) for row, batch in zip(rows, batches)) + "\n   0   0   0    0.00    0.00   1\n"
    got = native_tables.read_hklf4(text)
    truth = iotbx_numbers(text)
    assert got is not None and len(got[1]) == len(rows)
    for a, b in zip(got, truth):
        assert np.array_equal(a, b)
    # and the whole of the reader: the same array as through iotbx
    from cctbx import crystal

    from takanawa import reflections
    cs = crystal.symmetry(unit_cell=(10, 12, 14, 90, 100, 90), space_group_symbol="P 1 21/c 1")
    with_kernel = reflections.read_hklf4(text, cs)
    assert list(with_kernel.indices()) == [tuple(int(v) for v in row) for row in truth[0]]


def odd_lines(count, seed):
    """Lines of 28 characters whose fields are what the writers of .hkl files make of them, and also what they should not: a point
    in front, behind or nowhere, blanks inside, signs, an exponent, a tab, nines and zeros, a field that fills its columns."""
    rng = np.random.default_rng(seed)
    chars = np.array(list(" -0123456789.0123456789 EeDd+\t"))
    digits = np.array(list("0123456789"))

    def field(n):
        kind = int(rng.integers(0, 6))
        if kind == 0:
            return "".join(rng.choice(chars, size=n))
        number = "".join(rng.choice(digits, size=int(rng.integers(1, n + 1))))
        if kind == 1 and len(number) < n:
            at = int(rng.integers(0, len(number) + 1))
            number = number[:at] + "." + number[at:]
        elif kind == 2 and len(number) < n - 1:
            number = "-" + number[:1] + "." + number[1:]
        elif kind == 3 and len(number) < n:
            number += "."
        elif kind == 4:
            number = "0." + number[:n - 2]
        elif kind == 5 and rng.integers(0, 2):
            number = number.replace("0", "9")
        number = number[:n]
        return number.rjust(n) if rng.integers(0, 8) else number.ljust(n)

    return ["".join(("%4d" % v) if rng.integers(0, 12) else field(4) for v in rng.integers(-15, 16, 3)) + field(8) + field(8)
            for _ in range(count)]


@needs_hklf
def test_the_lines_that_the_kernel_takes_are_read_as_iotbx_reads_them_whatever_their_fields_look_like():
    """Each line alone (with the line of zeros): the kernel leaves it to iotbx or makes the same bits (also a minus zero) and the
    same indices; the lines that it takes are a part of them (about one in five of these)."""
    end = "   0   0   0    0.00    0.00\n"
    taken, differences = 0, []
    pending = []
    for line in odd_lines(20000, 5):
        got = native_tables.read_hklf4(line + "\n" + end)
        if got is not None:
            pending.append((line, got))
    taken = len(pending)
    # iotbx reads the taken lines in blocks (a block that it cannot read, or reads differently, is asked line by line)
    for start in range(0, taken, 500):
        block = pending[start:start + 500]
        try:
            truth = iotbx_numbers("\n".join(line for line, _ in block) + "\n" + end)
        except RuntimeError:
            truth = None
        if truth is not None and len(truth[1]) == len(block):
            mine = [np.concatenate([got[k] for _, got in block]) for k in range(3)]
            if (np.array_equal(mine[0], truth[0]) and np.array_equal(mine[1].view(np.int64), truth[1].view(np.int64))
                    and np.array_equal(mine[2].view(np.int64), truth[2].view(np.int64))):
                continue
        for line, got in block:
            truth = iotbx_numbers(line + "\n" + end)
            if not (np.array_equal(got[0], truth[0]) and np.array_equal(got[1].view(np.int64), truth[1].view(np.int64))
                    and np.array_equal(got[2].view(np.int64), truth[2].view(np.int64))):
                differences.append(line)
    assert taken > 1000
    assert not differences, differences[:5]


@needs_hklf
@pytest.mark.parametrize("text", [
    "   1   2   3   12.50    0.50\n   0   0   0    0.00    0.00\n",
    "   1   2   3   12.50    0.50\n   1   2   3   12.50    0.50\n   0   0   0    0.00    0.00\nthe rest is not read\n   1   2   3\n",
    "   1   2   3   12.50    0.50\n   1   2   3   12.50    0.50",          # no line of zeros, no line feed at the end
    "   1   2   3   12.50    0.50\n   1   2   3   12.50    0.50\n",
    "   1   2   3   12.50    0.50\n   1   2   3   12.50    0.50\n\n",         # a blank line at the end
    "   1   2   3   12.50    0.50\n   0   0   0    0.00    0.00\r\n",
    "   1   2   3   12.50    0.50\r\n   1   2   3   12.50    0.50\r\n   0   0   0    0.00    0.00\r\n",
    "   1   2   3   12.50    0.50\n   1   2   3   12.5",                        # cut in the middle of a line
    "   1   2   3   12.50    0.50\n   1   2   3   12.50    0.5",
    "   1   2   3   12.50    0.50\n   1   2   3   12.50    0.50\n   1   2",
    "   1   2   3   12.50    0.50\n   1   2   3   12.50    0.50   \n   0   0   0    0.00    0.00\n",
    "   1   2   3 1250.        0.50\n   0   0   0    0.00    0.00\n",
    "   1   2   3  -12.50   -0.50\n  -1  -2  -3 -999999.  9999999\n   0   0   0    0.00    0.00\n",
    "   1   2   3  12.5E+1    0.50\n   0   0   0    0.00    0.00\n",
    "   1   2   3  1.0E+400    0.50\n   0   0   0    0.00    0.00\n",
    "   1   2   3   12.50    0.50  -1\n   1   2   4   12.50    0.50  -2\n   0   0   0    0.00    0.00   0\n",     # HKLF 5 numbers
    "   1   2   3   12.50    0.50  -1\n   1   2   4   12.50    0.50   1\n   1   2   5   12.50    0.50    \n   0   0   0    0.00    0.00   0\n",
    "   1   2   3   12.50    0.50\n   1   2   3   12.50    0.50  -1\n   0   0   0    0.00    0.00\n",             # 28 and 32 mixed
    "   1   2   3   12.50    0.50  -1\n   1   2   3   12.50    0.50\n   0   0   0    0.00    0.00\n",
    "   1   2   3   12.50    0.50\n\t  1   2   4   12.50    0.50\n   0   0   0    0.00    0.00\n",
    "   0   0   0    0.00    0.00\n",
    "",
    "\n",
    "\n   1   2   3   12.50    0.50\n",
])
def test_the_whole_reader_gives_the_array_or_the_error_iotbx_gives(monkeypatch, text):
    from cctbx import crystal
    cs = crystal.symmetry(unit_cell=(10, 12, 14, 90, 100, 90), space_group_symbol="P 1 21/c 1")

    def read():
        try:
            array = reflections.read_hklf4(text, cs)
        except Exception as e:
            return type(e), str(e)
        return (list(array.indices()), array.data().as_numpy_array().view(np.int64).tolist(),
                array.sigmas().as_numpy_array().view(np.int64).tolist(), array.anomalous_flag(), array.is_xray_intensity_array())

    with_kernel = read()
    monkeypatch.setattr(native_tables, "read_hklf4", lambda text: None)
    assert with_kernel == read()
