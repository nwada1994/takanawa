"""The work of a cycle that the threads of -t share (docs/findings/gpu.md, "Using all the cores"): the numbers do not depend on the number of
threads, and what goes wrong in a thread goes wrong where it does without them."""

import threading

import numpy as np
import pytest

from takanawa import native_rows, single

N, P = 700, 37


@pytest.fixture
def table():
    return np.random.default_rng(11).standard_normal((N, P))


@pytest.fixture
def digits(monkeypatch):
    """What `check_rows` asks `single.require_digits`: (the sums of squares of the differences, of the double rows)."""
    seen = []
    monkeypatch.setattr(single, "require_digits", lambda error, signal, what: seen.append((error.copy(), signal.copy())))
    return seen


def rows_of(table, noise=0.0):
    threads = set()

    def make_rows(start, end, design):
        threads.add(threading.get_ident())
        design[:] = table[start:end] * (1.0 if design.dtype != np.float32 else 1.0 + noise)
    make_rows.threads = threads
    return make_rows


def test_the_sample_of_the_rows_is_the_same_with_any_number_of_threads(table, digits):
    for workers in (1, 2, 5, 12):
        native_rows.check_rows(rows_of(table, 1e-6), N, P, workers=workers)
    assert len(digits) == 4
    for error, signal in digits[1:]:
        assert np.array_equal(error, digits[0][0]) and np.array_equal(signal, digits[0][1])
    assert digits[0][0].max() > 0 and digits[0][1].min() > 0       # (the sample was looked at)


def test_the_sample_is_made_in_the_threads_that_were_asked_for(table, digits):
    make_rows = rows_of(table)
    native_rows.check_rows(make_rows, N, P, workers=4)
    assert threading.get_ident() not in make_rows.threads and 1 <= len(make_rows.threads) <= 4
    one = rows_of(table)
    native_rows.check_rows(one, N, P, workers=1)
    assert one.threads == {threading.get_ident()}


def test_the_float_rows_of_the_card_are_asked_for_in_order_in_this_thread_and_a_range_that_it_gives_none_for_is_left_out(table, digits):
    asked = []

    def card(start, end):
        asked.append((start, end, threading.get_ident()))
        return None if len(asked) == 3 else table[start:end].astype(np.float32)
    native_rows.check_rows(rows_of(table), N, P, card, workers=4)
    assert [a[:2] for a in asked] == sorted(a[:2] for a in asked) and len(asked) == len(native_rows.sample_ranges(N))
    assert {a[2] for a in asked} == {threading.get_ident()}
    # the same sample made one range short: that range is not in the sums
    expected = np.zeros(P)
    for k, (start, end) in enumerate(native_rows.sample_ranges(N), 1):
        if k != 3:
            difference = table[start:end].astype(np.float32).astype(float) - table[start:end]
            expected += np.einsum("ij,ij->j", difference, difference)
    assert np.array_equal(digits[0][0], expected)


def test_a_range_beyond_floats_range_is_left_out_and_what_else_goes_wrong_is_raised(table, digits):
    ranges = native_rows.sample_ranges(N)

    def beyond(start, end, design):
        if design.dtype == np.float32 and start == ranges[1][0]:
            raise native_rows.FloatRange(end - start)
        design[:] = table[start:end]
    native_rows.check_rows(beyond, N, P, workers=3)
    assert len(digits) == 1

    def broken(start, end, design):
        if design.dtype != np.float32 and start == ranges[2][0]:
            raise ValueError("the rows of %d" % start)
        design[:] = table[start:end]
    with pytest.raises(ValueError, match="the rows of %d" % ranges[2][0]):
        native_rows.check_rows(broken, N, P, workers=3)
    assert len(digits) == 1
