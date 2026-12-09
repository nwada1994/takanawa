"""FVAR rows of the comparison (spec §2): a free variable that an occupancy or a
restraint target uses must be on both sides, with a value and a su; an unused
one is compared as before when shelxl prints it."""

import pytest

from takanawa.dev import compare


def failed(rows):
    return [r.item for r in rows if r.ok is False]


def test_used_free_variable_on_both_sides_passes():
    rows = []
    compare._free_variable_rows(rows, {"FVAR 2": (0.7, 0.01)}, [0.8, 0.7], [0.8, 0.7],
                                {2}, {2: 0.01})
    assert rows and failed(rows) == []


def test_used_free_variable_missing_from_listing_fails():
    rows = []
    compare._free_variable_rows(rows, {}, [0.8, 0.7], [0.8, 0.7], {2}, {2: 0.01})
    assert failed(rows) == ["FVAR 2 (used, missing: shelxl listing, shelxl su)"]


def test_used_free_variable_missing_su_on_either_side_fails():
    rows = []
    compare._free_variable_rows(rows, {"FVAR 2": (0.7, None)}, [0.8, 0.7], [0.8, 0.7],
                                {2}, {2: 0.01})
    assert failed(rows) == ["FVAR 2 (used, missing: shelxl su)"]
    rows = []
    compare._free_variable_rows(rows, {"FVAR 2": (0.7, 0.01)}, [0.8, 0.7], [0.8, 0.7],
                                {2}, {})
    assert failed(rows) == ["FVAR 2 (used, missing: takanawa su)"]


def test_used_free_variable_missing_from_res_fails():
    rows = []
    compare._free_variable_rows(rows, {"FVAR 3": (0.5, 0.01)}, [0.8, 0.7], [0.8, 0.7, 0.5],
                                {3}, {3: 0.01})
    assert failed(rows) == ["FVAR 3 (used, missing: shelxl .res)"]


def test_unused_free_variable_missing_from_listing_is_not_a_failure():
    rows = []
    compare._free_variable_rows(rows, {}, [0.8, 0.7], [0.8, 0.7], set(), {})
    assert rows == [] and failed(rows) == []


def test_unrounded_fvar_still_requires_written_value():
    rows = []
    compare._free_variable_rows(rows, {"FVAR 2": (0.7, 0.01)}, [0.8, 0.7],
                                [0.8, 0.700001], {2}, {2: 0.01}, [0.8])
    assert failed(rows) == ["FVAR 2 (used, missing: takanawa .res)"]


def test_unused_free_variable_is_compared_by_value_and_has_no_su_on_our_side():
    # shelxl prints 9.99999 for an FVAR that no parameter carries (docs/findings/unused-fvar.md)
    rows = []
    compare._free_variable_rows(rows, {"FVAR 2": (0.5, 9.99999)}, [0.8, 0.5], [0.8, 0.5],
                                set(), {})
    assert [r.item for r in rows] == ["FVAR 2", "FVAR 2 su"]
    assert failed(rows) == []


def test_unused_free_variable_value_off_by_more_than_half_a_printed_unit_fails():
    rows = []
    compare._free_variable_rows(rows, {"FVAR 2": (0.5, 9.99999)}, [0.8, 0.50001], [0.8, 0.5],
                                set(), {})
    assert failed(rows) == ["FVAR 2"]


def test_unused_free_variable_with_a_su_on_our_side_fails():
    rows = []
    compare._free_variable_rows(rows, {"FVAR 2": (0.5, 9.99999)}, [0.8, 0.5], [0.8, 0.5],
                                set(), {2: 0.01})
    assert failed(rows) == ["FVAR 2 su"]


def test_zero_su_on_our_side_passes_for_a_free_variable_fixed_as_an_occupancy():
    # fixonly: FVAR 2 names an occupancy that is not refined; takanawa's su is 0
    rows = []
    compare._free_variable_rows(rows, {"FVAR 2": (0.5, 9.99999)}, [0.8, 0.5], [0.8, 0.5],
                                set(), {2: 0.0})
    assert failed(rows) == []


def test_used_free_variable_with_shelxl_9999_su_still_fails():
    # the exception is only for an FVAR that takanawa does not carry
    rows = []
    compare._free_variable_rows(rows, {"FVAR 2": (0.5, 9.99999)}, [0.8, 0.5], [0.8, 0.5],
                                {2}, {2: 0.01})
    assert failed(rows)


def test_unused_free_variable_missing_on_our_side_fails():
    # takanawa's value is absent (e.g. it dropped the FVAR): not a pass
    rows = []
    compare._free_variable_rows(rows, {"FVAR 3": (0.5, 9.99999)}, [0.8, 0.6, 0.5], [0.8, 0.6],
                                set(), {})
    assert failed(rows) == ["FVAR 3"]


def test_unused_free_variable_whose_res_value_differs_fails():
    # takanawa's value agrees with shelxl's, but the .res it writes holds another one
    rows = []
    compare._free_variable_rows(rows, {"FVAR 2": (0.5, 9.99999)}, [0.8, 0.5], [0.8, 0.5],
                                set(), {}, [0.8, 0.7])
    assert failed(rows) == ["FVAR 2"]


def test_unused_free_variable_missing_from_our_res_fails():
    rows = []
    compare._free_variable_rows(rows, {"FVAR 2": (0.5, 9.99999)}, [0.8, 0.5], [0.8, 0.5],
                                set(), {}, [0.8])
    assert failed(rows) == ["FVAR 2"]


def test_carried_free_variable_with_shelxl_9999_su_and_no_su_on_our_side_fails():
    # the exception is only for an FVAR that takanawa does not carry: a carried one must have
    # its su from takanawa, whatever shelxl prints
    rows = []
    compare._free_variable_rows(rows, {"FVAR 2": (0.5, 9.99999)}, [0.8, 0.5], [0.8, 0.5],
                                {2}, {})
    assert failed(rows) == ["FVAR 2 (used, missing: takanawa su)"]


def test_carried_free_variable_with_shelxl_9999_su_and_zero_su_on_our_side_fails():
    rows = []
    compare._free_variable_rows(rows, {"FVAR 2": (0.5, 9.99999)}, [0.8, 0.5], [0.8, 0.5],
                                {2}, {2: 0.0})
    assert failed(rows) == ["FVAR 2 su"]
