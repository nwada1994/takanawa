"""The allowance of tests/shelxl/test_listing_compare.py for the ties at the end of the most
disagreeable reflections (KNOWN_TIES): what it lets through, and what it does not."""

import types

import pytest

import test_listing_compare as t
from takanawa.dev import listing_check


def row(error, shelxl=True, takanawa=True, hkl=(1, 2, 3)):
    values = (hkl, 10.0, 20.0, error, 0.1, 1.0)
    return listing_check.TableRow(hkl, values if shelxl else None, values if takanawa else None,
                                  shelxl == takanawa, "")


def report(*rows):
    return types.SimpleNamespace(table=list(rows), table_failures=[r for r in rows if r.ok is not True])


def test_the_last_reflection_swapped_for_one_with_the_same_error_is_a_tie():
    r = report(row(3.0, hkl=(1, 0, 0)), row(2.9, takanawa=False, hkl=(2, 0, 0)),
               row(2.9, shelxl=False, hkl=(3, 0, 0)))
    assert t.tied_at_the_end(r)


@pytest.mark.parametrize("rows", [
    # a different printed Error/esd: a real difference
    [row(3.0), row(2.9, takanawa=False, hkl=(2, 0, 0)), row(2.8, shelxl=False, hkl=(3, 0, 0))],
    # a reflection missing in the middle of the table, not at its end
    [row(3.0, takanawa=False, hkl=(2, 0, 0)), row(2.5, shelxl=False, hkl=(3, 0, 0)), row(2.4)],
    # only one of the tables has the extra reflection
    [row(3.0), row(2.9, takanawa=False, hkl=(2, 0, 0))],
    # nothing to excuse
    [row(3.0)],
])
def test_other_differences_of_the_table_are_not_a_tie(rows):
    assert not t.tied_at_the_end(report(*rows))
