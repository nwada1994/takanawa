"""A refinement that refines no parameter of an atom, against shelxl (spec §2)."""

import pytest

from takanawa.dev import compare, shelxl

import scale_only_inputs

pytestmark = [pytest.mark.shelxl,
              pytest.mark.skipif(shelxl.find() is None, reason="shelxl not installed")]


@pytest.mark.parametrize("add", ["", "EXTI 0.001", scale_only_inputs.TWIN], ids=["osf", "exti", "basf"])
def test_no_parameter_of_an_atom(add, tmp_path):
    text, hkl = scale_only_inputs.fixed_atoms(add)
    result = compare.compare(text, hkl, tmp_path, name="fixed", mem="2g")
    assert not result.failures, compare.format_comparison(result)
    assert sum(row.ok is not None for row in result.rows) > 100


@pytest.mark.parametrize("cycles", ["CGLS 4", "L.S. 0"], ids=["cgls", "ls0"])
def test_no_parameter_of_an_atom_with_other_cycles(cycles, tmp_path):
    text, hkl = scale_only_inputs.fixed_atoms("", cycles=cycles)
    result = compare.compare(text, hkl, tmp_path, name="fixed", mem="2g")
    # (the U of a riding H, 1.2 times a fixed U, can lie on the tie of the 5th decimal: one unit there is the rounding)
    failures = [row for row in result.failures if not (row.item.endswith(" U") and abs(row.shelxl - row.takanawa) < 1e-5)]
    assert not failures, compare.format_comparison(result)
    assert sum(row.ok is not None for row in result.rows) > 100
