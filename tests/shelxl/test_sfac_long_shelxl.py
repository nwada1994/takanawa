"""The long form of SFAC against shelxl (spec §2; docs/findings/sfac-long.md)."""

import re

import pytest

from takanawa.dev import compare, shelxl

import sfac_inputs

pytestmark = [pytest.mark.shelxl,
              pytest.mark.skipif(shelxl.find() is None, reason="shelxl not installed")]

ELECTRON_WAVELENGTH = "0.019687"


def check(result):
    assert not result.failures, compare.format_comparison(result)
    assert sum(row.ok is not None for row in result.rows) > 30


def edited(res, cycles):
    return shelxl.edited(res, drop={"ACTA"}, ls_cycles=cycles)


def electron(res, **options):
    lines = [sfac_inputs.long_line(name, 0, 0, 0, table="electron", **options) for name in sfac_inputs.elements(res)]
    return re.sub(r"(?m)^CELL +\S+", "CELL " + ELECTRON_WAVELENGTH, sfac_inputs.rewrite(res, long_lines=lines))


def test_x_ray_coefficients(tmp_path):
    _, long, hkl = sfac_inputs.both_forms("2022811")
    check(compare.compare(edited(long, 8), hkl, tmp_path, name="x", mem="2g"))


def test_electron_coefficients(tmp_path):
    res, hkl = sfac_inputs.cod("2022811")
    # (the X-ray data with the factors of the electrons: many cycles to the minimum, as the start is far from it; the
    # methyl groups are not turned, their torsion is nearly flat in such a fit)
    text = electron(res).replace("AFIX 137", "AFIX  33")
    check(compare.compare(edited(text, 100), hkl, tmp_path, name="e", mem="2g"))


def test_a_line_with_the_constant_alone(tmp_path):
    res, hkl = sfac_inputs.cod("2022811")
    lines = ["SFAC C 0 0 0 0 0 0 0 0 6.646 0.0033 0.0016 11.5 0.77 12.011" if name == "C" else "SFAC " + name
             for name in sfac_inputs.elements(res)]
    # (many cycles to the minimum, and the methyl groups not turned: as with the factors of the electrons)
    text = sfac_inputs.rewrite(res, long_lines=lines).replace("AFIX 137", "AFIX  33")
    check(compare.compare(edited(text, 100), hkl, tmp_path, name="flat", mem="2g"))


def test_short_and_long_lines_with_disp(tmp_path):
    res, hkl = sfac_inputs.cod("2022811")
    lines = ["SFAC C H N", sfac_inputs.long_line("O", 0.0106, 0.006, 32.5),
             sfac_inputs.long_line("CL", 0.1484, 0.1585, 1100.0, radius=0.99),
             sfac_inputs.long_line("I", -0.4742, 1.8119, 40000.0), "DISP $C 0.0033 0.0016 11.5", "DISP $O 0.02 0.01 40"]
    text = sfac_inputs.rewrite(res, long_lines=lines)
    check(compare.compare(edited(text, 8), hkl, tmp_path, name="mix", mem="2g"))


@pytest.mark.parametrize("scale", [13.4 / 7.9994, 13.6 / 7.9994])
def test_rigu_takes_the_factor_at_theta_zero_as_the_number_of_electrons(scale, tmp_path):
    # RIGU leaves out a row where the numbers of electrons of a pair differ by 7.5 or more: O made heavier than that or
    # not by its coefficients (C: 6.0).  The same restraints as shelxl: their number, in both listings
    res, hkl = sfac_inputs.cod("2244034")
    lines = [sfac_inputs.long_line(name, 0, 0, 0, scale=scale if name == "O" else 1.0, radius=None)
             for name in sfac_inputs.elements(res)]
    text = re.sub(r"(?m)^(UNIT .*)$", r"\1\nRIGU", sfac_inputs.rewrite(res, long_lines=lines))
    result = compare.compare(edited(text, 40), hkl, tmp_path, name="rigu", mem="2g")
    rows = {row.item: row for row in result.rows}
    assert rows["restraints"].ok, compare.format_comparison(result)


@pytest.mark.parametrize("start", [0, 1000])
def test_extinction_at_the_wavelength_of_electrons(start, tmp_path):
    # EXTI's column of the normal matrix is tiny at 0.02 A (lambda^3) and below the floor of D-50, and it must be refined
    # all the same: both programs end at the same value.  shelxl's steps and su of EXTI are smaller than the matrix
    # gives (docs/findings/sfac-long.md), and its .lst shows a su of at most 9.99999
    text, hkl = sfac_inputs.electron_extinction_input(40, start=start)
    result = compare.compare(text, hkl, tmp_path, name="exti", mem="2g")
    rows = {row.item: row for row in result.rows}
    assert rows["EXTI"].ok, compare.format_comparison(result)
    assert float(rows["EXTI"].takanawa) < 100
