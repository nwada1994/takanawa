"""The bounds shelxl keeps on the U of the refined atoms after a cycle, the NPD and
'may be split' rules, and the listing lines (docs/findings/npd.md).

The expected numbers come from shelxl 2025/1: runs of one cycle with the shifts
switched off (DAMP 0 0.00001) on atoms whose U was given beyond the bounds, in an
orthorhombic cell (10 x 11 x 12), so that the Cartesian U is the U of the .res.  The
atoms are anisotropic, the input is (U11, U22, U33, U23, U13, U12), and the output is
what shelxl wrote to the .res.
"""

import math

import pytest
from cctbx import adptbx, crystal, sgtbx, uctbx, xray

from takanawa import adp, listing

CELL = uctbx.unit_cell((10.0, 11.0, 12.0, 90.0, 90.0, 90.0))


def aniso(u_shelxl_order, refined=True, site=(0.3, 0.4, 0.5)):
    u11, u22, u33, u23, u13, u12 = u_shelxl_order
    star = adptbx.u_cif_as_u_star(CELL, (u11, u22, u33, u12, u13, u23))
    sc = xray.scatterer(label="C1", site=site, u=star, scattering_type="C")
    sc.flags.set_grad_u_aniso(refined)
    return sc


def u_of(sc):
    u11, u22, u33, u12, u13, u23 = adptbx.u_star_as_u_cif(CELL, sc.u_star)
    return (u11, u22, u33, u23, u13, u12)


# (input, what shelxl wrote)
SHELXL = [
    # U13 beyond 2.0 is cut to 2.0 first, then the negative principal value is raised
    ((0.5, 0.5, 0.5, 0.0, 3.0, 0.0), (1.2495, 0.5, 1.2495, 0.0, 1.2505, 0.0)),
    ((0.5, 0.5, 0.5, 0.0, 2.0, 0.0), (1.2495, 0.5, 1.2495, 0.0, 1.2505, 0.0)),
    ((0.5, 0.5, 0.5, 0.0, 1.0, 0.0), (0.7495, 0.5, 0.7495, 0.0, 0.7505, 0.0)),
    # a Uij below -0.4 is cut to -0.4 (and the tensor stays positive definite)
    ((0.5, 0.5, 0.5, 0.0, 0.0, -0.7), (0.5, 0.5, 0.5, 0.0, 0.0, -0.4)),
    ((0.5, 0.5, 0.5, -0.7, 0.0, 0.0), (0.5, 0.5, 0.5, -0.4, 0.0, 0.0)),
    ((0.5, 0.5, 0.5, 0.0, -0.4, 0.0), (0.5, 0.5, 0.5, 0.0, -0.4, 0.0)),
    # a Uii above 2.0 is cut to 2.0
    ((3.0, 3.0, 3.0, 0.0, 0.0, 0.0), (2.0, 2.0, 2.0, 0.0, 0.0, 0.0)),
    ((2.5, 1.0, 1.0, 0.3, 0.0, 0.0), (2.0, 1.0, 1.0, 0.3, 0.0, 0.0)),
    # a negative principal value is raised to -0.001, keeping the other axes
    ((-1.0, 1.0, 1.0, 0.0, 0.0, 0.0), (-0.001, 1.0, 1.0, 0.0, 0.0, 0.0)),
    ((-0.3, -0.3, -0.3, 0.0, 0.0, 0.3), (-0.0005, -0.0005, -0.001, 0.0, 0.0, 0.0005)),
    ((-0.3, 2.0, 0.5, 0.0, 0.0, 0.5), (0.08628, 2.01671, 0.5, 0.0, 0.0, 0.41966)),
    # a principal value between -0.001 and 0 is left alone
    ((0.05, 0.03, -0.0005, 0.0, 0.0, 0.0), (0.05, 0.03, -0.0005, 0.0, 0.0, 0.0)),
    # U11 is raised to -0.4 only from above -0.5; -0.5 and below it is left alone (a first U
    # value under -0.5 is a riding code to shelxl), the others are cut at -0.4 whatever they are
    # (COD 2244206 C7, P2(1)2(1)2(1), where Ucif is the Cartesian U)
    ((-0.41, 0.6, 0.6, 0.1, 0.1, 0.1), (0.01032, 0.60328, 0.60328, 0.10328, 0.06329, 0.06329)),
    ((-0.45, 0.6, 0.6, 0.1, 0.1, 0.1), (0.01032, 0.60328, 0.60328, 0.10328, 0.06329, 0.06329)),
    ((-0.499, 0.6, 0.6, 0.1, 0.1, 0.1), (0.01032, 0.60328, 0.60328, 0.10328, 0.06329, 0.06329)),
    ((-0.5, 0.6, 0.6, 0.1, 0.1, 0.1), (0.00857, 0.60344, 0.60344, 0.10344, 0.05819, 0.05819)),
    ((-0.501, 0.6, 0.6, 0.1, 0.1, 0.1), (0.00855, 0.60344, 0.60344, 0.10344, 0.05815, 0.05815)),
    ((-1.0, 0.6, 0.6, 0.1, 0.1, 0.1), (0.00383, 0.60343, 0.60343, 0.10343, 0.04135, 0.04135)),
    ((0.6, -0.45, 0.6, 0.1, 0.1, 0.1), (0.60328, 0.01032, 0.60328, 0.06329, 0.10328, 0.06329)),
    ((0.6, -1.0, 0.6, 0.1, 0.1, 0.1), (0.60328, 0.01032, 0.60328, 0.06329, 0.10328, 0.06329)),
    ((0.6, 0.6, -1.0, 0.1, 0.1, 0.1), (0.60328, 0.60328, 0.01032, 0.06329, 0.06329, 0.10328)),
]


@pytest.mark.parametrize("given, written", SHELXL)
def test_limit_reproduces_what_shelxl_writes(given, written):
    sc = aniso(given)
    adp.limit(sc, CELL)
    assert u_of(sc) == pytest.approx(written, abs=2e-5)


def test_limit_leaves_an_ordinary_atom_exactly_alone():
    sc = aniso((0.03, 0.025, 0.02, 0.001, -0.002, 0.003))
    before = tuple(sc.u_star)
    assert adp.limit(sc, CELL) is None
    assert tuple(sc.u_star) == before


@pytest.mark.parametrize("given, written", [
    (-0.3, -0.001), (-0.1, -0.001), (-0.002, -0.001), (-0.0011, -0.001),
    (-0.0005, -0.0005), (0.0, 0.0), (0.0001, 0.0001), (1.999, 1.999), (2.0, 2.0),
    (2.5, 2.0), (3.0, 2.0)])
def test_limit_of_an_isotropic_u(given, written):
    sc = xray.scatterer(label="C1", site=(0.3, 0.4, 0.5), u=given, scattering_type="C")
    sc.flags.set_grad_u_iso(True)
    assert adp.limit(sc, CELL) is None
    assert sc.u_iso == pytest.approx(written, abs=1e-12)


def test_the_cut_at_the_bounds_comes_before_the_raising():
    # [[0.5, 3.0], [3.0, 0.5]] cut to 2.0 first: raising the principal value of
    # [[0.5, 2.0], [2.0, 0.5]] gives 1.2495; without the cut it would give 1.7495
    sc = aniso((0.5, 0.5, 0.5, 0.0, 3.0, 0.0))
    adp.limit(sc, CELL)
    assert u_of(sc)[0] == pytest.approx(1.2495, abs=1e-4)


def test_a_tensor_of_all_negative_values_becomes_a_sphere():
    sc = aniso((-0.09997, -0.08616, -0.06980, 0.0, -0.02052, 0.0))
    adp.limit(sc, CELL)
    values = adp.principal_values(sc, CELL)
    assert values == pytest.approx((-0.001, -0.001, -0.001), abs=1e-9)


def test_the_u_of_a_monoclinic_atom_is_raised_in_cartesian_space():
    # shelxl: C9 in P2(1)/c (beta 100) comes out as a sphere of U = -0.001 whose Ucif has
    # U13 = -0.001 cos(beta*) = -0.00017 (docs/findings/npd.md)
    cell = uctbx.unit_cell((10.0, 11.0, 12.0, 90.0, 100.0, 90.0))
    star = adptbx.u_cif_as_u_star(cell, (-0.09997, -0.08616, -0.06980, 0.0, -0.02052, 0.0))
    sc = xray.scatterer(label="C9", site=(0.1, 0.2, 0.3), u=star, scattering_type="C")
    sc.flags.set_grad_u_aniso(True)
    adp.limit(sc, cell)
    u11, u22, u33, u12, u13, u23 = adptbx.u_star_as_u_cif(cell, sc.u_star)
    assert (u11, u22, u33) == pytest.approx((-0.001,) * 3, abs=1e-9)
    assert (u12, u13, u23) == pytest.approx((0.0, -0.001 * math.cos(math.radians(80)), 0.0),
                                            abs=1e-9)


# For an atom whose U the site symmetry restricts (here the 2-fold axis of P2 along b: U12 =
# U23 = 0) shelxl writes the shifted U, with its negative principal values, and does not raise
# it; the cut at the bounds it does apply.  Same runs as above, with the atoms on the axis
# (x = z = 0).  (input, the U to store, or None, and the U to calculate with, here with the
# lowest principal value of the calculation at -0.001)
ON_THE_AXIS = [
    ((0.5, 0.5, 0.5, 0.0, 1.0, 0.0), (0.5, 0.5, 0.5, 0.0, 1.0, 0.0),
     (0.7495, 0.5, 0.7495, 0.0, 0.7505, 0.0)),
    ((0.5, 0.5, 0.5, 0.0, 3.0, 0.0), (0.5, 0.5, 0.5, 0.0, 2.0, 0.0),
     (1.2495, 0.5, 1.2495, 0.0, 1.2505, 0.0)),
    ((0.5, 0.5, 0.5, 0.0, -0.7, 0.0), None, (0.5, 0.5, 0.5, 0.0, -0.4, 0.0)),
    ((-0.3, -0.3, -0.3, 0.0, 0.0, 0.0), (-0.3, -0.3, -0.3, 0.0, 0.0, 0.0),
     (-0.001, -0.001, -0.001, 0.0, 0.0, 0.0)),
    ((0.3, 0.2, 0.1, 0.0, 0.05, 0.0), None, (0.3, 0.2, 0.1, 0.0, 0.05, 0.0)),
]


def on_the_axis(given):
    symmetry = crystal.symmetry(unit_cell=CELL, space_group_symbol="P 1 2 1")
    sc = aniso(given, site=(0.0, 0.31, 0.0))
    structure = xray.structure(crystal.special_position_settings(symmetry), scatterers=None)
    structure.add_scatterer(sc)
    return structure.scatterers()[0], structure.site_symmetry_table().get(0)


@pytest.mark.parametrize("given, stored, calculated", ON_THE_AXIS)
def test_limit_on_a_rotation_axis_calculates_with_the_raised_u_but_stores_the_other(
        given, stored, calculated):
    sc, site = on_the_axis(given)
    assert site.adp_constraints().n_independent_params() == 4
    kept = adp.limit(sc, CELL, site, before=tuple(sc.u_star))
    assert u_of(sc) == pytest.approx(calculated, abs=2e-5)
    if stored is None:
        assert kept is None
    else:
        star = adptbx.u_star_as_u_cif(CELL, kept)
        assert (star[0], star[1], star[2], star[5], star[4], star[3]) == pytest.approx(
            stored, abs=2e-5)


def test_a_mildly_negative_u_on_an_axis_is_calculated_with_as_it_is():
    # shelxl's COD 1570811 (Fd-3m): C1 comes out with a principal value of -0.0052 and its statistics
    # are those of that U (the exponent of the Debye-Waller factor stays below the cut at 1 for
    # d >= 0.7 A): neither stored nor calculated differently
    sc, site = on_the_axis((0.5, 0.5, 0.5, 0.0, 0.5052, 0.0))     # principal values 1.0052, 0.5, -0.0052
    before = tuple(sc.u_star)
    assert adp.limit(sc, CELL, site, before=before, calc=adp.calc_floor(0.7)) is None
    assert tuple(sc.u_star) == before


def test_a_strongly_negative_u_on_an_axis_is_calculated_with_the_one_at_the_cut():
    sc, site = on_the_axis((0.5, 0.5, 0.5, 0.0, 1.0, 0.0))        # principal value -0.5
    floor = adp.calc_floor(0.8)
    assert floor == pytest.approx(-0.8 ** 2 / (2 * math.pi ** 2))   # 2 pi^2 |U| / d^2 = 1
    stored = adp.limit(sc, CELL, site, before=tuple(sc.u_star), calc=floor)
    assert stored is not None
    values = adp.principal_values(sc, CELL)
    assert values[-1] == pytest.approx(floor, abs=1e-9)


def test_an_atom_in_a_general_position_is_raised_to_minus_0_001_whatever_the_calc_floor():
    sc = aniso((0.5, 0.5, 0.5, 0.0, 1.0, 0.0))
    assert adp.limit(sc, CELL, calc=-0.03) is None
    values = adp.principal_values(sc, CELL)
    assert values[-1] == pytest.approx(-0.001, abs=1e-9)


def test_the_shifts_of_a_cycle_are_added_to_the_stored_u_of_an_atom_on_an_axis():
    sc, site = on_the_axis((0.5, 0.5, 0.5, 0.0, 1.0, 0.0))
    first = adp.limit(sc, CELL, site, before=tuple(sc.u_star))
    before = tuple(sc.u_star)                       # what the cycle starts from: the raised U
    shifted = tuple(a + b for a, b in zip(before, adptbx.u_cif_as_u_star(
        CELL, (0.01, 0.0, 0.0, 0.0, 0.0, 0.0))))       # a shift of U11 by 0.01
    sc.u_star = shifted
    second = adp.limit(sc, CELL, site, before=before, held=first)
    # the stored U is the first stored one plus the shift: U11 0.51, U13 1.0 (-0.5 still)
    star = adptbx.u_star_as_u_cif(CELL, second)
    assert (star[0], star[4]) == pytest.approx((0.51, 1.0), abs=2e-5)


def test_a_centre_of_inversion_leaves_six_independent_u_and_is_raised():
    symmetry = crystal.symmetry(unit_cell=CELL, space_group_symbol="P -1")
    structure = xray.structure(crystal.special_position_settings(symmetry), scatterers=None)
    structure.add_scatterer(aniso((0.5, 0.5, 0.5, 0.0, 1.0, 0.0), site=(0.0, 0.0, 0.0)))
    site = structure.site_symmetry_table().get(0)
    assert not site.is_point_group_1()
    sc = structure.scatterers()[0]
    assert adp.limit(sc, CELL, site, before=tuple(sc.u_star)) is None
    assert u_of(sc) == pytest.approx((0.7495, 0.5, 0.7495, 0.0, 0.7505, 0.0), abs=2e-5)


# Atoms on a rotation axis in other crystal systems: the bounds are put on the parameters that
# shelxl keeps (the first of each group of U11 U22 U33 U23 U13 U12 that the site symmetry ties
# together), and the others follow.  On a 3-fold axis of a hexagonal cell U11 = U22 = 2 U12, so
# a U11 of 3.0 comes out as 2.0 and U12 as 1.0 (COD 2243923 Cl1, R-3; the rest is the same atom
# with other U).  (space group, cell, site, input, what shelxl stored), U as U11 U22 U33 U23
# U13 U12.
HEX = ("P 3", (10.0, 10.0, 12.0, 90.0, 90.0, 120.0), (0.0, 0.0, 0.25))
TETRA = ("P 4", (10.0, 10.0, 12.0, 90.0, 90.0, 90.0), (0.0, 0.0, 0.25))
CUBIC = ("P 2 3", (10.0, 10.0, 10.0, 90.0, 90.0, 90.0), (0.0, 0.0, 0.0))
RESTRICTED = [
    (HEX, (3.0, 3.0, 0.5, 0.0, 0.0, 1.5), (2.0, 2.0, 0.5, 0.0, 0.0, 1.0)),
    (HEX, (0.5, 0.5, 3.0, 0.0, 0.0, 0.25), (0.5, 0.5, 2.0, 0.0, 0.0, 0.25)),
    (HEX, (2.5, 2.5, 2.5, 0.0, 0.0, 1.25), (2.0, 2.0, 2.0, 0.0, 0.0, 1.0)),
    (HEX, (1.5, 1.5, 2.5, 0.0, 0.0, 0.75), (1.5, 1.5, 2.0, 0.0, 0.0, 0.75)),
    (HEX, (-0.9, -0.9, 0.5, 0.0, 0.0, -0.45), (-0.9, -0.9, 0.5, 0.0, 0.0, -0.45)),
    (HEX, (0.5, 0.5, -0.9, 0.0, 0.0, 0.25), (0.5, 0.5, -0.4, 0.0, 0.0, 0.25)),
    (HEX, (-0.9, -0.9, -0.9, 0.0, 0.0, -0.45), (-0.9, -0.9, -0.4, 0.0, 0.0, -0.45)),
    (HEX, (-0.5, -0.5, 2.5, 0.0, 0.0, -0.25), (-0.5, -0.5, 2.0, 0.0, 0.0, -0.25)),
    (HEX, (-0.3, -0.3, 0.2, 0.0, 0.0, -0.15), (-0.3, -0.3, 0.2, 0.0, 0.0, -0.15)),
    (TETRA, (-0.9, -0.9, 0.1, 0.0, 0.0, 0.0), (-0.9, -0.9, 0.1, 0.0, 0.0, 0.0)),
    (TETRA, (0.1, 0.1, -0.9, 0.0, 0.0, 0.0), (0.1, 0.1, -0.4, 0.0, 0.0, 0.0)),
    (TETRA, (-0.9, -0.9, -0.9, 0.0, 0.0, 0.0), (-0.9, -0.9, -0.4, 0.0, 0.0, 0.0)),
    (TETRA, (-0.45, -0.45, 0.1, 0.0, 0.0, 0.0), (-0.4, -0.4, 0.1, 0.0, 0.0, 0.0)),
    (TETRA, (-0.55, -0.55, 0.1, 0.0, 0.0, 0.0), (-0.55, -0.55, 0.1, 0.0, 0.0, 0.0)),
    (CUBIC, (-2.0, -2.0, -2.0, 0.0, 0.0, 0.0), (-2.0, -2.0, -2.0, 0.0, 0.0, 0.0)),
    (CUBIC, (-0.55, -0.55, -0.55, 0.0, 0.0, 0.0), (-0.55, -0.55, -0.55, 0.0, 0.0, 0.0)),
    (CUBIC, (-0.45, -0.45, -0.45, 0.0, 0.0, 0.0), (-0.4, -0.4, -0.4, 0.0, 0.0, 0.0)),
    (CUBIC, (3.0, 3.0, 3.0, 0.0, 0.0, 0.0), (2.0, 2.0, 2.0, 0.0, 0.0, 0.0)),
]


@pytest.mark.parametrize("setting, given, written", RESTRICTED)
def test_the_bounds_are_put_on_the_parameters_shelxl_keeps_on_a_restricted_atom(
        setting, given, written):
    space_group, cell_parameters, site = setting
    cell = uctbx.unit_cell(cell_parameters)
    u11, u22, u33, u23, u13, u12 = given
    star = adptbx.u_cif_as_u_star(cell, (u11, u22, u33, u12, u13, u23))
    sc = xray.scatterer(label="X1", site=site, u=star, scattering_type="C")
    sc.flags.set_grad_u_aniso(True)
    structure = xray.structure(
        crystal.special_position_settings(
            crystal.symmetry(unit_cell=cell, space_group_symbol=space_group)),
        scatterers=None)
    structure.add_scatterer(sc)
    sc, symmetry = structure.scatterers()[0], structure.site_symmetry_table().get(0)
    assert adp.is_restricted(symmetry)
    kept = adp.limit(sc, cell, symmetry, before=tuple(sc.u_star), calc=-1.0)
    c = adptbx.u_star_as_u_cif(cell, sc.u_star if kept is None else kept)
    assert (c[0], c[1], c[2], c[5], c[4], c[3]) == pytest.approx(written, abs=2e-5)


# --- NPD and 'may be split' (shelxl, L.S. 0, the principal values of the input) ---

def with_principal_values(values):
    return aniso((values[0], values[1], values[2], 0.0, 0.0, 0.0))


@pytest.mark.parametrize("values, npd", [
    ((0.05, 0.03, 0.002), False), ((0.05, 0.03, 0.00001), False), ((0.05, 0.03, -0.0001), True),
    ((0.05, 0.03, -0.01), True), ((0.05, 0.03, 0.0), True)])
def test_is_npd(values, npd):
    sc = with_principal_values(values)
    got = adp.principal_values(sc, CELL)
    assert adp.is_npd(got) is npd


@pytest.mark.parametrize("values, split", [
    ((0.2, 0.02, 0.02), True), ((0.201, 0.02, 0.02), True), ((0.199, 0.02, 0.02), False),
    ((0.19, 0.02, 0.02), False), ((0.1, 0.01, 0.01), False), ((0.2, 0.1, 0.1), False),
    ((0.4, 0.1, 0.1), True), ((0.5, 0.15, 0.02), True), ((0.5, 0.21, 0.02), False),
    ((0.6, 0.235, 0.02), True), ((0.6, 0.25, 0.02), False), ((1.0, 0.3, 0.1), True),
    ((1.0, 0.39, 0.02), True), ((1.0, 0.41, 0.02), False),
    ((0.3, 0.15, 0.02), False), ((0.5, 0.4, 0.4), False), ((0.2, 0.2, 0.02), False),
    ((0.5, 0.1, -0.0005), False)])
def test_may_be_split_as_shelxl_counts_it(values, split):
    # the second value is cut at 0.4 times the largest; shelxl's answer for a ratio of exactly
    # 2.5 (0.25 / 0.1, 0.5 / 0.2, ...) goes either way with the rounding of the .ins, so there
    # is no case on the line
    sc = with_principal_values(values)
    assert adp.may_be_split(adp.principal_values(sc, CELL)) is split


def test_split_positions_along_a_principal_axis():
    sc = aniso((0.3, 0.05, 0.02, 0, 0, 0), site=(0.31, 0.17, 0.22))
    first, second = adp.split_positions(sc, CELL)
    assert first == pytest.approx((0.335, 0.17, 0.22))
    assert second == pytest.approx((0.285, 0.17, 0.22))
    assert listing.principal_row("C1", (0.3, 0.05, 0.02), split_positions=(first, second)) == (
        "   0.3000   0.0500   0.0200   C1    may be split into  0.3350  0.1700  0.2200"
        "  and  0.2850  0.1700  0.2200")


def test_split_positions_do_not_print_numerical_negative_zero():
    sc = aniso((0.3, 0.05, 0.02, 0, 0, 0), site=(0, 0.31, 0))
    sites = adp.split_positions(sc, CELL)
    line = listing.principal_row("SP1", (0.3, 0.05, 0.02), split_positions=sites)
    assert "-0.0000" not in line


def test_split_positions_in_xy_plane_choose_largest_component_positive():
    sc = aniso((0.28, 0.07, 0.02, 0, 0, -0.06))
    first, second = adp.split_positions(sc, CELL)
    assert first[0] > sc.site[0] > second[0]
    assert first[1] < sc.site[1] < second[1]


# --- the lines of the listing, as shelxl writes them ---

@pytest.mark.parametrize("got, expected", [
    (listing.principal_row("C9", (-0.001, -0.001, -0.001), npd=True),
     "  -0.0010  -0.0010  -0.0010   C9   ** NON POSITIVE DEFINITE **"),
    (listing.principal_row("O1", (0.0204, 0.0009, -0.001), npd=True),
     "   0.0204   0.0009  -0.0010   O1   ** NON POSITIVE DEFINITE **"),
    (listing.principal_row("O2B^b", (-0.001, -0.001, -0.001), npd=True),
     "  -0.0010  -0.0010  -0.0010   O2B^b   ** NON POSITIVE DEFINITE **"),
    (listing.principal_row("N1", (0.0611, 0.0189, 0.0088)), "   0.0611   0.0189   0.0088   N1  "),
    (listing.split_npd_summary(0, 1), " ** Warning:     0  atoms may be split and     1  atoms NPD **"),
    (listing.split_npd_summary(10, 0), " ** Warning:    10  atoms may be split and     0  atoms NPD **"),
    (listing.split_npd_summary(0, 0), "     0  atoms may be split and     0  atoms NPD"),
])
def test_listing_lines(got, expected):
    assert got == expected


@pytest.mark.parametrize("label, element, shown", [
    # the symbol of the element is written the usual way when the name begins with it (shelxl:
    # Cl1, Co2, Na2, Cl4 from cl4); a name that only looks like another element is left as it is
    ("CL1", "CL", "Cl1"), ("CL1", "Cl", "Cl1"), ("cl4", "Cl", "Cl4"), ("Cl3", "CL", "Cl3"),
    ("CO2", "CO", "Co2"), ("NA2", "NA", "Na2"), ("AU1", "AU", "Au1"),
    ("CL2", "C", "CL2"), ("NA1", "N", "NA1"), ("CO1", "C", "CO1"), ("AU1", "C", "AU1"),
    ("C5", "CL", "C5"), ("H12A", "H", "H12A"), ("C1", "C", "C1"), ("O1W", "O", "O1W")])
def test_atom_names_are_shown_as_shelxl_shows_them(label, element, shown):
    assert listing.atom_name(label, element) == shown
