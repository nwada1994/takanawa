"""Numerical resolution of nearly zero normal-equation columns."""

import dataclasses
import io
from fractions import Fraction

import numpy as np
import pytest
from cctbx.array_family import flex
from smtbx.refinement import least_squares

import placed_synth
from takanawa import refine
from takanawa.refine import _regularize_unidentifiable_columns
from takanawa import job
from takanawa.dev import compare
from takanawa.shelx import insfile


@pytest.mark.parametrize("scale", [1e-12, 1.0, 1e12])
def test_zero_column_gets_a_scale_invariant_machine_precision_floor(scale):
    matrix = flex.double([4 * scale, 0, 0, 2 * scale, 0, 1e-64 * scale])
    rhs = flex.double([scale, scale, 1e-39 * scale])
    assert _regularize_unidentifiable_columns(matrix, rhs) == (2,)
    diagonal = np.asarray(matrix.matrix_packed_u_diagonal())
    assert diagonal[2] / scale == pytest.approx(4 * 3 * np.finfo(float).eps)
    assert np.isfinite(np.sqrt(1 / diagonal)).all()
    assert np.linalg.solve(matrix.matrix_packed_u_as_symmetric().as_numpy_array(),
                           rhs) == pytest.approx([.25, .5, 0])


def test_a_column_that_is_small_by_its_units_is_kept():
    # EXTI at the wavelength of electrons (lambda^3): below the floor, but not a direction that cannot be told apart
    matrix = flex.double([4, 0, 0, 2, 0, 1e-20])
    rhs = flex.double([1, 1, 1e-21])
    assert _regularize_unidentifiable_columns(matrix, rhs, keep=(2,)) == ()
    assert list(matrix) == [4, 0, 0, 2, 0, 1e-20] and list(rhs) == [1, 1, 1e-21]
    # a column with no derivative at all is projected out all the same
    matrix = flex.double([4, 0, 0, 2, 0, 0])
    assert _regularize_unidentifiable_columns(matrix, flex.double([1, 1, 0]), keep=(2,)) == (2,)


def test_an_identifiable_normal_matrix_is_unchanged_exactly():
    matrix = flex.double([4, .2, .1, 2, .3, 1])
    rhs = flex.double([1, 2, 3])
    before = list(matrix)
    assert _regularize_unidentifiable_columns(matrix, rhs) == ()
    assert list(matrix) == before
    assert list(rhs) == [1, 2, 3]


@pytest.mark.parametrize("scale", [1e-12, 1.0, 1e12])
def test_projection_removes_cross_terms_but_preserves_the_identifiable_block(scale):
    floor = 4 * 3 * np.finfo(float).eps
    matrix = flex.double([value * scale for value in
                          [4, 1e-18, 1e-8, floor / 2, -2e-18, 2 * floor]])
    rhs = flex.double([value * scale for value in [1, 1e-39, floor]])
    assert _regularize_unidentifiable_columns(matrix, rhs) == (1,)
    normal = matrix.matrix_packed_u_as_symmetric().as_numpy_array()
    assert normal[1, 1] == pytest.approx(floor * scale)
    assert normal[0, 1] == normal[1, 2] == 0
    assert normal[2, 2] == 2 * floor * scale
    retained = np.array([[4, 1e-8], [1e-8, 2 * floor]])
    expected = np.linalg.solve(retained, [1, floor])
    solution = np.linalg.solve(normal, rhs)
    assert solution[[0, 2]] == pytest.approx(expected)
    assert solution[1] == 0


@pytest.mark.parametrize("origin", [0, Fraction(1, 4), Fraction(1, 6)])
@pytest.mark.parametrize("m,n,expected_parameters", [(16, 0, 10), (16, 2, 10),
                                                   (9, 0, 16), (9, 2, 16)])
def test_placed_hydrogen_on_a_mirror_has_finite_steps_and_covariance(
        tmp_path, origin, m, n, expected_parameters):
    ins, hkl = placed_synth.mirror_case(m, n, origin)
    (tmp_path / "x.ins").write_text(ins)
    (tmp_path / "x.hkl").write_text(hkl)
    result = job.refine_files(tmp_path / "x.ins")
    refinement = result.refinement
    assert result.final.n_parameters == expected_parameters
    assert all(np.isfinite(cycle.max_displacement) and cycle.max_displacement < 1
               for cycle in result.cycles)
    su = compare.takanawa_su(refinement)
    assert all(np.isfinite(list(values.values())).all() for values in su.values())
    refinement.ls.build_up()
    normal = refinement.ls.normal_matrix_packed_u().matrix_packed_u_as_symmetric()
    rhs = np.array(refinement.ls.opposite_of_gradient())
    factor = refinement.ls.sum_w_yo_sq()
    covariance = refinement.ls.covariance_matrix(normalised_by_goof=False)
    inverse = np.linalg.inv(normal.as_numpy_array()) / factor
    assert np.asarray(covariance.matrix_packed_u_as_symmetric().as_numpy_array()) == pytest.approx(
        inverse, rel=1e-8, abs=1e-12)
    assert np.array(refinement.ls.step()) == pytest.approx(
        np.linalg.solve(normal.as_numpy_array(), rhs), rel=1e-8, abs=1e-12)
    atoms = insfile.read((tmp_path / "x.res").read_text()).atoms
    assert all(np.isfinite([coordinate.written for coordinate in atom.site]).all()
               for atom in atoms)


def test_an_ordinary_refinement_is_identical_without_regularization(tmp_path, monkeypatch):
    from test_build import RES
    from test_job import write_hkl
    from takanawa.shelx import build

    text = RES.replace("WGHT 0.05 1.2", "WGHT 0")
    write_hkl(build.build(text), tmp_path / "x.hkl")
    text = text.replace("O1 4 0.2 0.3 0.575", "O1 4 0.203 0.302 0.572")
    (tmp_path / "x.ins").write_text(text)
    stable = job.refine_files(tmp_path / "x.ins", n_cycles=3)
    stable_su = compare.takanawa_su(stable.refinement)
    assert stable.refinement.ls.regularized_columns == ()
    # Change only regularization, keeping the same BLAS-3 accumulation. The
    # independent BLAS-2 reference is covered in test_blas3_product.py.
    monkeypatch.setattr(refine, "_regularize_unidentifiable_columns", lambda packed, rhs, keep=(), fixed=(): ())
    original = job.refine_files(tmp_path / "x.ins", n_cycles=3)
    assert stable.final == original.final
    for before, after in zip(stable.cycles, original.cycles):
        assert before.stats == after.stats
        assert before.max_displacement == after.max_displacement
        assert before.max_shift_over_su == after.max_shift_over_su
    assert compare.takanawa_su(original.refinement) == stable_su
    assert list(stable.refinement.model.xray_structure.sites_frac()) == list(
        original.refinement.model.xray_structure.sites_frac())


def assert_matches(actual, expected):
    """Equal up to rounding: the product and smtbx's engine round differently."""
    if dataclasses.is_dataclass(expected):
        for field in dataclasses.fields(expected):
            assert_matches(getattr(actual, field.name), getattr(expected, field.name))
    elif isinstance(expected, dict):
        assert actual.keys() == expected.keys()
        for key in expected:
            assert_matches(actual[key], expected[key])
    elif isinstance(expected, (list, tuple)):
        assert len(actual) == len(expected)
        for a, e in zip(actual, expected):
            assert_matches(a, e)
    elif isinstance(expected, float):
        assert actual == pytest.approx(expected, rel=1e-9, abs=1e-15)
    else:
        assert actual == expected


def test_an_ordinary_refinement_matches_the_unmodified_engine(tmp_path, monkeypatch):
    monkeypatch.setenv("TAKANAWA_DOUBLE", "1")      # the double route against the unmodified engine to 1e-9 (single.py)
    from test_build import RES
    from test_job import write_hkl
    from takanawa.shelx import build

    text = RES.replace("WGHT 0.05 1.2", "WGHT 0")
    write_hkl(build.build(text), tmp_path / "x.hkl")
    text = text.replace("O1 4 0.2 0.3 0.575", "O1 4 0.203 0.302 0.572")
    (tmp_path / "x.ins").write_text(text)
    stable = job.refine_files(tmp_path / "x.ins", n_cycles=3)
    stable_su = compare.takanawa_su(stable.refinement)
    assert stable.refinement.ls.regularized_columns == ()
    monkeypatch.setattr(refine, "_stable_least_squares", least_squares.crystallographic_ls)
    original = job.refine_files(tmp_path / "x.ins", n_cycles=3)
    assert all(cycle.display_rows == () for cycle in original.cycles)
    assert_matches(stable.final, original.final)
    for before, after in zip(stable.cycles, original.cycles):
        assert_matches(before.stats, after.stats)
        assert_matches(before.max_displacement, after.max_displacement)
        assert_matches(before.max_shift_over_su, after.max_shift_over_su)
    assert_matches(compare.takanawa_su(original.refinement), stable_su)
    assert_matches([tuple(site) for site in original.refinement.model.xray_structure.sites_frac()],
                   [tuple(site) for site in stable.refinement.model.xray_structure.sites_frac()])
    assert job.run(str(tmp_path / "x"), threads=1, stream=io.StringIO()) == 0
