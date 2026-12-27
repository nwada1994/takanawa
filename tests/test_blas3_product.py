"""Product normal equations against smtbx's independent BLAS-2 reference."""

from pathlib import Path

import numpy as np
import pytest
from cctbx import xray
from cctbx.array_family import flex
from libtbx import object_oriented_patterns as oop
from scitbx.lstbx import normal_eqns
from smtbx.refinement import least_squares

from takanawa import blas, native_rows, origin, reflections, restraints
from takanawa.dev import cifref, shelxl
from takanawa.refine import Refinement, _regularize_unidentifiable_columns
from takanawa.shelx import build


# What the product is compared with smtbx's BLAS-2 equations to: the double route to 1e-12, and the rows and the product in
# single precision of single.py (float32: up to 3e-7 of the largest element in these inputs) to 3e-6 for the matrix and the
# right-hand side, and 1e-5 for the step and the covariance matrix that the damped matrix (condition numbers of a few
# thousand) makes of it (up to 2e-7).
TOLERANCES = {"double": {"matrix": 1e-12, "scale": 1e-14, "solution": 1e-12, "single": False},
              "single": {"matrix": 3e-6, "scale": 1e-6, "solution": 1e-5, "single": True}}


@pytest.fixture(autouse=True, params=["double", "single"])
def precision(request, monkeypatch):
    """The route of the product: double (TAKANAWA_DOUBLE=1) or single precision, as takanawa is."""
    if request.param == "double":
        monkeypatch.setenv("TAKANAWA_DOUBLE", "1")
    else:
        if native_rows.LIB is None or blas.ssyrk() is None:
            pytest.skip("the C++ kernel or the BLAS's ssyrk is not there: takanawa has no single-precision route")
        monkeypatch.delenv("TAKANAWA_DOUBLE", raising=False)
    return TOLERANCES[request.param]


class Reference(least_squares.crystallographic_ls_class(
        normal_eqns.non_linear_ls_with_separable_scale_factor_BLAS_2)):
    """smtbx's BLAS-2 normal equations of the data, the restraints manager and the distance restraints.  The rows that
    fix the origin of a polar space group are the product's (origin.py: since step R-4 they are made from the diagonal
    of the matrix, which smtbx's row is not), put in after the distance restraints as the product does; they are tested
    in tests/unit/test_origin_rows.py.  So the comparison is that of the product of the data and of the restraints."""
    origin_fixing_restraints_type = oop.null()

    def build_up(self, objective_only=False):
        super().build_up(objective_only=objective_only)
        native = getattr(self, "distance_restraints", ())
        if native:
            rows = restraints.evaluate_distances(native, self.xray_structure, self.reparametrisation)
            diff = self.observations.fo_sq.data() - self.scale_factor()*self.fc_sq.data()
            self.data_Q = flex.sum(self.weights*diff*diff)
            rows.add_to(self.normal_matrix_packed_u(), self.opposite_of_gradient(),
                        self.data_Q/self.observations.fo_sq.size()/self.sum_w_yo_sq())
            self.n_restraints = rows.reported_count
        if not objective_only:
            origin.OriginRows(self.xray_structure.space_group(), self.xray_structure).add_to(
                self.step_equations(), self.reparametrisation.jacobian_transpose_matching_grad_fc(),
                self.reparametrisation.asu_scatterer_parameters)
            self.regularized_columns = _regularize_unidentifiable_columns(
                self.normal_matrix_packed_u(), self.opposite_of_gradient())


    def covariance_matrix(self, *args, **kwargs):
        if not getattr(self, "distance_restraints", ()):
            return super().covariance_matrix(*args, **kwargs)
        return super().covariance_matrix(normalised_by_goof=False) * (
            self.data_Q/(self.observations.fo_sq.size()-self.n_parameters))


def load(cod, riding_u, weighting_b, count=None, npd=False, restrained=False,
         zero_column=False):
    deposit = cifref.read_deposit(Path(__file__).parent / "data/cod" / (cod + ".cif"))
    text = shelxl.edited(deposit.res_text, drop={"ACTA", "EXTI", "TWIN", "BASF"})
    if restrained:
        from takanawa.shelx import insfile
        atoms = insfile.read(text).atoms
        text = text.replace("HKLF ", "DFIX 1.5 0.02 %s %s\nHKLF " % (
            atoms[0].label, atoms[1].label))
    model = build.build(text, disp_defaults=deposit.reference.dispersion)
    raw = reflections.read_hklf4(deposit.hkl_text, build.crystal_symmetry(model.ins))
    fo, _ = reflections.prepare(raw, model.wavelength, reflections.options_for(model))
    if count is not None:
        fo = fo.select(flex.size_t([i % fo.size() for i in range(count)]))
    # Avoid near-zero right-hand sides of deposited converged structures.
    fo = fo.customized_copy(data=fo.data() * flex.double(
        1.1 + 0.2 * np.sin(np.arange(fo.size()))))
    if npd:
        sc = model.xray_structure.scatterers()[0]
        sc.u_star = tuple(-abs(u) for u in sc.u_star)
    if zero_column:
        model.xray_structure.scatterers()[0].occupancy = 0
    # damping in DAMP's units: the diagonal is multiplied by 1 + 3/1000 (as before this unit change)
    return Refinement(model, fo, damping=3, limse=0.05,
                      riding_u=riding_u, weighting_b=weighting_b,
                      may_parallelise=False)


def array(a):
    return a.as_numpy_array()


def assert_relative(a, b, tolerance, size=1):
    a, b = array(a), array(b)
    assert np.max(np.abs(a - b), initial=0) <= tolerance * np.max(np.abs(b), initial=size)


@pytest.mark.parametrize("cod", ["2022948", "2243994", "2023249"])
@pytest.mark.parametrize("riding_u", ["shelxl", "smtbx"])
@pytest.mark.parametrize("weighting_b", ["smtbx", "fo-scale"])
def test_product_matches_blas2(precision, cod, riding_u, weighting_b):
    compare(precision, cod, riding_u, weighting_b)


@pytest.mark.parametrize("count", [100, 2047, 2048, 2049, 4095, 4096, 4097])
def test_block_boundaries(precision, count):
    compare(precision, "2243994", "shelxl", "smtbx", count=count)


def test_negative_adps(precision):
    compare(precision, "2022948", "shelxl", "smtbx", npd=True)


def test_restraint_manager_contribution(precision):
    compare(precision, "2022948", "shelxl", "smtbx", restrained=True)


def test_unidentifiable_columns(precision):
    compare(precision, "2022811", "shelxl", "smtbx", zero_column=True)


def test_refuses_a_nonempty_f_mask():
    refinement = load("2022948", "shelxl", "smtbx")
    refinement.ls.f_mask = refinement.fo_sq.array(
        data=flex.complex_double(refinement.fo_sq.size(), 1))
    with pytest.raises(NotImplementedError, match="f_mask"):
        refinement.ls.build_up()


def test_applies_extinction_correction_and_accepts_the_dummy():
    refinement = load("2022948", "shelxl", "smtbx")
    refinement.reparametrisation.extinction = xray.dummy_extinction_correction()
    refinement.ls.build_up()
    plain = refinement.ls.fc_sq.data().deep_copy()
    ext = xray.shelx_extinction_correction(
        refinement.model.xray_structure.unit_cell(), refinement.model.wavelength, .01)
    refinement.reparametrisation.extinction = ext
    refinement.ls.build_up()
    corrected = refinement.ls.fc_sq.data()
    for h, before, after in zip(refinement.fo_sq.indices(), plain, corrected):
        assert after == pytest.approx(before * ext.compute(h, before, False)[0])
    assert any(after < before for before, after in zip(plain, corrected))


def test_refuses_hklf5_twin_fractions():
    # General merohedral laws are supported; HKLF 5 batch fractions remain unsupported.
    refinement = load("2022948", "shelxl", "smtbx")
    fo_sq = refinement.fo_sq
    observations = fo_sq.as_xray_observations(
        scale_indices=flex.int(fo_sq.size(), 1),
        twin_fractions=(xray.twin_fraction(.4, True),))
    refinement.ls.observations = observations
    with pytest.raises(NotImplementedError, match="twin"):
        refinement.ls.build_up()


def compare(tolerances, cod, riding_u, weighting_b, **kwargs):
    product = load(cod, riding_u, weighting_b, **kwargs)
    reference = load(cod, riding_u, weighting_b, **kwargs)
    reference.ls = Reference(reference.fo_sq.as_xray_observations(),
        reference.reparametrisation, restraints_manager=reference.model.restraints_manager,
        weighting_scheme=least_squares.mainstream_shelx_weighting(reference.a, reference.b),
        initial_scale_factor=reference.scale,       # (the first build weighs with the scale factor that the product's does: osf^2 of the input)
        may_parallelise=False)
    reference.ls.distance_restraints = reference.model.distance_restraints
    for r in (product, reference):
        r._set_weighting()
        r.ls.build_up()
    a, b = product.ls, reference.ls
    assert a.built_single is tolerances["single"]       # the product ran in the precision that the tolerances are for
    matrix = a.normal_matrix_packed_u()
    if a.card_matrix is not None:           # (TAKANAWA_GPU=always: the matrix stayed on the card, and the host has its diagonal only)
        packed = np.empty(len(matrix))
        a.card_matrix.read(packed)
        matrix = flex.double(packed)
    assert_relative(matrix, b.normal_matrix_packed_u(), tolerances["matrix"])
    # The right-hand side is the small difference of two large vectors, k sum w Fo^2 dFc^2 and k^2 sum w Fc^2 dFc^2.  The
    # rows of the C++ kernel and of smtbx differ by their rounding (both are 1e-14 to 1e-13 from the values in 50-digit
    # arithmetic, docs/findings/native-kernel.md), so the difference is measured against the size of those vectors.
    size = a.scale_factor() * np.max(np.abs(a.scale_cross[0])) / a.sum_w_yo_sq()
    assert_relative(a.opposite_of_gradient(), b.opposite_of_gradient(), tolerances["matrix"], size=size)
    assert a.regularized_columns == b.regularized_columns
    assert a.n_restraints == b.n_restraints
    if kwargs.get("restrained"):
        assert a.n_restraints > 0
    if kwargs.get("zero_column"):
        assert a.regularized_columns
    assert a.scale_factor() == pytest.approx(b.scale_factor(), rel=tolerances["scale"])
    shifts, covariances = [], []
    for r in (product, reference):
        ls = r.ls
        packed = ls.normal_matrix_packed_u()
        diagonal = packed.matrix_packed_u_diagonal()
        packed.matrix_packed_u_diagonal_add_in_place(r.damping / 1000 * diagonal)
        ls.solve()
        cov = ls.covariance_matrix()
        shift = ls.step().deep_copy()
        ratio = flex.max(flex.abs(shift) / flex.sqrt(cov.matrix_packed_u_diagonal()))
        assert ratio > r.limse  # Exercise the actual shift limit, not just its setting.
        shift *= r.limse / ratio
        shifts.append(shift)
        covariances.append(cov)
    assert_relative(shifts[0], shifts[1], tolerances["solution"])
    assert_relative(covariances[0], covariances[1], tolerances["solution"])
