"""Every path of the rows on the C++ kernel against smtbx's pass and the rows of normal_eqns: the Debye-Waller correction,
EXTI, SWAT, the twins of an inversion and of a general law, HKLF 5 (with EXTI and with groups of dropped groups), ABIN, and
the combinations that are accepted.  The inputs are those of test_fork_blocks.py (ABIN with HKLF 5 data: those of test_abin_factors.py)."""

import sys
from pathlib import Path

import numpy as np
import pytest
from cctbx.array_family import flex
from test_abin_factors import hklf5_synthetic
from test_fork_blocks import PATHS, _model_of, refinement_of, hklf5_structure      # noqa: F401 (a fixture)

from takanawa import job, native_rows, single
from takanawa.twin import integer_components

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "shelxl"))
import twin_inputs as ti        # noqa: E402

pytestmark = pytest.mark.skipif(native_rows.LIB is None, reason="the C++ kernel is not built")


@pytest.fixture(params=["double", "single"])
def tolerance(request, monkeypatch):
    """The route of the kernel in double (against smtbx to 2e-11), and in single precision (single.py: the rows and the
    product in float, to 1e-5 of the largest value)."""
    if request.param == "double":
        monkeypatch.setenv("TAKANAWA_DOUBLE", "1")
    else:
        monkeypatch.delenv("TAKANAWA_DOUBLE", raising=False)
    return 2e-11 if request.param == "double" else 1e-5


def state(r, native, objective_only=False):
    """What a build leaves on the least-squares object, from a fresh object of the same structure."""
    r._setup()
    if not native:
        r.ls.native = None
    assert native_rows.usable(r.ls) == native
    r._set_weighting()
    r.ls.build_up(objective_only=objective_only)
    ls = r.ls
    out = {"Fc^2": np.array(ls.fc_sq.data()), "weights": np.array(ls.weights), "scale": np.array([ls.scale_factor()]),
           "sum w Fo^4": np.array([ls.sum_w_yo_sq()]), "objective": np.array([ls.objective()]),
           "data_Q": np.array([ls.data_Q])}
    if ls.extinction_multipliers is not None:
        out["m"] = np.array(ls.extinction_multipliers)
    if ls.swat_state is not None:
        out.update(zip(("A", "dA/dg", "dA/dU", "|F|^2"), map(np.array, ls.swat_state)))
    if not objective_only:
        out["matrix"] = np.array(ls.normal_matrix_packed_u())
        out["cross"] = np.array(ls.scale_cross[0])
        out["yc2"] = np.array([ls.scale_cross[1]])
        out["rhs"] = np.array(ls.opposite_of_gradient())
    return out


def assert_same(r, tolerance=2e-11):
    """The normal equations are those of the other route to `tolerance`; what is not built in the normal equations (the
    objective only) is double always."""
    for objective_only in (False, True):
        expected, mine = state(r, False, objective_only), state(r, True, objective_only)
        assert expected.keys() == mine.keys()
        for name, value in expected.items():
            size = np.max(np.abs(value))
            if name == "rhs":       # the difference of two large vectors (test_blas3_product.py)
                size = max(size, mine["scale"][0] * np.max(np.abs(mine["cross"])) / mine["sum w Fo^4"][0])
            assert np.max(np.abs(mine[name] - value)) <= (2e-11 if objective_only else tolerance) * size, name


def with_abin(cod_id):
    """ABIN with a centre of symmetry: a partial structure factor made up from the indices."""
    r = refinement_of(cod_id)
    rng = np.random.default_rng(5)
    r.abin_f = rng.normal(size=(r.fo_sq.size(), 2)) @ np.array([3.0, 3.0j])
    return r


@pytest.mark.parametrize("name", sorted(PATHS))
def test_the_path_is_that_of_smtbx(name, tolerance):
    cod_id, arguments, setup = PATHS[name]
    assert_same(refinement_of(cod_id, setup, **arguments(_model_of(cod_id))), tolerance)


def test_abin_is_that_of_smtbx(tolerance):
    assert_same(with_abin("2243923"), tolerance)


def test_abin_with_extinction_is_that_of_smtbx(tolerance):
    cod_id, arguments, setup = PATHS["exti"]
    r = refinement_of(cod_id, setup, **arguments(_model_of(cod_id)))
    r.abin_f = with_abin(cod_id).abin_f
    assert_same(r, tolerance)


@pytest.mark.parametrize("cod_id", ["2023298", "2023092", "2023478"])
def test_hklf5_is_that_of_smtbx(hklf5_structure, cod_id, tolerance):      # noqa: F811
    assert_same(hklf5_structure[cod_id], tolerance)


def test_swat_with_the_spacing_limit_is_that_of_the_other_route(tolerance):
    cod_id, arguments, setup = PATHS["swat"]
    r = refinement_of(cod_id, setup, **arguments(_model_of(cod_id)))
    r.swat.clamp = True
    assert_same(r, tolerance)


def test_a_mask_of_another_program_is_left_to_smtbx():
    r = refinement_of("2243923")
    r.ls.f_mask = r.fo_sq.array(data=flex.complex_double(r.fo_sq.size(), 1))
    assert not native_rows.usable(r.ls)




def single_against_double(r, monkeypatch):
    """The normal equations of `r` made by the kernel in double and in single precision (the second is not smtbx's or any other
    route's, so it is compared with the first), each part to 1e-5 of the largest value of the double route's; the single route must
    not have fallen back to double."""
    found = {}
    for mode in ("double", "single"):
        monkeypatch.setenv("TAKANAWA_DOUBLE", "1") if mode == "double" else monkeypatch.delenv("TAKANAWA_DOUBLE", raising=False)
        found[mode] = state(r, True)
        assert r.ls.built_single is (mode == "single")
    assert found["double"].keys() == found["single"].keys()
    for name, value in found["double"].items():
        size = np.max(np.abs(value))
        if name == "rhs":
            size = max(size, found["double"]["scale"][0] * np.max(np.abs(found["double"]["cross"])) / found["double"]["sum w Fo^4"][0])
        elif name in ("objective", "data_Q"):       # a sum of squares of residuals that are float noise where the data fit
            size = found["double"]["sum w Fo^4"][0] / (1 if name == "data_Q" else found["double"]["sum w Fo^4"][0])
        assert np.max(np.abs(found["single"][name] - value)) <= 1e-5 * size, name
    assert np.any(found["single"]["matrix"] != found["double"]["matrix"])
    return found


@pytest.mark.parametrize("extra", [("ABIN", "BASF 0.3"), ("ABIN", "BASF 0.3", "EXTI 0.01")])
def test_abin_with_hklf5_in_single_precision_is_that_of_double(tmp_path, monkeypatch, extra):
    """No other route makes the normal equations of ABIN with HKLF 5 data (the rows of normal_eqns refuse them: A + iB of the
    index of each line is the C++ kernel's), so the kernel in double is what the single-precision route is compared with, to
    the tolerance of the single route against smtbx's (1e-5 of the largest).  Fc^2 of the double route is held to the
    formula by test_abin_factors.py, and the whole refinement to shelxl by tests/shelxl/test_abin_hklf5.py."""
    monkeypatch.setenv("TAKANAWA_DOUBLE", "1")
    hklf5_synthetic(tmp_path, ls=0, extra=extra)
    r = job.refine_files(tmp_path / "t.ins", tmp_path / "t.hkl", tmp_path / "t.res", strict=True).refinement
    single_against_double(r, monkeypatch)
    assert r.abin is not None and r.hklf5 is not None and r.ls.abin_f is not None


# a general twin of three components in a lattice with a centring (docs/findings/twin.md, 0.4.0, the first component that vanishes):
# `Hall: B 2yb`, the law of COD 2108645, the data with the measurements whose own index the centring extinguishes (21 % of them here)
ABSENT_FIRST = ("Hall: B 2yb", (0, 0, 1, 0, 1, 0, -1, 0, -1), 3, 401, [0.4, 0.25, 0.35])


@pytest.mark.parametrize("extra", [(), ("EXTI 0.01",)], ids=["plain", "exti"])
def test_a_general_twin_with_a_first_component_that_vanishes_in_single_precision_is_that_of_double(tmp_path, monkeypatch, extra):
    """The lines of the kernel have F = 0 for the first component of a measurement whose own index is extinct and for the components
    that the centring extinguishes (native_rows.Lines.absent), the form factors of the measured index and the phases of the component's
    index; the rows and the product in float are those of the double route to 1e-5 of the largest value (the other routes do not make
    these lines).  The whole refinement is held to shelxl by tests/shelxl/test_general_twin.py."""
    symbol, law, n, seed, fractions = ABSENT_FIRST
    monkeypatch.setenv("TAKANAWA_DOUBLE", "1")
    ins, hkl, _ = ti.make(symbol, seed, law, n, fractions=fractions, cycles=1, absent=True, extra=extra)
    (tmp_path / "t.ins").write_text(ins)
    (tmp_path / "t.hkl").write_text(hkl)
    r = job.refine_files(tmp_path / "t.ins", tmp_path / "t.hkl", tmp_path / "t.res", strict=True).refinement
    lines = native_rows.Lines(r.ls)
    first = lines.offsets[:-1]
    assert lines.absent is not None and lines.absent.sum() > 0
    own_absent = r.ls.observations.fo_sq.sys_absent_flags().data().count(True)
    assert own_absent > 0 and len(r.twin_components) == 2        # (measurements whose own index is extinct are in the data)
    found = single_against_double(r, monkeypatch)
    # (the BASF columns are real ones: no component is the symmetry's image of another)
    assert np.max(np.abs(found["double"]["matrix"])) > 0


def test_a_general_twin_with_a_first_component_that_vanishes_refines_to_the_same_structure_in_single_precision_and_in_double(tmp_path, monkeypatch):
    """Five cycles of the twin above in both routes (the single one makes the matrices in float, the su in double): the coordinates
    and the three BASF agree to 1e-5 of a cell edge and 1e-4, a thousandth of what the data determine them to."""
    symbol, law, n, seed, fractions = ABSENT_FIRST
    ins, hkl, _ = ti.make(symbol, seed, law, n, fractions=fractions, cycles=5, absent=True)
    (tmp_path / "t.ins").write_text(ins)
    (tmp_path / "t.hkl").write_text(hkl)
    found = {}
    for mode in ("double", "single"):
        monkeypatch.setenv("TAKANAWA_DOUBLE", "1") if mode == "double" else monkeypatch.delenv("TAKANAWA_DOUBLE", raising=False)
        r = job.refine_files(tmp_path / "t.ins", tmp_path / "t.hkl", tmp_path / ("%s.res" % mode), strict=True).refinement
        assert r.single.on is (mode == "single") and r.cycles
        found[mode] = (np.array(r.model.xray_structure.sites_frac()), np.array([c.value for c in r.twin_components]))
    assert np.max(np.abs(found["single"][0] - found["double"][0])) < 1e-5
    assert np.max(np.abs(found["single"][1] - found["double"][1])) < 1e-4
    assert np.max(np.abs(found["double"][1] - np.array(fractions[1:]))) < 0.1       # (the BASF are those of the data: a refinement)


def test_components_that_symmetry_makes_equal_have_a_basf_column_that_the_float_rows_make_of_noise(monkeypatch):
    """The 3-fold axis of 2243923 (R-3) as the law: the components have the same intensities, the BASF columns of the rows are 0 in
    double and float noise in single precision.  The policy refuses such a twin (BASF cannot be determined); what the single route does
    is what it does with any column of noise: it stops (`single.LostColumn`, which Refinement.cycle takes as the sign to make the cycle
    again in double) and does not build a matrix from it.  In double the rows are smtbx's."""
    law = [0, 1, 0, -1, -1, 0, 0, 0, 1]
    arguments = {"twin_components": integer_components(law, 3, [0.2, 0.3])}
    monkeypatch.setenv("TAKANAWA_DOUBLE", "1")
    assert_same(refinement_of("2243923", None, **arguments))
    monkeypatch.delenv("TAKANAWA_DOUBLE")
    with pytest.raises(single.LostColumn):
        refinement_of("2243923", None, **arguments)
