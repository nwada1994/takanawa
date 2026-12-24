"""Complex contribution replacement and all intensity columns (spec D-54)."""

import numpy as np
import pytest
from cctbx import crystal, miller, xray
from cctbx.array_family import flex
from smtbx.structure_factors import direct

from takanawa import dwcut
from takanawa.normal_eqns import corrected_observable_grad


def structure(group="P 1", aniso=False, special=False):
    cell = ((10, 10, 10, 90, 90, 90) if group == "F m -3 m" else
            (10, 10, 12, 90, 90, 120) if group == "P 3" else
            (10, 10, 12, 90, 90, 90) if group == "P 4" else
            (10, 11, 12, 90, 90, 90))
    symmetry = crystal.symmetry(cell, space_group_symbol=group)
    xs = xray.structure(crystal_symmetry=symmetry)
    for i, site in enumerate([(0, .31, 0) if special else (.21, .31, .11),
                              (.12, .27, .38)]):
        sc = xray.scatterer(label="C%d" % i, site=site, occupancy=.7,
                            u=.03, scattering_type="C", fp=.2, fdp=.3)
        xs.add_scatterer(sc)
    if aniso:
        xs.convert_to_anisotropic()
    for sc in xs.scatterers():
        sc.flags.set_grad_site(True)
        sc.flags.set_grad_u_iso(not aniso)
        sc.flags.set_grad_u_aniso(aniso)
        sc.flags.set_grad_occupancy(True)
        sc.flags.set_use_fp_fdp(True)
    xs.scattering_type_registry(table="it1992")
    return xs


@pytest.mark.parametrize("group", ["P 1", "P -1", "P 21 21 21", "C 2", "P 4", "P 3", "F m -3 m"])
@pytest.mark.parametrize("aniso", [False, True])
def test_uncut_atom_and_derivatives_match_smtbx(group, aniso):
    xs = structure(group, aniso)
    xs = xs.select(flex.size_t([0]))
    sc = xs.scatterers()[0]
    u = tuple(sc.u_star) if aniso else sc.u_iso
    correction = dwcut.Correction(xs, {0: u})
    indices = flex.miller_index([(2, 2, 4), (-2, 4, 2), (0, 0, 2)])
    total, gradients = correction.atom(0, indices, u, True, True)
    native = direct.f_calc_modulus_squared(xs)
    for row, h in enumerate(indices):
        native.linearise(h)
        assert total[row] == pytest.approx(native.f_calc, rel=2e-13, abs=1e-12)
        for key, sl in correction.slices[0].items():
            np.testing.assert_allclose(gradients[key][row],
                                       native.grad_f_calc.as_numpy_array()[sl],
                                       rtol=2e-13, atol=2e-11)


def values_and_gradients(xs, correction, indices):
    delta, columns = correction.differences(indices, True)
    native = direct.f_calc_modulus_squared(xs)
    values, gradients = [], []
    for row, h in enumerate(indices):
        native.linearise(h)
        values.append(abs(native.f_calc + delta[row]) ** 2)
        gradients.append(corrected_observable_grad(native, delta, columns, row))
    return np.array(values), np.array(gradients)


@pytest.mark.parametrize("group,special", [("P 1", False), ("P -1", False), ("P 2", True)])
@pytest.mark.parametrize("aniso", [False, True])
def test_every_intensity_column_matches_central_difference(group, special, aniso):
    xs = structure(group, aniso, special)
    sc = xs.scatterers()[0]
    # Include exponents 1 +/- 1e-4: the finite difference stays on each side.
    boundary = -1 / (2 * np.pi ** 2 * xs.unit_cell().d_star_sq((1, 0, 0)))
    if aniso:
        sc.u_star = (boundary / 100, .03 / 121, .02 / 144, 0, .001, 0)
    else:
        sc.u_iso = boundary
    safe, held = dwcut.safe_structure(xs, .4)
    correction = dwcut.Correction(safe, held)
    # Move just below and above the boundary; the cusp itself has no derivative.
    for factor in [1 - 1e-4, 1 + 1e-4]:
        if aniso:
            correction.held[0] = tuple(v * factor for v in held[0])
        else:
            correction.held[0] = held[0] * factor
        indices = flex.miller_index([(1, 0, 0), (1, 1, 0), (2, -1, 3), (0, 0, 1)])
        _, analytic = values_and_gradients(safe, correction, indices)
        for i, atom in enumerate(correction.slices):
            scatterer = safe.scatterers()[i]
            for key, sl in atom.items():
                attr = {"site": "site", "star": "u_star", "iso": "u_iso", "occ": "occupancy"}[key]
                before = getattr(scatterer, attr)
                for offset, column in enumerate(range(sl.start, sl.stop)):
                    step = 1e-6
                    def put(sign):
                        if isinstance(before, tuple):
                            changed = list(before)
                            changed[offset] += sign * step
                            setattr(scatterer, attr, tuple(changed))
                        else:
                            setattr(scatterer, attr, before + sign * step)
                    put(1)
                    plus, _ = values_and_gradients(safe, correction, indices)
                    put(-1)
                    minus, _ = values_and_gradients(safe, correction, indices)
                    setattr(scatterer, attr, before)
                    numeric = (plus - minus) / (2 * step)
                    scale = max(np.max(np.abs(numeric)), 1)
                    assert np.max(np.abs(analytic[:, column] - numeric)) / scale < 1e-7


def test_normal_structure_does_not_enter_the_replacement(monkeypatch):
    xs = structure()
    ms = miller.set(xs.crystal_symmetry(), flex.miller_index([(1, 2, 3)]), True)
    expected = ms.structure_factors_from_scatterers(xs, algorithm="direct").f_calc()
    def forbidden(*args, **kwargs):
        pytest.fail("ordinary structure entered the replacement")
    monkeypatch.setattr(dwcut, "Correction", forbidden)
    actual = dwcut.structure_factors(ms, xs)        # the C++ kernel where it is built, cctbx's direct sum otherwise
    assert abs(actual.data()[0] - expected.data()[0]) < 1e-12 * abs(expected.data()[0])


def test_shared_reflection_data_keeps_per_atom_anomalous_terms_and_refreshes():
    xs = structure()
    xs.scatterers()[0].u_iso = -.3
    xs.scatterers()[1].u_iso = -.2
    xs.scatterers()[1].fp, xs.scatterers()[1].fdp = .7, .9
    safe, held = dwcut.safe_structure(xs, .4)
    correction = dwcut.Correction(safe, held)
    for indices in ([(1, 2, 3), (9, 8, 7)], [(2, 4, 6), (3, 2, 1)]):
        indices = flex.miller_index(indices)
        safe.scatterers()[0].fp += .4
        actual, columns = correction.differences(indices, True)
        expected = np.zeros(len(indices), dtype=complex)
        for i, u in held.items():
            new, gn = correction.atom(i, indices, u, True, True)
            old, go = correction.atom(i, indices, safe.scatterers()[i].u_iso, False, True)
            expected += new - old
            for key, sl in correction.slices[i].items():
                for offset, column in enumerate(range(sl.start, sl.stop)):
                    np.testing.assert_array_equal(columns[column], gn[key][:, offset] - go[key][:, offset])
        np.testing.assert_array_equal(actual, expected)


def refinement():
    from takanawa.refine import Refinement
    from takanawa.shelx import build
    model = build.build("""TITL cut
CELL 0.71073 10 11 12 90 90 90
LATT -1
SFAC C
DISP C 0 0.2 0.3
UNIT 2
L.S. 0
WGHT 0.1 0.03
FVAR 0.9 0.7
C1 1 .21 .31 .11 21 -.3
C2 1 .12 .27 .38 11 .03
HKLF 4
END
""")
    ms = miller.set(model.xray_structure.crystal_symmetry(),
                    flex.miller_index([(1, 0, 0), (1, 1, 0), (2, -1, 3),
                                       (0, 0, 1), (3, 2, -1), (10, 5, 8)]), True)
    fo = miller.array(ms, flex.double([20, 30, 25, 70, 12, 3]),
                     flex.double([2, 3, 2, 3, 1, 1])).set_observation_type_xray_intensity()
    return Refinement(model, fo, may_parallelise=False)


def test_objective_scale_weights_and_all_equations_use_the_corrected_fc(monkeypatch):
    monkeypatch.setenv("TAKANAWA_DOUBLE", "1")      # Fc^2 to 3e-14 (single.py's float rows give 1e-7)
    r = refinement()
    r.scale = None          # the first build finds its scale with the weights 1/sigma^2 (what an osf of 1.0 starts from)
    r._setup()
    r.ls.build_up()
    ls = r.ls
    xs = r.model.xray_structure
    correction = ls.dw_correction
    indices = r.fo_sq.indices()
    # Independently sum the clipped atom and the ordinary atom, rather than
    # relying on the mask path used by the production objective.
    total = np.zeros(len(indices), dtype=complex)
    for i, sc in enumerate(xs.scatterers()):
        u = correction.held.get(i, sc.u_iso)
        total += correction.atom(i, indices, u, True)[0]
    expected_fc2 = abs(total) ** 2
    np.testing.assert_allclose(ls.fc_sq.data(), expected_fc2, rtol=3e-14)
    fo = np.asarray(r.fo_sq.data())
    sig = np.asarray(r.fo_sq.sigmas())
    w0 = 1 / sig ** 2
    k0 = np.sum(w0 * fo * expected_fc2) / np.sum(w0 * expected_fc2 ** 2)
    p = (np.maximum(fo, 0) + 2 * k0 * expected_fc2) / 3
    weights = 1 / (sig ** 2 + (r.a * p) ** 2 + r.b * k0 * p)
    np.testing.assert_allclose(ls.weights, weights, rtol=3e-14)
    k = np.sum(weights * fo * expected_fc2) / np.sum(weights * expected_fc2 ** 2)
    assert ls.scale_factor() == pytest.approx(k, rel=3e-14)
    assert ls.objective_data_only == pytest.approx(
        np.sum(weights * (fo - k * expected_fc2) ** 2) / np.sum(weights * fo ** 2) / 2,
        rel=3e-14)
    # A selected atom's sof is a free variable; verify the constraint Jacobian
    # has been applied to the full corrected intensity derivatives.
    jac = r.reparametrisation.jacobian_transpose_matching_grad_fc()
    _, raw_design = values_and_gradients(xs, correction, indices)
    design = np.array([jac * flex.double(row) for row in raw_design])
    from takanawa.normal_eqns import data_normal_equations
    normal, rhs = data_normal_equations(ls)
    v = design.T @ (weights * expected_fc2)
    z = design.T @ (weights * (fo - k * expected_fc2))
    c = np.sum(weights * expected_fc2 ** 2)
    a = np.sum(weights * fo ** 2)
    expected_normal = (k ** 2 * (design.T @ (weights[:, None] * design)
                                 - np.outer(v, v) / c) + np.outer(z, z) / c) / a
    expected_rhs = k * z / a
    np.testing.assert_allclose(normal, expected_normal[np.triu_indices(jac.n_rows)],
                               rtol=2e-12, atol=2e-12)
    np.testing.assert_allclose(rhs, expected_rhs, rtol=2e-12, atol=2e-12)


def test_an_external_mask_is_still_refused_with_a_dw_correction():
    r = refinement()
    r.ls.f_mask = r.fo_sq.array(data=flex.complex_double(r.fo_sq.size(), 1))
    with pytest.raises(NotImplementedError, match="f_mask"):
        r.ls.build_up()


@pytest.mark.parametrize("aniso", [False, True])
def test_high_resolution_cut_survives_a_cycle_and_reevaluation(aniso):
    from cctbx import adptbx
    from takanawa import adp, reflections
    from takanawa.refine import Refinement
    from takanawa.shelx import build
    import probe

    model = build.build(probe.npd_high_resolution_ins_text(aniso))
    xs = model.xray_structure
    # Use the same sparse high-resolution reflections as the SHELXL control.
    fo = reflections.read_hklf4(probe.npd_high_resolution_hkl_text(), xs.crystal_symmetry())
    r = Refinement(model, fo, limse=1e-9, may_parallelise=False)
    assert fo.d_min() == pytest.approx(.1)
    assert r._calc_floor > adp.U_FLOOR

    def check_fc():
        r.evaluate()
        assert 0 in r._held
        assert r.ls.dw_correction is not None
        stored = r.stored_structure()
        assert min(adp.principal_values(xs.scatterers()[0], xs.unit_cell())) >= r._calc_floor - 1e-14
        # Independently compute each unattenuated atom and apply the spherical
        # Debye-Waller factor. This does not use Correction.atom/differences.
        total = np.zeros(fo.size(), dtype=complex)
        dss = np.array([xs.unit_cell().d_star_sq(h) for h in fo.indices()])
        for i, sc in enumerate(stored.scatterers()):
            u = sc.u_iso_or_equiv(xs.unit_cell())
            if i == 0 and aniso:
                cart = adptbx.u_star_as_u_cart(xs.unit_cell(), sc.u_star)
                np.testing.assert_allclose(cart, (u, u, u, 0, 0, 0), atol=1e-10)
            atom = stored.select(flex.size_t([i]))
            atom.convert_to_isotropic()
            atom.scatterers()[0].u_iso = 0
            base = fo.structure_factors_from_scatterers(atom, algorithm="direct").f_calc()
            total += np.asarray(base.data()) * np.exp(np.minimum(-2 * np.pi ** 2 * dss * u, 1))
        np.testing.assert_allclose(r.ls.fc_sq.data(), abs(total) ** 2, rtol=2e-10, atol=1e-10)

    check_fc()
    for _ in range(2):
        r.cycle()
        assert r.stored_ueq(0) == pytest.approx(adp.U_FLOOR, abs=1e-10)
        check_fc()
