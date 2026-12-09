"""Check the extinction chain rule against independent finite differences."""

import pytest
from cctbx import uctbx, xray
from cctbx.array_family import flex

from takanawa.normal_eqns import extinction_gradient


def test_extinction_gradient_matches_finite_differences():
    ext = xray.shelx_extinction_correction(
        uctbx.unit_cell((10, 11, 12, 90, 95, 90)), 0.71073, 0.1)
    ext.grad = True
    ext.grad_index = 1
    h, intensity = (1, 2, 3), 1500.0
    slope = 300.0
    result = extinction_gradient(ext, h, intensity, flex.double([slope, 0]))

    def corrected(i):
        return i * ext.compute(h, i, False)[0]

    step = 1e-6
    atomic = (corrected(intensity + step * slope)
              - corrected(intensity - step * slope)) / (2 * step)
    ext.value += step
    plus = corrected(intensity)
    ext.value -= 2 * step
    minus = corrected(intensity)
    assert result[0] == pytest.approx(atomic, rel=1e-8)
    assert result[1] == pytest.approx((plus - minus) / (2 * step), rel=1e-8)


def test_reparametrised_design_columns_match_central_differences():
    import numpy as np
    from cctbx import crystal
    from smtbx.refinement.constraints import reparametrisation
    from smtbx.structure_factors import direct
    from smtbx.utils import connectivity_table

    xs = xray.structure(crystal_symmetry=crystal.symmetry(
        (10, 11, 12, 90, 95, 90), space_group_symbol='P -1'))
    for label, site in [('C1', (.21, .31, .11)), ('C2', (.12, .27, .38))]:
        xs.add_scatterer(xray.scatterer(label=label, site=site, u=.03,
                                        scattering_type='C'))
    xs.convert_to_anisotropic()
    for sc in xs.scatterers():
        sc.flags.set_grad_site(True)
        sc.flags.set_grad_u_aniso(True)
    xs.scattering_type_registry(table='it1992')
    rp = reparametrisation(xs, [], connectivity_table(xs))
    rp.linearise()
    rp.store()
    jac = rp.jacobian_transpose_matching_grad_fc()
    mapping = np.asarray(jac.as_dense_matrix().as_numpy_array()).reshape(jac.n_rows, jac.n_cols)
    pm = xs.parameter_map()[0]
    ext = xray.shelx_extinction_correction(xs.unit_cell(), .71073, .1)
    ext.grad = True
    ext.grad_index = jac.n_rows
    linear = direct.f_calc_modulus_squared(xs)
    for full_column, attr, step in [(pm.site, 'site', 1e-6), (pm.u_aniso, 'u_star', 1e-8)]:
        rows = np.flatnonzero(abs(mapping[:, full_column]) > 1e-12)
        assert len(rows) == 1 and mapping[rows[0], full_column] == 1
        column = int(rows[0])
        for h in [(1, 2, 3), (3, 1, 2), (2, -2, 1)]:
            linear.linearise(h)
            gradient = flex.double(list(jac * linear.grad_observable) + [0])
            analytic = extinction_gradient(ext, h, linear.observable, gradient)[column]
            sc = xs.scatterers()[0]
            original = getattr(sc, attr)
            values = []
            for sign in (1, -1):
                modified = list(original)
                modified[0] += sign * step
                setattr(sc, attr, modified)
                linear.linearise(h)
                values.append(linear.observable * ext.compute(h, linear.observable, False)[0])
            setattr(sc, attr, original)
            numeric = (values[0] - values[1]) / (2 * step)
            assert analytic == pytest.approx(numeric, rel=1e-6, abs=1e-6)


def test_extinction_refinement_keeps_one_parameter_across_cycles():
    from test_distance_restraints import probe
    from takanawa.refine import Refinement

    text = probe.micro()
    hkl = probe.data(text, dmin=2.0)
    baseline = probe.base.refinement(text, hkl)
    ext = xray.shelx_extinction_correction(
        baseline.model.xray_structure.unit_cell(), baseline.model.wavelength, .1)
    ext.grad = True
    r = Refinement(baseline.model, baseline.fo_sq, extinction=ext)
    assert r.n_parameters == baseline.n_parameters + 1
    assert r._parameter_names()[ext.grad_index] == ('EXTI', '')
    r.cycle()
    first = ext.value
    assert first != .1
    r.cycle()
    assert ext.value != first
    assert r.n_parameters == baseline.n_parameters + 1


def test_extinction_parameter_is_clamped_after_negative_shift():
    from test_distance_restraints import probe
    from takanawa.refine import Refinement

    text = probe.micro()
    base = probe.base.refinement(text, probe.data(text, dmin=2.0))
    ext = xray.shelx_extinction_correction(
        base.model.xray_structure.unit_cell(), base.model.wavelength, .1)
    ext.grad = True
    r = Refinement(base.model, base.fo_sq, extinction=ext)
    shift = flex.double(r.reparametrisation.n_independents, 0)
    shift[ext.grad_index] = -.2
    r.reparametrisation.apply_shifts(shift)
    r.reparametrisation.linearise()
    r.reparametrisation.store()
    assert ext.value == 0


def test_list4_moves_extinction_to_observation_and_sigma():
    from test_distance_restraints import probe
    from takanawa import fcf
    from takanawa.refine import Refinement

    text = probe.micro()
    base = probe.base.refinement(text, probe.data(text, dmin=2.0))
    ext = xray.shelx_extinction_correction(
        base.model.xray_structure.unit_cell(), base.model.wavelength, .1)
    ext.grad = True
    r = Refinement(base.model, base.fo_sq, extinction=ext)
    r.evaluate()
    corrected = fcf.document(r, r.model.ins, 't', 4).reflections
    r.extinction = None
    plain = fcf.document(r, r.model.ins, 't', 4).reflections
    for a, b in zip(corrected, plain):
        m = ext.compute(a.hkl, a.f_sq_calc, False)[0]
        assert a.f_sq_calc == b.f_sq_calc
        assert a.f_sq_meas == pytest.approx(b.f_sq_meas / m)
        assert a.f_sq_sigma == pytest.approx(b.f_sq_sigma / m)
