import numpy as np
import pytest

from takanawa.linear_constraints import LinearTransform, eliminate, site_transform, u_transform


def test_fixed_site_intersects_existing_transform_and_symmetry():
    from types import SimpleNamespace

    atom = SimpleNamespace(index=0, site=[SimpleNamespace(kind=k)
                                          for k in ('fixed', 'free', 'fixed')])
    owner = {0: (0, 'x'), 1: (0, 'y'), 2: (0, 'z')}
    # x and z move together, as on a diagonal special-position line.
    jacobian = np.array([[1., 0., 1.], [0., 1., 0.], [0., 0., 0.]])
    previous = LinearTransform([[1., 0.], [0., 1.], [0., 1.]], [0., 0., 0.])
    transform, keep = site_transform(SimpleNamespace(atoms=[atom]), owner, jacobian,
                                     previous, (0, 1))
    assert keep == (1,)
    np.testing.assert_allclose(jacobian.T @ transform.shifts([0.3]), [0, .3, 0])


def test_affine_constraints_apply_to_values_shifts_and_uncertainty():
    # x0 is fixed, x1 and x2 share a free variable with opposite signs.
    transform = LinearTransform([[0, 0], [1, 0], [-0.5, 0], [0, 1]],
                                [0.03, 0, 0.5, 0])
    np.testing.assert_allclose(transform.values([0.2, 0.4]), [0.03, 0.2, 0.4, 0.4])
    np.testing.assert_allclose(transform.shifts([0.02, 0.1]), [0, 0.02, -0.01, 0.1])
    covariance = transform.covariance(np.diag([0.04, 0.09]))
    np.testing.assert_allclose(np.diag(covariance), [0, 0.04, 0.01, 0.09])
    assert covariance[1, 2] == pytest.approx(-0.02)


def test_normal_equations_equal_transformed_design():
    transform = LinearTransform([[1, 0], [0.5, 0], [0, 1]], [0, 0, 0])
    design = np.array([[1., 2., 3.], [4., 5., 6.], [7., 8., 10.]])
    residual = np.array([1., -2., 0.5])
    transformed = transform.design(design)
    normal, rhs = transform.normal_equations(design.T @ design, design.T @ residual)
    np.testing.assert_allclose(normal, transformed.T @ transformed)
    np.testing.assert_allclose(rhs, transformed.T @ residual)


def test_rejects_dependent_variables():
    with pytest.raises(ValueError, match='dependent columns'):
        LinearTransform([[1, 1], [2, 2]], [0, 0])


def test_eliminate_keeps_free_variable_and_fixed_component():
    # x0 is fixed, x1 follows half of the FVAR x3, x2 is unrestricted.
    constraints = np.array([[1, 0, 0, 0], [0, 1, 0, -0.5]])
    transform, keep = eliminate(constraints, [0, 1])
    assert keep == (2, 3)
    np.testing.assert_allclose(transform.shifts([0.2, 0.4]), [0, 0.2, 0.2, 0.4])
    np.testing.assert_allclose(constraints @ transform.matrix, 0)


def test_u_transform_uses_cif_components_for_nonorthogonal_cell():
    from cctbx import adptbx, uctbx
    from types import SimpleNamespace

    def code(kind, p=0, number=None):
        return SimpleNamespace(kind=kind, p=p, free_variable=number)

    atom = SimpleNamespace(index=0, is_isotropic=False,
                           u=[code('fv', .5, 2), code('free'), code('free'),
                              code('fixed'), code('free'), code('free')])
    cell = uctbx.unit_cell((8, 9, 10, 75, 85, 100))
    owner = {i: (0, name) for i, name in enumerate(
        ('u11', 'u22', 'u33', 'u12', 'u13', 'u23'))}
    jacobian = np.zeros((7, 6))
    jacobian[:6] = np.eye(6)
    transform, keep = u_transform(SimpleNamespace(atoms=[atom]), cell, owner,
                                  jacobian, {2: np.eye(7)[6]})
    values = np.arange(1., 6.) / 100
    shift = transform.shifts(values)
    cif = adptbx.u_star_as_u_cif(cell, tuple(shift[:6]))
    assert cif[0] == pytest.approx(.5 * shift[6])
    assert cif[5] == pytest.approx(0, abs=1e-12)
    assert keep[-1] == 6


def test_refinement_propagates_u_and_occupancy_through_same_fvar(tmp_path):
    from takanawa import reflections
    from takanawa.refine import Refinement
    from takanawa.shelx import build
    from test_build import RES
    from test_job import write_hkl

    original = build.build(RES)
    write_hkl(original, tmp_path / 'data.hkl')
    text = RES.replace('CO1 3 0.2 0.3 0.4 11.0 0.02',
                       'CO1 3 0.2 0.3 0.4 11.0 20.05')
    model = build.build(text)
    raw = reflections.read_hklf4((tmp_path / 'data.hkl').read_text(),
                                 model.xray_structure.crystal_symmetry())
    fo, _ = reflections.prepare(raw, model.wavelength)
    refinement = Refinement(model, fo, may_parallelise=False)
    refinement.evaluate()
    refinement.cycle()
    fv = refinement.free_variables()[2]
    assert model.xray_structure.scatterers()[0].u_iso == pytest.approx(.05 * fv)
    assert refinement.free_variable_su()[2] > 0


@pytest.mark.parametrize('code', ['21.0', '10.04'])
def test_coded_u_on_special_position_is_accepted_when_isotropic_and_rejected_when_anisotropic(code):
    from takanawa.shelx import build
    text = ('TITL special\nCELL .71073 10 11 12 90 100 90\n'
            'ZERR 2 .001 .001 .001 0 .01 0\nLATT 1\nSFAC C\nUNIT 1\n'
            'FVAR 1 .04\nC1 1 0 0 0 11 ' + code + '\nHKLF 4\nEND\n')
    assert not build.build(text).unsupported
    aniso = text.replace('11 ' + code, '11 ' + code + ' .04 .04 0 0 0')
    assert any('coded anisotropic U on special positions' in e for e in build.build(aniso).unsupported)


def test_negative_u_shared_with_occupancy_is_rejected(tmp_path):
    from takanawa import reflections
    from takanawa.refine import Refinement
    from takanawa.shelx import build
    from test_build import RES
    from test_job import write_hkl

    write_hkl(build.build(RES), tmp_path / 'data.hkl')
    text = RES.replace('CO1 3 0.2 0.3 0.4 11.0 0.02',
                       'CO1 3 0.2 0.3 0.4 11.0 -21.0')
    model = build.build(text)
    raw = reflections.read_hklf4((tmp_path / 'data.hkl').read_text(),
                                 model.xray_structure.crystal_symmetry())
    fo, _ = reflections.prepare(raw, model.wavelength)
    with pytest.raises(ValueError, match='negative U free variable shared'):
        Refinement(model, fo, may_parallelise=False)


def _review_refinement(tmp_path, code, extra=''):
    from takanawa import reflections
    from takanawa.refine import Refinement
    from takanawa.shelx import build
    from test_build import RES
    from test_job import write_hkl
    write_hkl(build.build(RES), tmp_path / 'data.hkl')
    text = RES.replace('CO1 3 0.2 0.3 0.4 11.0 0.02',
                       'CO1 3 0.2 0.3 0.4 11.0 ' + code + ' 0.04 0.05 0 0 0')
    text = text.replace('HKLF 4', extra + '\nHKLF 4')
    model = build.build(text)
    raw = reflections.read_hklf4((tmp_path / 'data.hkl').read_text(),
                                 model.xray_structure.crystal_symmetry())
    fo, _ = reflections.prepare(raw, model.wavelength)
    return Refinement(model, fo, may_parallelise=False)


def test_xnpd_that_changes_fvar_field_is_rejected(tmp_path):
    r = _review_refinement(tmp_path, '21.0', 'XNPD 1')
    r.evaluate()
    with pytest.raises(ValueError, match=r'Atom CO1 cycle 1 U11: ADP limit'):
        r.cycle()


def test_fixed_component_is_preserved_when_npd_is_raised(tmp_path):
    from cctbx import adptbx
    r = _review_refinement(tmp_path, '9.99')
    r.evaluate()
    r.cycle()
    s = r.stored_structure()
    value = adptbx.u_star_as_u_cif(s.unit_cell(), s.scatterers()[0].u_star)[0]
    assert value == pytest.approx(-.01, abs=1e-10)


def test_unrefined_occupancy_sharing_u_is_rejected(tmp_path):
    from takanawa import reflections
    from takanawa.refine import Refinement
    from takanawa.shelx import build
    from test_build import RES
    from test_job import write_hkl
    write_hkl(build.build(RES), tmp_path / 'data.hkl')
    text = RES.replace('CO1 3 0.2 0.3 0.4 11.0 0.02',
                       'CO1 3 0.2 0.3 0.4 11.0 20.05')
    text = text.replace('O3 4 0.8 0.1 0.1 21.0 0.05',
                        'AFIX 1\nO3 4 0.8 0.1 0.1 21.0 0.05\nAFIX 0')
    text = '\n'.join(line for line in text.splitlines() if not line.startswith(('O4 ', 'O5 ', 'O6 '))) + '\n'
    model = build.build(text)
    assert any('FVAR 2 is used by U and the unrefined occupancy' in message
               for message in model.unsupported)
    raw = reflections.read_hklf4((tmp_path / 'data.hkl').read_text(),
                                 model.xray_structure.crystal_symmetry())
    fo, _ = reflections.prepare(raw, model.wavelength)
    with pytest.raises(ValueError, match='FVAR 2 is used by U and the unrefined occupancy'):
        Refinement(model, fo, may_parallelise=False)


def test_linear_shift_summary_uses_display_su_scale(tmp_path):
    r = _review_refinement(tmp_path, '21.0')
    r.limse = .01
    r.damping = 0
    r.evaluate()
    cycle = r.cycle()
    # limse holds the shifts of the atoms' parameters at .01 su (display scale); OSF is not scaled by limse and its
    # shift/esd is in the largest of the cycle too, as in SHELXL's `Maximum` (docs/findings/listing-atoms.md)
    assert max(abs(p.shift) for p in cycle.parameters if p.label != "OSF") == pytest.approx(.01 / r.su_scale())
    assert cycle.max_shift_over_su == pytest.approx(max(abs(p.shift) for p in cycle.parameters))


def test_comparison_detects_corrupt_coded_u(tmp_path, monkeypatch):
    from types import SimpleNamespace
    from takanawa.dev import compare, shelxl
    r = _review_refinement(tmp_path, '21.0')
    r.evaluate()
    r.cycle()
    structure = r.stored_structure()
    from cctbx import adptbx
    entries = []
    for atom, sc in zip(r.model.ins.atoms, structure.scatterers()):
        if atom.is_isotropic:
            u = [sc.u_iso]
        else:
            cif = adptbx.u_star_as_u_cif(structure.unit_cell(), sc.u_star)
            u = [cif[i] for i in (0, 1, 2, 5, 4, 3)]
        entries.append(shelxl.AtomTableEntry(atom.label, list(sc.site) + [sc.occupancy] + u,
                                            [0.001] * (4 + len(u))))
    entries[0].values[4] += .1
    listing = shelxl.Listing(atoms=entries, max_shift_over_su=0.1)
    monkeypatch.setattr(compare, 'takanawa_su', lambda refinement: {})
    monkeypatch.setattr(compare, '_free_variable_rows', lambda *args: None)
    result = compare.Comparison('test')
    tk = SimpleNamespace(refinement=r, fvar=r.free_variables())
    compare._parameters(result, listing, r.model.ins, r.model.ins, tk)
    assert any(row.item == 'CO1 U11 coded' and row.ok is False for row in result.rows)


# ---------------------------------------------------------------- bounds (review of step 20-1)

def _bounds_refinement(tmp_path, code, fvar3='0.04', extra='', limse=1e-6, o1=None):
    """CO1 with U11 written as `code` (FVAR 3 = fvar3 for 31.0) and the rest of the test
    structure; the shifts are kept tiny so that the start values meet the bounds."""
    from takanawa import reflections
    from takanawa.refine import Refinement
    from takanawa.shelx import build
    from test_build import RES
    from test_job import write_hkl
    write_hkl(build.build(RES), tmp_path / 'data.hkl')
    text = RES.replace('FVAR 1.0 0.7', 'FVAR 1.0 0.7 ' + fvar3)
    text = text.replace('CO1 3 0.2 0.3 0.4 11.0 0.02',
                        'CO1 3 0.2 0.3 0.4 11.0 %s 0.04 0.05 0 0 0' % code)
    if o1 is not None:
        text = text.replace('O1 4 0.2 0.3 0.575 11.0 0.03', 'O1 4 0.2 0.3 0.575 11.0 ' + o1)
    text = text.replace('HKLF 4', extra + '\nHKLF 4')
    model = build.build(text)
    raw = reflections.read_hklf4((tmp_path / 'data.hkl').read_text(),
                                 model.xray_structure.crystal_symmetry())
    fo, _ = reflections.prepare(raw, model.wavelength)
    refinement = Refinement(model, fo, may_parallelise=False)
    refinement.limse, refinement.damping = limse, 0
    refinement.evaluate()
    return refinement


def _cif_u(refinement, index):
    from cctbx import adptbx
    structure = refinement.stored_structure()
    return adptbx.u_star_as_u_cif(structure.unit_cell(), structure.scatterers()[index].u_star)


def test_free_variable_u11_inside_the_bounds_runs_three_cycles(tmp_path):
    r = _bounds_refinement(tmp_path, '31.0', '0.04')
    r.run(3)
    assert _cif_u(r, 0)[0] == pytest.approx(.04, abs=1e-6)
    assert r.free_variables()[3] == pytest.approx(.04, abs=1e-6)


@pytest.mark.parametrize('fvar', ['-0.02', '2.2', '-0.45'])
def test_free_variable_u11_outside_the_bounds_stops(tmp_path, fvar):
    r = _bounds_refinement(tmp_path, '31.0', fvar)
    with pytest.raises(ValueError, match=r'Atom CO1 cycle 1 U11: ADP limit changes a free-variable field'):
        r.run(3)


def test_a_limit_on_an_atom_without_a_code_passes(tmp_path):
    """O1 is not coded and goes non-positive definite (U11 -0.02): it is lifted, the coded
    atom keeps its free-variable value."""
    r = _bounds_refinement(tmp_path, '31.0', '0.04', o1='-0.02 0.03 0.03 0 0 0')
    r.run(3)
    assert _cif_u(r, 1)[0] > -.02                 # lifted off the -0.02 it was written with
    assert _cif_u(r, 0)[0] == pytest.approx(r.free_variables()[3], abs=1e-9)


@pytest.mark.parametrize('xnpd', ['', 'XNPD -0.001', 'XNPD 0.06'])
@pytest.mark.parametrize('fixed', [0.0, -0.01, -0.45, 2.2])
@pytest.mark.parametrize('limse', [1e-6, 0.5])
def test_a_fixed_u11_is_kept_for_three_cycles(tmp_path, fixed, xnpd, limse):
    r = _bounds_refinement(tmp_path, '%.4f' % (10 + fixed), extra=xnpd, limse=limse)
    for _ in range(3):
        r.cycle()
        assert _cif_u(r, 0)[0] == pytest.approx(fixed, abs=1e-9)


def test_partly_fixed_near_mirror_is_not_silently_projected():
    from takanawa.shelx import build
    text = ('TITL mirror\nCELL .71073 14 15 16 90 90 90\n'
            'ZERR 4 .001 .001 .001 0 0 0\nLATT 1\nSYMM X,-Y,Z\n'
            'SFAC C\nUNIT 2\nFVAR 1\nC1 1 .14 10.005 .125 10.5 .03\n'
            'HKLF 4\nEND\n')
    errors = build.build(text).unsupported
    assert any('C1' in e and 'coordinate y' in e and 'conflicts' in e for e in errors)


def test_special_partly_fixed_with_restraint_is_refused():
    from takanawa.shelx import build
    text = ('TITL mirror\nCELL .71073 14 15 16 90 90 90\n'
            'ZERR 4 .001 .001 .001 0 0 0\nLATT 1\nSYMM X,-Y,Z\n'
            'SFAC C\nUNIT 6\nFVAR 1\nC1 1 .14 10.0 .125 10.5 .03\n'
            'C2 1 .22 .15 .12 11 .03\nDFIX 1.45 .02 C1 C2\nHKLF 4\nEND\n')
    assert any('C1' in e and ' y ' in e and 'other constraints' in e
               for e in build.build(text).unsupported)


def _partly_fixed_site_model(tmp_path, fixed='10.2'):
    """The test structure with the x of CO1 fixed and its y, z refined: the model and its data."""
    from takanawa import reflections
    from takanawa.shelx import build
    from test_build import RES
    from test_job import write_hkl
    write_hkl(build.build(RES), tmp_path / 'data.hkl')
    text = RES.replace('CO1 3 0.2 0.3 0.4 11.0 0.02', 'CO1 3 %s 0.3 0.4 11.0 0.02' % fixed)
    model = build.build(text)
    raw = reflections.read_hklf4((tmp_path / 'data.hkl').read_text(),
                                 model.xray_structure.crystal_symmetry())
    fo, _ = reflections.prepare(raw, model.wavelength)
    return model, fo


def _partly_fixed_site_refinement(tmp_path, fixed='10.2'):
    """The test structure with the x of CO1 fixed and its y, z refined."""
    from takanawa.refine import Refinement
    model, fo = _partly_fixed_site_model(tmp_path, fixed)
    return Refinement(model, fo, may_parallelise=False)


def test_a_fixed_coordinate_is_checked_after_each_cycle(tmp_path):
    """The .res writes the sign of the input for a fixed field, so a transform that moved the
    value would not show there: the cycle stops with the atom, the field and the values."""
    r = _partly_fixed_site_refinement(tmp_path)
    for _ in range(2):
        r.cycle()
    site = r.model.xray_structure.scatterers()[0].site
    assert site[0] == pytest.approx(0.2, abs=1e-12)
    assert abs(site[1] - 0.3) + abs(site[2] - 0.4) > 0           # the other fields are refined
    scatterer = r.model.xray_structure.scatterers()[0]
    scatterer.site = (0.2 + 1e-5, site[1], site[2])
    r.model.xray_structure.scatterers()[0] = scatterer
    with pytest.raises(ValueError, match=r'Atom Co1 cycle 3 coordinate x is 0.20001.*fixed field'):
        r.cycle()


def test_a_fixed_coordinate_held_at_the_site_symmetry_value_passes_the_check(tmp_path):
    """A fixed y of 10.000001 on a mirror is held at the symmetry value 0 (build accepts it within
    2.5e-6); the check compares with the value the model holds, not with the written one."""
    from takanawa import reflections
    from takanawa.refine import Refinement
    from takanawa.shelx import build
    from test_build import _MIRROR
    from test_job import write_hkl
    text = (_MIRROR % ('10.000001', '10.5')).replace('UNIT 2', 'UNIT 4').replace(
        'HKLF 4', 'C2 1 .3 .2 .4 11 .03\nC3 1 .4 .3 .2 11 .03\nHKLF 4')
    model = build.build(text)
    assert not model.unsupported
    write_hkl(model, tmp_path / 'data.hkl')
    raw = reflections.read_hklf4((tmp_path / 'data.hkl').read_text(),
                                 model.xray_structure.crystal_symmetry())
    fo, _ = reflections.prepare(raw, model.wavelength)
    r = Refinement(model, fo, may_parallelise=False)
    assert r._fixed_sites == [(0, 1, 0.0)]
    for _ in range(2):
        r.cycle()
    assert r.model.xray_structure.scatterers()[0].site[1] == 0.0


def test_a_fixed_coordinate_starting_away_from_its_field_is_an_internal_error(tmp_path):
    """build accepts a fixed coordinate that starts within 2.5e-6 of its field (a special position's
    site symmetry value); a start further away is takanawa's own error, checked once at the start."""
    from takanawa.refine import Refinement
    model, fo = _partly_fixed_site_model(tmp_path)
    scatterer = model.xray_structure.scatterers()[0]
    scatterer.site = (0.2 + 3e-6, scatterer.site[1], scatterer.site[2])
    model.xray_structure.scatterers()[0] = scatterer
    with pytest.raises(ValueError, match=r'Atom Co1 coordinate x starts at 0\.200003, not 0\.2 as its fixed field'):
        Refinement(model, fo, may_parallelise=False)
