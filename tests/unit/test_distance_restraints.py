"""Native distance equations and common normalization, independent of SHELXL."""
import sys
from pathlib import Path

import numpy as np
import pytest
from cctbx.array_family import flex

from takanawa import restraints

sys.path.insert(0, str(Path(__file__).resolve().parents[2]/'scripts/dev'))
import probe_dfix_weights as probe


def refinement(extra='', text=None):
    text = text or probe.micro()
    hkl = probe.data(text, dmin=2.0)
    r = probe.base.refinement(probe.shelxl.edited(text, add=extra.splitlines()), hkl)
    r.ls.build_up()
    return r


@pytest.mark.parametrize('command,number,target', [
    ('DFIX 1.6 .02 C1 C2', 1, 1.6), ('DANG -1.6 .02 C1 C2', 1, 1.6),
    ('DFIX -1.6 .02 C1 C2', 1, 1.6), ('DFIX -1.3 .02 C1 C2', 0, None),
    ('DEFS .03 .2 .005 .06\nDANG 1.6 C1 C2', 1, 1.6)])
def test_physical_rows_count_and_residual(command, number, target):
    r = refinement(command)
    rows = r.ls.native_rows
    assert rows.reported_count == number
    assert not r.model.restraints_manager.bond_proxies
    if number:
        assert rows.display_rows[0].target == target
        assert rows.display_rows[0].value == pytest.approx(1.45)
        sigma = .06 if 'DEFS' in command else .02
        assert rows.sum_z2 == pytest.approx(((target-1.45)/sigma)**2)


@pytest.mark.parametrize('pair,operation', [
    (('C1','C2'), 'x,y,z'), (('C1','C2'), 'x+1,y,z'),
    (('C1','C1'), '-x,-y,-z'), (('C1','C2'), '-x,-y,-z')])
def test_independent_distance_derivatives(pair, operation):
    text = probe.micro().replace('14 15 16 90 90 90', '14 15 16 83 97 106')
    text = probe.shelxl.edited(text, add=['EQIV $1 '+operation,
                             'DFIX 1.6 .02 %s %s_$1' % pair])
    r = refinement(text=text)
    row = r.ls.native_rows.design[0]
    numerical = np.zeros_like(row)
    eps = 1e-7
    for k in range(len(row)):
        step = np.zeros_like(row)
        step[k] = eps
        values = []
        for multiplier in (1, -2, 1):
            r.reparametrisation.apply_shifts(flex.double(multiplier*step))
            r.reparametrisation.linearise()
            r.reparametrisation.store()
            values.append(restraints.distance_and_gradient(
                r.model.xray_structure, r.model.distance_restraints[0].atoms)[0])
        numerical[k] = (values[0]-values[1])/(2*eps)
    assert row == pytest.approx(numerical, abs=1e-7)


def test_matrix_addition_and_data_covariance_scale(monkeypatch):
    monkeypatch.setenv("TAKANAWA_DOUBLE", "1")      # the double matrix against data_normal_equations' (single.py: 1e-7)
    r = refinement('DFIX 1.6 .02 C1 C2\nDANG 2.6 .07 C1 C3')
    ls = r.ls
    from takanawa.normal_eqns import data_normal_equations
    packed, rhs = data_normal_equations(ls)
    ls.native_rows.add_to(packed, rhs, ls.data_Q/r.fo_sq.size()/ls.sum_w_yo_sq())
    assert np.asarray(packed) == pytest.approx(np.asarray(ls.normal_matrix_packed_u()))
    assert np.asarray(rhs) == pytest.approx(np.asarray(ls.opposite_of_gradient()))
    normal = ls.normal_matrix_packed_u().matrix_packed_u_as_symmetric().as_numpy_array()
    covariance = ls.covariance_matrix().matrix_packed_u_as_symmetric().as_numpy_array()
    expected = np.linalg.inv(normal)/ls.sum_w_yo_sq()*ls.data_Q/(r.fo_sq.size()-ls.n_parameters)
    assert covariance == pytest.approx(expected, rel=1e-9, abs=1e-10)
    stats = r._statistics()
    expected_gr = np.sqrt((ls.data_Q+ls.data_Q/stats.n_all*ls.restraint_R)
                          /(stats.n_all+r.n_restraints-stats.n_parameters))
    assert r.restrained_goof(stats) == pytest.approx(expected_gr)


def test_ls_zero_origin_count_and_actual_cycle():
    r = refinement('DFIX 1.6 C1 C2', probe.micro('polar'))
    assert r.n_restraints == 1  # diagnostic matrix builds do not count as a cycle
    r.evaluate()
    assert r.n_restraints == 1
    r.cycle()
    r.evaluate()
    assert r.n_restraints == 4


@pytest.mark.parametrize('written,coefficient,variable', [
    (-1.6, 1.6, None), (14.9, 14.9, None), (15, -5, 2),
    (18.5, -1.5, 2), (-21.5, 1.5, 2), (25, -5, 3)])
def test_target_decodes_after_absolute_value(written, coefficient, variable):
    target = restraints.Target.read(written)
    assert target.coefficient == coefficient
    assert target.variable == variable


@pytest.mark.parametrize('linked', [False, True])
def test_fvar_derivative_and_carry_forward(linked):
    text = probe.micro().replace('FVAR .8', 'FVAR .8 .7')
    if linked:
        text = text.replace('11 0.025000', '21 0.025000')
    r = refinement('DFIX 21.5 .02 C1 C2', text)
    assert r.n_parameters == 56
    assert len(r.target_scalars) == (0 if linked else 1)
    row = r.ls.native_rows.design[0]
    eps = 1e-7
    for k in range(len(row)):
        step = np.zeros_like(row)
        step[k] = eps
        values = []
        for multiplier in (1, -2, 1):
            r.reparametrisation.apply_shifts(flex.double(multiplier*step))
            r.reparametrisation.linearise()
            r.reparametrisation.store()
            value, _ = restraints.distance_and_gradient(
                r.model.xray_structure, r.model.distance_restraints[0].atoms)
            values.append(value-1.5*r.free_variables()[2])
        assert row[k] == pytest.approx((values[0]-values[1])/(2*eps), abs=1e-7)
    r.cycle()
    current = r.free_variables()[2]
    assert abs(current-.7) > .01
    r.evaluate()
    assert r.free_variables()[2] == current
    assert r.fvar()[1] == current
    assert r.free_variable_su()[2] > 0
    assert ('FVAR', '2') in r._parameter_names()


@pytest.mark.parametrize('command', ['DFIX 1.6 -.02 C1 C2', 'DFIX -1.0 -.02 C1 C2',
                                     'DANG 1.6 -.02 C1 C2', 'DANG -1.6 -.02 C1 C2',
                                     'DEFS -.02\nDFIX 1.6 C1 C2', 'DEFS -.02\nDANG 1.6 C1 C2',
                                     'DFIX_X 1.6 -.02 C1 C2', 'DFIX_1 1.6 -.02 C1 C2',
                                     'DFIX_* 1.6 -.02 C1 C2'])
def test_negative_sigma_is_an_error(command):
    # shelxl swaps DFIX and DANG for a negative sigma (silent-input-audit-2 A01, O21).
    # The check runs on the expanded pairs: a residue suffix that expands to nothing is skipped.
    text = probe.micro()
    if '_' in command:
        text = text.replace('\nC1 1 ', '\nRESI 1 X\nC1 1 ', 1)
    with pytest.raises(Exception, match='Negative DFIX/DANG sigma'):
        refinement(command, text)


@pytest.mark.parametrize('command', ['DEFS -.02\nDFIX 1.6 .02 C1 C2', 'DFIX 1.6 .02 C1 C2\nDEFS -.02'])
def test_explicit_or_earlier_positive_sigma_is_accepted_next_to_negative_defs(command):
    rows = refinement(command).ls.native_rows
    assert rows.reported_count == 1
    assert rows.sum_z2 == pytest.approx(((1.6-1.45)/.02)**2)


def test_inactive_target_only_fvar_remains_an_error():
    text = probe.micro().replace('FVAR .8', 'FVAR .8 .7')
    with pytest.raises(ValueError, match='only by inactive'):
        refinement('DFIX -21.5 .02 C1 C2', text)


def test_shared_fvar_is_identified_by_data_even_with_inactive_lower_bound():
    text = probe.micro().replace('FVAR .8', 'FVAR .8 .7').replace('11 0.025000', '21 0.025000')
    r = refinement('DFIX -21.5 .02 C1 C2', text)
    assert r.ls.native_rows.reported_count == 0
    assert r.n_parameters == 56
    assert r.free_variable_su()[2] > 0


def test_covariance_for_reporting_includes_cycle_damping_once(monkeypatch):
    monkeypatch.setenv('TAKANAWA_DOUBLE', '1')      # the matrix that is there is kept (one made in single precision is not: below)
    r = refinement('DFIX 1.6 .02 C1 C2')
    packed = r.ls.normal_matrix_packed_u()
    before = np.asarray(packed).copy()
    expected = before.copy()
    size = r.reparametrisation.n_independents
    indices = np.diag_indices(size)
    normal = packed.matrix_packed_u_as_symmetric().as_numpy_array().copy()
    normal[indices] *= 1+r.damping/1000
    r.build_covariance()
    r.build_covariance()
    assert r.ls.normal_matrix_packed_u().matrix_packed_u_as_symmetric().as_numpy_array() == pytest.approx(normal)
    assert r.ls.covariance_matrix(normalised_by_goof=False).matrix_packed_u_as_symmetric().as_numpy_array() == pytest.approx(
        np.linalg.inv(normal)/r.ls.sum_w_yo_sq(), rel=1e-9, abs=1e-10)


def test_a_matrix_made_in_single_precision_is_made_again_in_double_for_the_covariance_and_damped_once(monkeypatch):
    monkeypatch.delenv('TAKANAWA_DOUBLE', raising=False)
    r = refinement('DFIX 1.6 .02 C1 C2')
    if not r.ls.built_single:
        pytest.skip('the C++ kernel (or its single-precision product) is not there')
    r.build_covariance()
    assert not r.ls.built_single and r.ls.covariance_damped
    once = np.asarray(r.ls.normal_matrix_packed_u()).copy()
    r.build_covariance()
    assert np.array_equal(np.asarray(r.ls.normal_matrix_packed_u()), once)


@pytest.mark.parametrize('pair', [('C3','H3A'), ('O1','H3A')])
def test_riding_distance_derivative_in_the_smtbx_tangent_geometry(pair):
    text = probe.survey.probe.ins_text(1)
    text = '\n'.join(line for line in text.splitlines() if not line.startswith(('O2', 'PART')))
    r = refinement('DFIX 5 .02 %s %s' % pair, text)
    row = r.ls.native_rows.design[0]
    rp = r.reparametrisation
    jac = rp.jacobian_transpose_matching_grad_fc().as_dense_matrix().as_numpy_array()
    pm = r.model.xray_structure.parameter_map()
    xs = r.model.xray_structure
    original = xs.sites_frac().deep_copy()
    eps = 1e-7
    # Differentiate in the tangent geometry used by smtbx and SHELXL, keeping
    # the riding axes fixed. Re-idealizing the axes is a different derivative;
    # probe_dfix_weights.finite_difference documents that measured distinction.
    for k in range(rp.n_independents):
        values = []
        for sign in (1, -1):
            for i, sc in enumerate(xs.scatterers()):
                index = pm[i].site
                direction = jac[k, index:index+3] if index >= 0 else np.zeros(3)
                sc.site = tuple(np.array(original[i])+sign*eps*direction)
            values.append(restraints.distance_and_gradient(xs, r.model.distance_restraints[0].atoms)[0])
        assert row[k] == pytest.approx((values[0]-values[1])/(2*eps), abs=1e-7)
    xs.set_sites_frac(original)
    if pair[0] == 'C3':
        assert np.linalg.norm(row) < 1e-12
        assert r.ls.native_rows.reported_count == 1


def test_special_position_distance_derivative():
    text = probe.micro().replace('LATT 1', 'LATT 1\nSYMM -x,y,-z')
    import re
    text = re.sub(r'^(C1 1) \S+ (\S+) \S+', r'\1 0 \2 0', text, flags=re.M)
    r = refinement('DFIX 1.6 C1 C2', text)
    result = probe.finite_difference(r, ('C1','C2'), 'x,y,z')
    assert r.ls.native_rows.design[0] == pytest.approx(probe.bond(r, ('C1','C2'))[1][1:])
    assert result['max_error'] < 1e-7


@pytest.mark.parametrize('group,cycles,command,count', [
    ('centric', 0, 'DFIX -1.3 .02 C1 C2', 0),
    ('centric', 1, 'DFIX -1.48 .02 C1 C2\nDFIX 1.7 .002 C1 C2', 1),
    ('polar', 0, 'DFIX 1.6 .02 C1 C2', 1),
    ('centric', 1, 'DFIX 21.5 .02 C1 C2', 1),
    ('centric', 0, 'SADI .02 C1 C2 C2 C3 C3 C4', 3),
    ('centric', 1, 'SADI .02 C1 C2 C2 C3 C3 C4', 3),
])
def test_distance_statistics_share_final_state_in_all_outputs(
        tmp_path, group, cycles, command, count):
    import io
    import re
    from takanawa import job
    from takanawa.shelx import insfile

    text = probe.micro(group)
    if '21.5' in command:
        text = text.replace('FVAR .8', 'FVAR .8 .7')
    hkl = probe.data(text, dmin=1.1)
    text = probe.shelxl.edited(text, ls_cycles=cycles, add=command.splitlines())
    (tmp_path/'t.ins').write_text(text)
    (tmp_path/'t.hkl').write_text(hkl)
    stream = io.StringIO()
    assert job.run(tmp_path/'t', stream=stream) == 0
    stdout = stream.getvalue()
    lst = (tmp_path/'t.lst').read_text()
    res = (tmp_path/'t.res').read_text()
    summary = re.search(r'^REM (wR2 = .*for all data)$', res, re.M)[1]
    assert summary in stdout and summary in lst
    assert probe.shelxl.read_listing(stdout).n_restraints == count
    assert probe.shelxl.read_listing(lst).n_restraints == count
    assert 'parameters refined using %d restraints' % count in res
    if '-1.48' in command:
        counts = re.findall(r'Restrained GooF =.*?for\s+(\d+) restraints', stdout)
        assert counts == ['2', '1']
    if '21.5' in command:
        # the free variables are a warning of takanawa's own: `FVAR 2 value su`
        printed = re.search(r'FVAR 2 (\S+) ([^\s;]+)', lst)
        assert float(printed[1]) == insfile.read(res).fvar[1]
        assert float(printed[2]) > 0
