import numpy as np
import pytest
from cctbx.array_family import flex
from takanawa import restraints
from takanawa.shelx.insfile import ShelxError
from takanawa.shelx import insfile, policy
from test_distance_restraints import refinement, probe


def test_pairs_sigmas_overlap_and_defs():
    r = refinement('DEFS .03 .2 .005\nRIGU .01 .02 C1 C2 C3\nRIGU .005 .04 C1 C2')
    sigma = {tuple(a.index for a in item.atoms): item.sigma for item in r.model.rigu_restraints}
    assert sigma == {(0, 1): .005, (1, 2): .01, (0, 2): .02}
    assert r.ls.rigu_rows.reported_count == 9
    assert all(item.sigma == .004 for item in refinement('DEFS .03 .2 .005\nRIGU C1 C2').model.rigu_restraints)


@pytest.mark.parametrize('command, sigma', [('RIGU C1 C2', .004), ('RIGU .012 C1 C2', .012)])
def test_policy_and_sigma_after_defs(command, sigma):
    text = probe.shelxl.edited(probe.micro(), add=['DEFS .02 .04 .008 .06', command])
    assert not policy.check(insfile.read(text)).errors
    assert [item.sigma for item in refinement(text=text).model.rigu_restraints] == [sigma]


@pytest.mark.parametrize('command', ['RIGU 0 .004 C1 C2', 'RIGU .004 0 C1 C2',
                                      'RIGU -.004 .004 C1 C2', 'RIGU .004 .0009 C1 C2'])
def test_invalid_sigmas_even_for_unused_pairs(command):
    with pytest.raises(ShelxError, match='at least .001'):
        refinement(command)


def test_isotropic_middle_and_connectivity():
    text = probe.micro().replace('11 0.028000 0.037000 =\n 0.043000 0.003000 0.002000 0.000000', '11 0.04')
    assert refinement('RIGU C1 C2 C3', text=text).ls.rigu_rows.reported_count == 0
    assert refinement('FREE C1 C2\nRIGU C1 C2 C3').ls.rigu_rows.reported_count == 3


@pytest.mark.parametrize('angles', ['90 90 90', '90 110 90', '75 105 80'])
def test_independent_u_derivative(angles):
    text = probe.micro().replace('90 90 90', angles, 1)
    r = refinement('RIGU .01 .02 C1 C2', text=text)
    xs, rp = r.model.xray_structure, r.reparametrisation
    rows = restraints.evaluate_rigu(r.model.rigu_restraints, xs, rp)
    jac = rp.jacobian_transpose_matching_grad_fc()
    for ref in r.model.rigu_restraints[0].atoms:
        sc = xs.scatterers()[ref.index]
        original = np.array(sc.u_star)
        for component in range(6):
            step = np.zeros(6); step[component] = 1e-8
            sc.u_star = tuple(original + step)
            plus = restraints.evaluate_rigu(r.model.rigu_restraints, xs, rp).delta.copy()
            sc.u_star = tuple(original - step)
            minus = restraints.evaluate_rigu(r.model.rigu_restraints, xs, rp).delta.copy()
            sc.u_star = tuple(original)
            full = np.zeros(xs.parameter_map().n_parameters)
            full[xs.parameter_map()[ref.index].u_aniso + component] = 1
            independent = (jac * flex.double(full)).as_numpy_array()
            assert (rows.design @ independent) == pytest.approx(-(plus-minus)/2e-8, abs=2e-7)


def test_rigu_effective_weights():
    r = refinement('RIGU .001 .001 C1 C2')
    rows = r.ls.rigu_rows
    sigma = 1 / np.sqrt(rows.reporting_weights)
    assert 1 / np.sqrt(rows.weights) == pytest.approx(np.maximum(sigma, abs(rows.delta)/100))


@pytest.mark.parametrize('kind', ['RIGU', 'DELU'])
@pytest.mark.parametrize('angle', [40, 45, 50])
def test_extreme_cell_projection(kind, angle):
    text = probe.micro().replace('90 90 90', f'{angle} {angle} {angle}', 1)
    if angle == 40:
        with pytest.raises(ShelxError, match='Unverified ADP projection for cell.*40'):
            refinement(f'{kind} C1 C2', text=text)
    else:
        rows = getattr(refinement(f'{kind} C1 C2', text=text).ls, kind.lower() + '_rows')
        assert rows.reported_count == (3 if kind == 'RIGU' else 1)
        assert np.isfinite(rows.delta).all() and np.isfinite(rows.weights).all()
        assert np.isfinite(rows.design).all()


def test_extreme_cell_without_adp_pairs_is_accepted():
    text = probe.micro().replace('90 90 90', '40 40 40', 1)
    assert refinement(text=text).ls.rigu_rows.reported_count == 0


@pytest.mark.parametrize('angles', ['90 90 90', '75 105 80'])
@pytest.mark.parametrize('sign', [1, -1])
@pytest.mark.parametrize('angle', [0, .299, .301])
def test_reference_direction_boundary(angles, sign, angle):
    text = probe.micro().replace('90 90 90', angles, 1)
    r = refinement('RIGU C1 C2', text=text)
    xs = r.model.xray_structure
    v = np.array([23., 37., 41.]); v /= np.linalg.norm(v)
    perpendicular = np.cross(v, [1., 0., 0.]); perpendicular /= np.linalg.norm(perpendicular)
    direction = sign * v * np.cos(np.radians(angle)) + perpendicular * np.sin(np.radians(angle))
    origin = np.array(xs.scatterers()[0].site)
    delta = xs.unit_cell().fractionalize(tuple(1.45 * direction))
    xs.scatterers()[1].site = tuple(origin + np.array(delta))
    if angle < .3:
        with pytest.raises(ValueError, match='C1-C2 is within 0.3 degrees'):
            restraints.evaluate_rigu(r.model.rigu_restraints, xs, r.reparametrisation)
    else:
        rows = restraints.evaluate_rigu(r.model.rigu_restraints, xs, r.reparametrisation)
        assert np.isfinite(rows.delta).all() and np.isfinite(rows.design).all()


def test_bind_between_positive_parts_selects_rigu_pairs():
    text = (probe.micro().replace('C1 1 ', 'PART 1\nC1 1 ', 1)
            .replace('C2 1 ', 'PART 2\nC2 1 ', 1)
            .replace('C3 1 ', 'PART 0\nC3 1 ', 1))
    assert refinement('RIGU C1 C2', text=text).ls.rigu_rows.reported_count == 0
    named = refinement('BIND 1 2\nRIGU C1 C2', text=text)
    assert named.ls.rigu_rows.reported_count == 3
    assert -named.ls.rigu_rows.delta == pytest.approx([-.0030, .0014, .0001], abs=.00005)
    assert 1 / np.sqrt(named.ls.rigu_rows.reporting_weights) == pytest.approx(
        [.0070, .0121, .0211], abs=.00006)
    global_r = refinement('BIND 1 2\nRIGU', text=text)
    pairs = {tuple(a.index + 1 for a in item.atoms): item.order
             for item in global_r.model.rigu_restraints}
    assert pairs == {(1, 2): 1, (2, 3): 1, (3, 4): 1, (3, 5): 1,
                     (4, 5): 1, (1, 3): 2, (2, 4): 2, (2, 5): 2}
    assert global_r.ls.rigu_rows.reported_count == 24


@pytest.mark.parametrize('first, third, skipped', [
    ('C', 'C', set()),
    ('S', 'O', {(0, 1), (0, 2)}),     # S-C 10, S...O 8 (1,3)
    ('P', 'O', {(0, 1)}),             # P-C 9, P...O 7 (1,3)
    ('SI', 'C', {(0, 1), (0, 2)}),    # Si-C 8 (Si's larger radius also bonds C3)
    ('CL', 'S', {(0, 1), (1, 2)}),    # Cl-C 11, C-S 10, Cl...S 1
])
def test_zz_left_out_for_atomic_number_difference_of_eight(first, third, skipped):
    # decisions D72: shelxl counts only xz and yz when |Z_A - Z_B| >= 8.
    base = probe.micro().replace('SFAC C', 'SFAC C S O P SI CL').replace('UNIT 12', 'UNIT 10 1 1 1 1 1')
    elements = ['C', 'S', 'O', 'P', 'SI', 'CL']
    text = base.replace('\nC1 1 ', '\nC1 %d ' % (elements.index(first)+1))
    text = text.replace('\nC3 1 ', '\nC3 %d ' % (elements.index(third)+1))
    command = 'RIGU .01 .02 C1 C2 C3'
    carbon = refinement(command, text=base)
    r = refinement(command, text=text)
    def by_pair(refinement_, kind):
        rows = getattr(refinement_.ls.rigu_rows, kind)
        out, start = {}, 0
        for item in refinement_.model.rigu_restraints:
            n = 2 if item.skip_zz else 3
            out[tuple(a.index for a in item.atoms)] = rows[start:start+n]
            start += n
        assert start == len(rows)
        return out
    assert {tuple(a.index for a in item.atoms): item.skip_zz
            for item in r.model.rigu_restraints} == {
        key: key in skipped for key in [(0, 1), (1, 2), (0, 2)]}
    assert r.ls.rigu_rows.reported_count == 9 - len(skipped)
    # values, derivatives and both weights: the zz row goes, xz and yz keep s*f**2 and s*f**3.
    # A larger covalent radius can turn a 1,3 pair into a bond (s2 -> s1); f is unchanged,
    # so the weights then scale by (s_carbon / s)**2.
    s_carbon = {tuple(a.index for a in i.atoms): i.sigma for i in carbon.model.rigu_restraints}
    s_now = {tuple(a.index for a in i.atoms): i.sigma for i in r.model.rigu_restraints}
    for kind in ('delta', 'design', 'weights', 'reporting_weights'):
        expected, actual = by_pair(carbon, kind), by_pair(r, kind)
        for key in expected:
            want = expected[key][1:] if key in skipped else expected[key]
            if kind.endswith('weights'):
                want = np.asarray(want) * (s_carbon[key] / s_now[key])**2
            assert actual[key] == pytest.approx(want)
    # DELU (the same bond-direction projection as zz) keeps every pair
    delu_carbon = refinement('DELU .01 .02 C1 C2 C3', text=base)
    delu = refinement('DELU .01 .02 C1 C2 C3', text=text)
    assert delu.ls.delu_rows.reported_count == delu_carbon.ls.delu_rows.reported_count == 3


def test_display_rows_are_the_evaluated_rigu_rows():
    r = refinement('RIGU .01 .02 C1 C2')
    rows = [row for row in r.display_rows() if row.kind == 'RIGU']
    assert rows == list(r.ls.rigu_rows.display_rows)
    assert [row.group for row in rows] == [1, 2, 3]


def test_rigu_different_elements_warn_about_unverified_order(tmp_path):
    from takanawa import job
    import io
    text = (probe.micro().replace('SFAC C', 'SFAC C S').replace('UNIT 12', 'UNIT 11 1')
            .replace('\nC1 1 ', '\nC1 2 '))
    r = refinement('RIGU .01 .02 C1 C2 C3', text=text)
    stream = io.StringIO()
    out = job.Listing(tmp_path/'t.lst', stream)
    tables = job._RestraintTables(out)
    tables.configure(r.model.ins, r.model.xray_structure)
    out.flush_early()       # the warnings of the reading are on the terminal after `Read instructions and data`
    out.close()
    assert 'DELU/RIGU restraint table order may differ from SHELXL' in stream.getvalue()


def test_twofold_special_rigu_independent_u_derivatives():
    import re
    text = probe.micro().replace('LATT 1', 'LATT 1\nSYMM -x,y,-z')
    text = re.sub(r'^(C1 1) \S+ \S+ \S+', r'\1 0 .133333333 0', text, flags=re.M)
    text = re.sub(r'^(C2 1) \S+ \S+ \S+', r'\1 .1 .133333333 .02', text, flags=re.M)
    r = refinement('RIGU C1 C2', text=text)
    xs, rp = r.model.xray_structure, r.reparametrisation
    rows = restraints.evaluate_rigu(r.model.rigu_restraints, xs, rp)
    assert rows.reported_count == 3
    jac = rp.jacobian_transpose_matching_grad_fc().as_dense_matrix().as_numpy_array()
    refs = r.model.rigu_restraints[0].atoms
    originals = [np.array(xs.scatterers()[ref.index].u_star) for ref in refs]
    for k in range(rows.design.shape[1]):
        directions = [jac[k, xs.parameter_map()[ref.index].u_aniso:][:6] for ref in refs]
        values = []
        for sign in (1, -1):
            for ref, original, direction in zip(refs, originals, directions):
                xs.scatterers()[ref.index].u_star = tuple(original + sign*1e-8*direction)
            values.append(restraints.evaluate_rigu(r.model.rigu_restraints, xs, rp).delta.copy())
        for ref, original in zip(refs, originals):
            xs.scatterers()[ref.index].u_star = tuple(original)
        assert rows.design[:, k] == pytest.approx(-(values[0]-values[1])/2e-8, abs=2e-7)


def test_twofold_special_rigu_with_part_one_hydrogen_rejected():
    import re
    text = (probe.micro().replace('LATT 1', 'LATT 1\nSYMM -x,y,-z')
            .replace('SFAC C', 'SFAC C H').replace('UNIT 12', 'UNIT 12 1')
            .replace('DISP C 0 0 0', 'DISP C 0 0 0\nDISP H 0 0 0')
            .replace('HKLF 4', 'PART 1\nH1 2 .3 .3 .3 11 .05\nPART 0\nHKLF 4'))
    text = re.sub(r'^(C1 1) \S+ \S+ \S+', r'\1 0 .133333333 0', text, flags=re.M)
    # (C1 in a pair: C2 moved next to it)
    text = re.sub(r'^(C2 1) \S+ \S+ \S+', r'\1 0.1 .133333333 0', text, flags=re.M)
    with pytest.raises(ShelxError, match='Unverified RIGU special position for C1'):
        refinement('RIGU C1 C2 H1', text=text)
