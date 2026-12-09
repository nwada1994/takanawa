"""The normal-equation weight 1/sigma_eff^2, sigma_eff = max(sigma', |delta|/100), of the six restraints.

R and the restrained GooF keep 1/sigma'^2 (docs/findings/restraint-weight-rule.md).
"""
import numpy as np
import pytest
from takanawa import restraints
from test_distance_restraints import probe, refinement

BIG_U = probe.micro().replace('0.025000 0.035000 =\n 0.045000 0.002000 0.003000 -0.001000',
                              '0.450000 0.450000 =\n 0.450000 0.000000 0.000000 0.000000')

# command, rows attribute, sigma' of every row, text
CASES = [
    ('DFIX 1.95 .002 C1 C2', 'native_rows', .002, None),
    ('DANG 3.05 .002 C1 C3', 'native_rows', .002, None),
    ('CHIV 0.5 .002 C3', 'chiv_rows', .002, None),
    ('FLAT .001 C1 C2 C3 C4', 'flat_rows', .001, None),
    ('DELU .001 .001 C1 C2', 'delu_rows', .001, BIG_U),
]


def weights_of(command, name, text=None):
    r = refinement(command, text=text)
    return getattr(r.ls, name)


@pytest.mark.parametrize(('command', 'name', 'sigma', 'text'), CASES)
def test_rule_acts_when_delta_exceeds_100_sigma(command, name, sigma, text):
    rows = weights_of(command, name, text)
    assert rows.reported_count == len(rows.delta) >= 1
    assert np.all(np.abs(rows.delta) > 100 * sigma)
    assert rows.weights == pytest.approx(1 / (np.abs(rows.delta) / 100) ** 2)
    assert rows.reporting_weights == pytest.approx(np.full(len(rows.delta), 1 / sigma ** 2))
    assert rows.sum_z2 == pytest.approx(np.sum(rows.delta ** 2) / sigma ** 2)
    assert [d.sigma for d in rows.display_rows][0] == sigma


@pytest.mark.parametrize(('command', 'name', 'sigma', 'text'), [
    ('DFIX 1.6 .02 C1 C2', 'native_rows', .02, None),
    ('DANG 3.05 .02 C1 C3', 'native_rows', .02, None),
    ('CHIV 0.5 .1 C3', 'chiv_rows', .1, None),
    ('FLAT .1 C1 C2 C3 C4', 'flat_rows', .1, None),
    ('DELU .01 .01 C1 C2', 'delu_rows', .01, None),
])
def test_rule_does_not_act_below_100_sigma(command, name, sigma, text):
    rows = weights_of(command, name, text)
    assert len(rows.delta) >= 1
    assert np.all(np.abs(rows.delta) < 100 * sigma)
    assert rows.weights == pytest.approx(np.full(len(rows.delta), 1 / sigma ** 2))
    assert rows.reporting_weights == pytest.approx(rows.weights)


BOUNDARY = [
    ('DFIX %s .002 C1 C2', 'native_rows'),
    ('DANG %s .002 C1 C3', 'native_rows'),
    ('CHIV %s .002 C3', 'chiv_rows'),
]


@pytest.mark.parametrize(('template', 'name'), BOUNDARY)
@pytest.mark.parametrize('ratio', [.99, 1.01])
def test_switch_at_100_sigma(template, name, ratio):
    # |delta| = ratio * 100 sigma' (sigma' .002, so .198 and .202): the weight changes side at 100 sigma' exactly
    sigma = .002
    base = weights_of(template % '0.5', name)
    value = .5 - base.delta[0]           # delta = target - value
    rows = weights_of(template % ('%.6f' % (value + ratio * 100 * sigma)), name)
    delta = abs(rows.delta[0])
    assert delta == pytest.approx(ratio * 100 * sigma, abs=1e-6)
    expected = sigma if ratio < 1 else delta / 100
    assert rows.weights[0] == pytest.approx(1 / expected ** 2, rel=1e-5)
    assert rows.reporting_weights[0] == pytest.approx(1 / sigma ** 2)


def test_dfix_values():
    # the micro bond C1-C2 is 1.45: delta .5, sigma_eff .005
    rows = weights_of('DFIX 1.95 .002 C1 C2', 'native_rows')
    assert rows.delta[0] == pytest.approx(.5, abs=1e-6)
    assert rows.weights[0] == pytest.approx(1 / .005 ** 2, rel=1e-5)
    assert rows.reporting_weights[0] == pytest.approx(1 / .002 ** 2)


def test_delu_floor_and_value():
    # sigma 0 is raised to the floor .001; the rule then acts on a large difference of the U along the bond
    rows = weights_of('DELU 0 0 C1 C2', 'delu_rows', BIG_U)
    assert rows.display_rows[0].sigma == .001
    assert rows.reporting_weights[0] == pytest.approx(1 / .001 ** 2)
    assert rows.weights[0] == pytest.approx(1 / (abs(rows.delta[0]) / 100) ** 2)


@pytest.mark.parametrize(('line', 'active'), [('DFIX -1.6 .001 C1 C2', True), ('DFIX -1.3 .001 C1 C2', False)])
def test_negative_dfix_rule_only_on_active_rows(line, active):
    rows = weights_of(line, 'native_rows')
    assert len(rows.delta) == active
    if active:
        assert rows.delta[0] == pytest.approx(.15, abs=1e-6)
        assert rows.weights[0] == pytest.approx(1 / .0015 ** 2, rel=1e-5)
        assert rows.reporting_weights[0] == pytest.approx(1 / .001 ** 2)


def test_free_variable_target_uses_the_value_at_the_cycle():
    # DFIX with a free-variable target: delta = target - distance at this cycle, from the free variable's value
    text = probe.micro().replace('FVAR .8', 'FVAR .8 1.95')
    rows = weights_of('DFIX 21 .002 C1 C2', 'native_rows', text)
    assert rows.delta[0] == pytest.approx(.5, abs=1e-6)
    assert rows.weights[0] == pytest.approx(1 / .005 ** 2, rel=1e-5)


def test_sadi_rule_is_per_pair_and_the_factor_2_over_m_stays_outside():
    # distances C1-C2 1.450, C2-C3 1.4534, C3-C4 1.2668: deltas .0034, .1866, .1834 (m = 3)
    sigma = .0015
    rows = weights_of('SADI %g C1 C2 C2 C3 C3 C4' % sigma, 'sadi_rows')
    assert len(rows.delta) == 3
    effective = np.maximum(sigma, np.abs(rows.delta) / 100)
    assert effective[0] == sigma and effective[1] > sigma and effective[2] > sigma
    assert rows.weights == pytest.approx((2 / 3) / effective ** 2)
    assert rows.reporting_weights == pytest.approx(np.full(3, 1 / sigma ** 2))
    assert rows.sum_z2 == pytest.approx(np.sum(rows.delta ** 2) / sigma ** 2)


def test_sadi_two_distances_use_the_difference_itself():
    # two distances: one row, delta = d_2 - d_1 (not the deviation from the mean)
    rows = weights_of('SADI .0005 C1 C2 C1 C3', 'sadi_rows')
    assert abs(rows.delta[0]) == pytest.approx(1.1063, abs=1e-3)
    assert rows.weights[0] == pytest.approx(1 / (abs(rows.delta[0]) / 100) ** 2)


def test_effective_sigma_function():
    assert restraints.effective_sigma(.002, .5) == pytest.approx(.005)
    assert restraints.effective_sigma(.002, -.5) == pytest.approx(.005)
    assert restraints.effective_sigma(.02, .5) == .02
    assert restraints.effective_sigma(.002, .2) == .002        # exactly 100 sigma: both agree
