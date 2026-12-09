"""The inversion twin BLAS-3 equations agree with smtbx's native equations."""
from pathlib import Path
import sys

import numpy as np
import pytest
from cctbx import sgtbx, xray
from smtbx.refinement import constraints, least_squares

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'scripts/dev'))
from probe_twin_synth import case
import probe_i28_scale as base
from takanawa.normal_eqns import data_normal_equations
from takanawa.refine import Refinement
from takanawa.twin import integer_components
from takanawa.shelx import build


@pytest.mark.parametrize('refined', [False, True])
@pytest.mark.parametrize('laws', [
    [(-1, 0, 0, 0, -1, 0, 0, 0, -1)],
    [(0, -1, 0, 1, -1, 0, 0, 0, 1)],
    [(0, -1, 0, 1, -1, 0, 0, 0, 1), (-1, 1, 0, -1, 0, 0, 0, 0, 1)],
])
def test_twin_equations_match_native(refined, laws):
    ins, hkl = case(79, .3)
    plain = base.refinement(ins.replace('TWIN\nBASF 0.2\n', ''), hkl)
    components = tuple(xray.twin_component(sgtbx.rot_mx(law), .2, refined) for law in laws)
    rp = constraints.reparametrisation(plain.model.xray_structure, plain.constraints,
                                       plain.connectivity, twin_fractions=components)
    obs = plain.fo_sq.as_xray_observations(twin_components=components)
    ls = least_squares.crystallographic_ls_class()(obs, rp, may_parallelise=False)
    for _ in range(30):
        ls.build_up(objective_only=True)
    ls.build_up(objective_only=False)
    expected_normal = np.asarray(ls.normal_matrix_packed_u()).copy()
    expected_rhs = np.asarray(ls.opposite_of_gradient()).copy()
    ls.build_up(objective_only=True)
    normal, rhs = data_normal_equations(ls)
    np.testing.assert_allclose(np.asarray(normal), expected_normal, atol=1e-10, rtol=1e-10)
    np.testing.assert_allclose(np.asarray(rhs), expected_rhs, atol=1e-10, rtol=1e-10)


def test_cycle_reports_each_refined_twin_fraction():
    ins, hkl = case(79, .3)
    plain = base.refinement(ins.replace('TWIN\nBASF 0.2\n', ''), hkl)
    components = integer_components((0, -1, 0, 1, -1, 0, 0, 0, 1), 3, [.2, .3])
    refinement = Refinement(plain.model, plain.fo_sq, twin_components=components,
                            may_parallelise=False)
    refinement.evaluate()
    refinement.run(1)
    cycle = refinement.cycles[0]
    assert [row[0] for row in cycle.basf_rows] == [2, 3]
    assert cycle.basf_row == cycle.basf_rows[0]
    assert [row[1] for row in cycle.basf_rows] == [component.value for component in components]


def test_sump_can_reference_two_twin_fractions_in_internal_model():
    ins, hkl = case(79, .3)
    ins = ins.replace('TWIN\nBASF 0.2\n',
                      'SUMP 0.5 0.05 1 2 1 3\nTWIN 0 -1 0 1 -1 0 0 0 1 3\nBASF 0.2 0.3\n')
    plain = base.refinement(ins.replace('SUMP 0.5 0.05 1 2 1 3\n', ''), hkl)
    components = integer_components((0, -1, 0, 1, -1, 0, 0, 0, 1), 3, [.2, .3])
    refinement = Refinement(build.build(ins), plain.fo_sq, twin_components=components,
                            may_parallelise=False)
    assert refinement.restraint_variables()[2] == .2
    assert refinement.restraint_variables()[3] == .3
    gradients = refinement.restraint_variable_gradients()
    for number, component in zip((2, 3), components):
        assert gradients[number][component.grad_index] == 1
        assert np.count_nonzero(gradients[number]) == 1
    refinement.evaluate()
    refinement.run(1)


def test_negative_twin_su_uses_union_of_ordinary_components():
    ins, hkl = case(79, .3)
    ins = ins.replace('TWIN\nBASF 0.2',
                      'TWIN 0 1 0 1 0 0 0 0 -1 -4\nBASF 0.15 0.15 0.15')
    plain = base.refinement(ins, hkl)
    components = integer_components((0, 1, 0, 1, 0, 0, 0, 0, -1), -4, [.15] * 3)
    refinement = Refinement(plain.model, plain.fo_sq, twin_components=components,
                            may_parallelise=False)
    n = refinement.fo_sq.size()
    assert n == 351
    expected = ((n - refinement.reparametrisation.n_independents)
                / (268 - refinement.n_parameters)) ** .5
    assert refinement.su_scale() == pytest.approx(expected)


def test_fixed_three_component_su_counts_all_transformed_indices():
    ins, hkl = case(79, .3)
    ins = ins.replace('6.308 8.146 6.466 90.0 90.0 90.0',
                      '6.308 6.308 6.466 90.0 90.0 60.0').replace('LATT -1', 'LATT 1')
    ins = '\n'.join(line for line in ins.split('\n') if not line.startswith('SYMM '))
    ins = ins.replace('TWIN\nBASF 0.2', 'TWIN 0 -1 0 1 -1 0 0 0 1 3')
    plain = base.refinement(ins, hkl)
    components = integer_components((0, -1, 0, 1, -1, 0, 0, 0, 1), 3)
    refinement = Refinement(plain.model, plain.fo_sq, twin_components=components,
                            may_parallelise=False)
    n = refinement.fo_sq.size()
    expected = ((n - refinement.reparametrisation.n_independents)
                / (555 - refinement.n_parameters)) ** .5
    assert refinement.su_scale() == pytest.approx(expected)
