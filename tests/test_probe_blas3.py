"""Independent checks of the measurement probe's separable-scale algebra."""

import importlib.util
from pathlib import Path

import numpy as np
from cctbx.array_family import flex
from scitbx.lstbx import normal_eqns
import pytest

SCRIPT = Path(__file__).parents[1] / "scripts/dev/probe_blas3_design.py"
SPEC = importlib.util.spec_from_file_location("probe_blas3_design", SCRIPT)
probe = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(probe)


@pytest.mark.parametrize("block", [1, 13, 91])
def test_separable_scale_matches_smtbx_with_large_residuals(block):
    rng = np.random.default_rng(20261025)
    design = rng.normal(size=(91, 7))
    yc = np.exp(rng.normal(size=91))
    yo = 2.3 * yc + rng.normal(size=91)
    w = np.exp(rng.normal(size=91))
    engine = normal_eqns.non_linear_ls_with_separable_scale_factor_BLAS_2(7)
    engine.add_equations(flex.double(yc), flex.double(design),
                         flex.double(yo), flex.double(w))
    engine.finalise()
    blocks = ((start, design[start:start + block], None, yc[start:start + block])
              for start in range(0, len(yc), block))
    normal, rhs, k = probe.normal_sums(blocks, yo, w)
    np.testing.assert_allclose(normal, probe.unpack(engine.normal_matrix_packed_u()),
                               rtol=2e-13, atol=2e-14)
    np.testing.assert_allclose(rhs, probe.np_array(engine.opposite_of_gradient()),
                               rtol=2e-13, atol=2e-14)
    assert k == pytest.approx(engine.optimal_scale_factor(), rel=2e-14)


def test_regularization_is_applied_after_origin_terms():
    from takanawa.refine import _regularize_unidentifiable_columns

    eq = normal_eqns.linear_ls(3)
    packed = eq.normal_matrix_packed_u()
    packed += flex.double([4, 0, 0, 9, 0, 0])
    rhs = eq.right_hand_side()
    rhs += flex.double([2, 3, 7])
    assert _regularize_unidentifiable_columns(packed, rhs) == (2,)
    eq.solve()
    np.testing.assert_allclose(probe.np_array(eq.solution()), [0.5, 1 / 3, 0])
