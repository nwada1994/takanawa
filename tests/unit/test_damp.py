"""DAMP as the normal equations use it (docs/findings/damp.md): the diagonal is multiplied by
1 + damp/1000, the damp is the value the input writes, and a missing Refinement default is
SHELXL's (damp 0.7, limse 15)."""

import numpy as np
import pytest
from scitbx.lstbx import normal_eqns_solving

from takanawa import job, reflections
from takanawa.refine import Refinement
from takanawa.shelx import build

from test_build import RES
from test_job import write_hkl


@pytest.fixture
def damping_steps(monkeypatch):
    """Each damping step of the cycles run in a test: (damping_value, diagonal before, after)."""
    seen = []

    class Recording(normal_eqns_solving.naive_iterations_with_damping_and_shift_limit):
        def do_damping(self, value):
            normal = self.non_linear_ls.normal_matrix_packed_u()
            before = np.array(normal.matrix_packed_u_diagonal().as_numpy_array())
            super().do_damping(value)
            after = np.array(normal.matrix_packed_u_diagonal().as_numpy_array())
            seen.append((value, before, after))

    monkeypatch.setattr(normal_eqns_solving, "naive_iterations_with_damping_and_shift_limit",
                        Recording)
    return seen


def _model_and_data(tmp_path):
    true_res = RES.replace("WGHT 0.05 1.2", "WGHT 0")
    write_hkl(build.build(true_res), tmp_path / "x.hkl")
    model = build.build(true_res)
    raw = reflections.read_hklf4((tmp_path / "x.hkl").read_text(),
                                 model.xray_structure.crystal_symmetry())
    fo, _ = reflections.prepare(raw, model.wavelength)
    return model, fo


def test_a_refinement_without_damping_argument_uses_shelxl_defaults(tmp_path):
    model, fo = _model_and_data(tmp_path)
    r = Refinement(model, fo)
    assert (r.damping, r.limse) == (0.7, 15.0)


@pytest.mark.parametrize("damp", [0.0, 0.7, 5.0, 100.0])
def test_the_diagonal_is_multiplied_by_one_plus_damp_over_1000(tmp_path, damping_steps, damp):
    model, fo = _model_and_data(tmp_path)
    Refinement(model, fo, damping=damp).cycle()
    (value, before, after), = damping_steps
    assert value == pytest.approx(damp / 1000, rel=1e-12)
    assert np.allclose(after, (1 + damp / 1000) * before, rtol=1e-12, atol=0)


@pytest.mark.parametrize("line, damp", [
    ("", 0.7),                 # no DAMP line: the default of insfile.py
    ("DAMP", 0.7),             # no numbers
    ("DAMP 5", 5.0),           # limse left out
    ("DAMP 0 15", 0.0),
])
def test_the_damp_of_the_input_reaches_the_diagonal_in_its_units(tmp_path, damping_steps,
                                                                 line, damp):
    # .ins -> job.refine_files -> Refinement -> the diagonal of the normal equations
    true_res = RES.replace("WGHT 0.05 1.2", "WGHT 0")
    if line:
        true_res = true_res.replace("FVAR 1.0 0.7", line + "\nFVAR 1.0 0.7")
    write_hkl(build.build(true_res), tmp_path / "x.hkl")
    (tmp_path / "x.ins").write_text(true_res)
    job.refine_files(tmp_path / "x.ins", n_cycles=1)
    (value, before, after), = damping_steps
    assert value == pytest.approx(damp / 1000, rel=1e-12)
    assert np.allclose(after, (1 + damp / 1000) * before, rtol=1e-12, atol=0)
