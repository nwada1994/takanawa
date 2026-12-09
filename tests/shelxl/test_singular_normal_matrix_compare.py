"""A free H placed on a mirror keeps SHELXL's parameter count and finite output."""

from fractions import Fraction

import numpy as np
import pytest

import placed_synth
from takanawa.dev import shelxl
from takanawa.shelx import insfile
from test_stop_read import run_both

pytestmark = [pytest.mark.shelxl,
              pytest.mark.skipif(shelxl.find() is None, reason="shelxl not installed")]


@pytest.mark.parametrize("origin", [0, Fraction(1, 4), Fraction(1, 6)])
def test_mirror_placement_has_finite_output_without_losing_parameters(tmp_path, origin):
    text, hkl = placed_synth.mirror_case(origin=origin, cycles=1)
    result = run_both(tmp_path, text, hkl)
    for program in ("shelxl", "takanawa"):
        output = result[program]
        assert output["code"] == 0
        assert output["stars"] == []
        listing = shelxl.read_listing(output["lst"])
        assert listing.n_parameters == 10
        assert np.isfinite([listing.r1_all, listing.wr2, listing.goof]).all()
        atoms = insfile.read(output["res"]).atoms
        assert len(atoms) == 3
        assert {atom.name for atom in atoms} == {"C1", "C2", "H1"}
        assert all(np.isfinite([c.written for c in atom.site]).all() for atom in atoms)
    # D-50 permits different finite trajectories from the symmetry point.  This
    # checks finiteness and parameter retention, not off-plane convergence.
