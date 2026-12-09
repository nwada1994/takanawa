"""A finite Fourier box can have nonzero mean (spec §8.6; qpeaks.md §18)."""

import numpy as np
import pytest

from takanawa import fourier
from takanawa.dev import fourier_check as fc, shelxl
from takanawa.shelx import build

import groups_synth as gs

pytestmark = [
    pytest.mark.shelxl,
    pytest.mark.slow,
    pytest.mark.skipif(shelxl.find() is None, reason="shelxl not installed"),
]


def test_one_sigma_removes_the_nonzero_mean_of_a_finite_box(tmp_path):
    ins, hkl = gs.case("P 3", 20261023, special=False)
    ins = shelxl.edited(ins, drop={"FMAP", "GRID"},
                        add=["FMAP 2 3 24", "GRID -4 -2 -2 4 2 2"])
    (tmp_path / "x.ins").write_text(ins)
    (tmp_path / "x.hkl").write_text(hkl)
    shelxl.run(tmp_path, "x", flags=("-t1",), mem="2g")
    res = (tmp_path / "x.res").read_text()
    assert any(line.strip() == "END" for line in res.splitlines()) and fc.q_lines(res)
    xs = build.build(res).xray_structure
    grid = fc.printed_grid((tmp_path / "x.lst").read_text())
    m = fc.FcfMap((tmp_path / "x.fcf").read_text(), xs, grid, fc.operators_of(ins))
    interior = m.values[1:-1, 1:-1, 1:-1]
    reported = fc.rem_peak(res)[2]
    assert abs(interior.mean()) > 0.009
    assert fourier.sigma_level(m.values) == pytest.approx(reported, abs=0.0005)
    # This input distinguishes the two formulae in SHELXL's printed precision.
    assert abs(np.sqrt(np.mean(interior ** 2)) - reported) > 0.0005
