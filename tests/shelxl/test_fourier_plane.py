"""SHELXL's reciprocal-index limits apply to the Fourier plane (qpeaks.md §19)."""

import numpy as np
import pytest
from cctbx.array_family import flex

from takanawa import fourier
from takanawa.dev import fourier_check as fc, fcf_check, shelxl
from takanawa.shelx import build

import groups_synth as gs

pytestmark = [
    pytest.mark.shelxl,
    pytest.mark.slow,
    pytest.mark.skipif(shelxl.find() is None, reason="shelxl not installed"),
]


@pytest.mark.parametrize("symbol,seed,axis,rotate_observations,limited", [
    ("P 4", 20261022, 3, False, True),
    ("P 4", 20261022, 3, True, True),
    ("P 4", 20261022, 1, False, False),
    ("P 63/m m c", 20261027, 1, False, False),
    ("P 63/m m c", 20261027, 3, False, True),
    ("P 2 3", 20261025, 3, False, True),
    ("P -1", 20261024, 3, False, False),
])
def test_representative_limits_follow_the_plane_and_not_the_input_setting(
        tmp_path, symbol, seed, axis, rotate_observations, limited):
    ins, hkl = gs.case(symbol, seed, special=False)
    ins = shelxl.edited(ins, drop={"FMAP", "GRID"},
                        add=["FMAP 2 %d 24" % axis, "GRID -4 -2 -2 4 2 2"])
    if rotate_observations:
        # A symmetry operation changes the measured indices, including signs,
        # while SHELXL's class representatives and Fourier plane stay fixed.
        lines = []
        for line in hkl.splitlines():
            h, k, l = [int(line[j:j + 4]) for j in (0, 4, 8)]
            lines.append("%4d%4d%4d" % (k, -h, l) + line[12:])
        hkl = "\n".join(lines) + "\n"
    (tmp_path / "x.ins").write_text(ins)
    (tmp_path / "x.hkl").write_text(hkl)
    shelxl.run(tmp_path, "x", flags=("-t1",), mem="2g")
    res, listing = [(tmp_path / ("x." + suffix)).read_text() for suffix in ("res", "lst")]
    assert any(line.strip() == "END" for line in res.splitlines()) and fc.q_lines(res)
    xs = build.build(res).xray_structure
    grid = fc.printed_grid(listing)
    fcf = (tmp_path / "x.fcf").read_text()
    m = fc.FcfMap(fcf, xs, grid, fc.operators_of(ins))
    reported = fc.rem_peak(res)
    for sign, expected in ((1, reported[0]), (-1, reported[1])):
        actual = fourier.find_extremum(m.values, grid, sign)
        assert abs(actual.height - expected) <= fc.height_tolerance(expected)
    # Use the comparison tool's existing absolute allowance for the printed
    # LIST 6 coefficients as well as the REM rounding.
    assert fourier.sigma_level(m.values) == pytest.approx(reported[2], abs=fc.SIGMA_ABSOLUTE)
    # The two listing lines as the product reports them (interpolated, after the special
    # position step), taken over from stage1/map-extrema (4878467, findings/map-extrema.md):
    # both lines must be there, and the heights agree to the printed 0.02.  This isolates the
    # plane representation, not the position (the P63/mmc layer-a control has a known
    # coordinate mismatch, findings/map-extrema.md).
    listed = fc.parse(listing)
    assert set(listed) == {"Highest peak", "Deepest hole"}
    lines = m.lines()
    for kind, line in listed.items():
        assert abs(lines[kind].height - line.height) <= 0.02

    rows = fcf_check.read(fcf).rows
    indices = flex.miller_index([r.hkl for r in rows])
    f0 = np.array([r.values["fc"] * np.exp(1j * np.radians(r.values["phase"])) for r in rows])
    coefficient = fourier.coefficients([r.values["fo2"] for r in rows],
                                       [r.values["sigma"] for r in rows], f0)
    h, data = fourier.p1_coefficients(indices, coefficient, xs.crystal_symmetry())
    assert (len(h) > len(m.h)) is limited
    if limited:
        # The old unrestricted sum must disagree, so the test detects a missing limit.
        data = fourier.layer_axial(h, data, grid, fc.operators_of(ins))
        data = fourier.twisted(h, data, grid)
        unrestricted = fourier.density_on_grid(h, data, m.volume, grid)
        assert abs(fourier.sigma_level(unrestricted) - reported[2]) > 0.0005
