"""Analytic maps distinguish extremum ranking and snapping heights (qpeaks.md §21).

The constant SFAC and Gaussian coefficients are specified here, independently of
SHELXL's internal scattering tables and of the deposited structures.
"""

import io

import numpy as np
import pytest
from cctbx import crystal, miller
from cctbx.array_family import flex

from takanawa import fourier
from takanawa.dev import fourier_check as fc, shelxl
from takanawa.shelx import build

pytestmark = [
    pytest.mark.shelxl,
    pytest.mark.slow,
    pytest.mark.skipif(shelxl.find() is None, reason="shelxl not installed"),
]


def _input(case):
    special = case != "order"
    cs = crystal.symmetry(unit_cell=(4, 4, 4, 90, 90, 90),
                          space_group_symbol="P -1" if special else "P 1")
    reflections = miller.build_set(cs, anomalous_flag=False, d_min=0.25)
    h = np.asarray(reflections.indices(), dtype=float)
    gauss = np.exp(-2 * np.pi ** 2 * 0.12 ** 2 * np.asarray(reflections.d_star_sq().data()))
    centres = [(0.5, 0.5, 0.5)] if special else [(0.2, 0.2, 0.2), (0.41, 0.41, 0.41)]
    amplitudes = [-0.5 if case == "special_hole" else 0.5] if special else [0.5, 0.58]
    delta = sum(a * gauss * np.cos(2 * np.pi * h @ np.asarray(c))
                for a, c in zip(amplitudes, centres))
    observed = miller.array(reflections, flex.double((100.0 + delta) ** 2),
                            flex.double(reflections.size(), 0.01))
    observed.set_observation_type_xray_intensity()
    buffer = io.StringIO()
    observed.export_as_shelx_hklf(file_object=buffer, normalise_if_format_overflow=False)
    start = -2 if special else 0
    ins = """TITL analytic Gaussian extremum control
CELL 0.20000 4 4 4 90 90 90
ZERR 1 0.001 0.001 0.001 0 0 0
LATT %d
SFAC C 100 0 0 0 0 0 0 0 0 0 0 0 0.7 12
UNIT 1
L.S. 0
WGHT 0 0
FVAR 1
C1 1 0 0 0 11 10
FMAP 2 3 53
GRID %d %d %d 2 2 2
PLAN 10
HKLF 4
END
""" % (1 if special else -1, start, start, start)
    # Only geometry is needed by the FCF reconstruction; long SFAC is stage 4.
    geometry = ins.replace("SFAC C 100 0 0 0 0 0 0 0 0 0 0 0 0.7 12", "SFAC C")
    model = build.build(geometry)
    grid = fourier.settings(model.ins).explicit
    return ins, buffer.getvalue(), model.xray_structure, grid


@pytest.mark.parametrize("case", ["order", "special", "special_hole"])
def test_extremum_is_chosen_after_interpolation_and_keeps_its_height(case, tmp_path):
    ins, hkl, xs, grid = _input(case)
    (tmp_path / "x.ins").write_text(ins)
    (tmp_path / "x.hkl").write_text(hkl)
    shelxl.run(tmp_path, "x", flags=("-t1",), mem="2g")
    res = (tmp_path / "x.res").read_text()
    listing = (tmp_path / "x.lst").read_text()
    # These long-SFAC, zero-WGHT controls produce a completed .res without an
    # END line.  Check the map output directly rather than treating Q atoms in
    # arbitrary input as difference peaks.
    assert "\nHKLF 4\n" in res and "\nQ1 " in res
    assert fc.rem_peak(res) is not None and fc.parse(listing)
    m = fc.FcfMap((tmp_path / "x.fcf").read_text(), xs, grid, fc.operators_of(ins))
    sign = -1 if case == "special_hole" else 1
    kind = "Deepest hole" if sign < 0 else "Highest peak"
    actual = m.lines()[kind]
    reported = fc.parse(listing)[kind]
    expected = fc.rem_peak(res)[1 if sign < 0 else 0]
    assert actual.height == pytest.approx(expected, abs=0.002)  # two printed REM units
    assert fourier.image_distances(actual.frac, [reported.frac], xs.space_group(),
                                   xs.unit_cell())[0] < 0.001
    assert actual.atom == reported.atom
    node_peak = fourier.find_extremum(m.values, grid, sign)
    if case == "order":
        assert xs.unit_cell().distance(node_peak.frac, actual.frac) > 1.0
        assert abs(node_peak.height - expected) > fc.height_tolerance(expected)
    else:
        assert actual.frac == (0.5, 0.5, 0.5)
        assert node_peak.frac != actual.frac
        corrected = node_peak.height + m._density(actual.frac) - m._density(node_peak.frac)
        assert abs(corrected - expected) > 0.02
        assert actual.height == node_peak.height
