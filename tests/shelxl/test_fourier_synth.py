"""The highest peak and the deepest hole against shelxl for structures made up in
fifteen space groups (tests/shelxl/fourier_synth.py; docs/findings/fourier.md section 2.9).

These were not used to fit the rules of the grid, the weights or the twist: seven atoms
of C, N, O, S (and one on a special position where the group has any) with the data of the
complete structure, and a model that lacks one atom, so that the difference map has a
strong peak (3-23 e/A^3) where it was.  They show where takanawa's map is not shelxl's:

- the map from shelxl's own .fcf is shelxl's to the printed digits in P2(1)/c, P-1, C2/c, Pbca, Pna2(1),
  P2(1)2(1)2(1), Pnnm, C2/m, R-3, P3 and P6(3)/mmc, once the reflections along the layer axis are weighed as
  shelxl weighs them (fourier.layer_axial; docs/findings/qpeaks.md section 6; before that the strong peaks
  were 0.5-1.4 % low in the groups with screw axes or glide planes);
- the plane-index limit removes the large tetragonal/cubic coefficient differences; the remaining
  I4/m peak-location error is recorded in KNOWN_OWN (qpeaks.md section 20);
- REFINEMENT: the two refinements differ by up to 0.05 su, which moves a strong peak by 1 %.

Two comparisons as in test_fourier_compare.py: the map from shelxl's own .fcf against shelxl's
two lines (KNOWN_OWN), and takanawa's own two lines (KNOWN).  Each limit is the difference seen
plus a margin of about a tenth, so that a larger difference fails; the criteria of spec
§2 themselves are not relaxed.  The space group Fm-3m (the sixteenth) is not run: shelxl
stops with ** MORE THAN 69 $n SYMMETRY CODES USED **.

    env/bin/python -m pytest -m slow tests/shelxl/test_fourier_synth.py
"""

import hashlib

import pytest

from takanawa import grids
from takanawa.dev import fourier_check, shelxl

import fourier_synth as synth

pytestmark = [
    pytest.mark.shelxl,
    pytest.mark.slow,
    pytest.mark.skipif(shelxl.find() is None, reason="shelxl not installed"),
]

HIGH = ("remaining peak or grid difference after the plane-index limit "
        "(docs/findings/qpeaks.md section 20; still a compatibility failure)")
REFINEMENT = "the two refinements differ (up to 0.05 su), which moves a strong peak by 1 % (docs/findings/fourier.md section 2.9)"

# Both generated inputs are fixed: a builder change must not silently replace
# the observations while retaining limits for the old synthetic data.
INS_HASH = {
    "v100": "e972ad736a34", "v101": "e8e786831c5a", "v102": "8d5e577fbbcb", "v103": "9bc5fb152875",
    "v104": "5a177f1cc8f8", "v105": "259afa3a5d29", "v106": "bbe2f8d08bed", "v107": "ce7c60f4e8d0",
    "v108": "340d5595559b", "v109": "644fd99fd546", "v110": "d2ccee38886d", "v111": "452c12ade28d",
    "v113": "1cc482659956", "v114": "21fce0a38afa", "v115": "7bec333100ea",
}
HKL_HASH = {
    "v100": "5e33bb1ef3ee", "v101": "358827330102", "v102": "65be6bc4e84c", "v103": "7b2ed5ac1078",
    "v104": "3be8554f681c", "v105": "1de2522b8c25", "v106": "4cbb40ab78a9", "v107": "64ca36c2c26c",
    "v108": "3534e3dc3c6b", "v109": "87bb458fa390", "v110": "527a59ad45c1", "v111": "e75dccd1e8f5",
    "v113": "034c20f5ed0f", "v114": "d59484c48b16", "v115": "f3183cafae3d",
}

# taken out (decisions D47, 2026-10-24): v107's own-map highest peak agrees now; none left
KNOWN_OWN = {}
KNOWN = {
    ('v100', 'Highest peak'): (0.18, 0.030, 0.025, None, REFINEMENT),  # shelxl N3 9.48, takanawa 9.32
    ('v100', 'Deepest hole'): (0.025, 0.058, 0.058, None, REFINEMENT),  # shelxl N4 -0.48, takanawa -0.46
    ('v104', 'Highest peak'): (0.058, 0.027, 0.014, None, REFINEMENT),  # shelxl C3 4.10, takanawa 4.05
    ('v104', 'Deepest hole'): (0.014, 5.477, 0.069, 'C2', REFINEMENT),  # shelxl N6 -0.29, takanawa -0.28
    ('v105', 'Highest peak'): (0.058, 0.040, 0.003, None, REFINEMENT),  # shelxl N2 3.87, takanawa 3.82
    ('v105', 'Deepest hole'): (0.035, 0.033, 0.014, None, REFINEMENT),  # shelxl S4 -0.41, takanawa -0.44; D-51 (decisions D47): recorded with a limit, not a pass
    ('v107', 'Highest peak'): (0.18, 0.044, 0.015, None, HIGH),  # shelxl S1 16.76, takanawa 16.60
    ('v108', 'Highest peak'): (0.06, 0.007, 0.015, None, HIGH),  # shelxl C6 2.49, takanawa 2.44
    ('v110', 'Highest peak'): (3.565, 0.048, 0.035, 'C2', HIGH),  # D-51 (decisions D47): recorded with a limit, not a pass
    ('v110', 'Deepest hole'): (0.055, 0.83, 0.825, None, HIGH),  # D-51 (decisions D47): recorded with a limit, not a pass
    ('v115', 'Highest peak'): (0.102, 0.041, 0.010, None, REFINEMENT),  # shelxl N5 10.59, takanawa 10.68
    ('v115', 'Deepest hole'): (0.08, 0.050, 0.010, None, REFINEMENT),  # shelxl O4 -1.67, takanawa -1.60; the position 0.047 -> 0.048 A with the origin row of step R-4 (D-127), limit 0.050 A
}

# the grid takanawa sets where it is not shelxl's, with the grid shelxl prints: both fixed
# as Grid.printed() gives them (axis, starts and increments times 100, nodes); the rule of the
# grid is a fit (grids.py), which these show to be partial (section 3)
KNOWN_GRID = {
    "v100": ((3, (-1.471, -2.0, -2.0), (1.471, 2.0, 2.0), (20, 53, 53)),
             (1, (-2.632, -2.0, -1.0), (2.632, 2.0, 1.0), (22, 53, 53))),
    "v104": ((2, (-1.667, -2.0, -2.0), (1.667, 2.0, 2.0), (18, 53, 53)),
             (3, (-1.786, -1.0, -2.0), (1.786, 1.0, 2.0), (31, 53, 53))),
    "v105": ((3, (-1.667, -2.0, -2.0), (1.667, 2.0, 2.0), (18, 53, 53)),
             (2, (-1.923, -2.0, -2.0), (1.923, 2.0, 2.0), (16, 53, 53))),
    "v107": ((2, (-2.273, -1.0, -2.0), (2.273, 1.0, 2.0), (14, 53, 53)),
             (2, (-2.273, -1.0, -1.0), (2.273, 1.0, 1.0), (14, 53, 53))),
    "v110": ((1, (-1.351, -1.0, 24.0), (1.351, 1.0, 1.0), (77, 53, 53)),
             (2, (-1.333, 24.0, -2.0), (1.333, 1.0, 2.0), (28, 53, 53))),
    "v115": ((2, (-1.351, -2.0, -2.0), (1.351, 2.0, 2.0), (77, 53, 53)),
             (3, (-2.041, -2.0, -2.0), (2.041, 2.0, 2.0), (52, 53, 53))),
}

CASES = [k for k in range(len(synth.CASES)) if k not in synth.NO_SHELXL]
IDS = [synth.name(k) + "-" + synth.CASES[k][0].replace(" ", "") for k in CASES]
_RUNS = {}


def _run(k, tmp_path_factory):
    if k not in _RUNS:
        name, ins, hkl = synth.case(k)
        assert hashlib.sha1(ins.encode()).hexdigest()[:12] == INS_HASH[name], \
            "%s is not the input the limits were made for" % name
        assert hashlib.sha1(hkl.encode()).hexdigest()[:12] == HKL_HASH[name], \
            "%s observations changed: review the fixture and its known differences" % name
        _RUNS[k] = fourier_check.run(ins, hkl, tmp_path_factory.mktemp(name), name)
    return _RUNS[k]


@pytest.mark.parametrize("k", CASES, ids=IDS)
def test_own_fcf(k, tmp_path_factory):
    """The map from shelxl's own .fcf and the grid it prints, against shelxl's lines."""
    rows, xs, out = _run(k, tmp_path_factory)
    own, _ = fourier_check.shelxl_own_rows(out)
    assert own is not None, "shelxl printed no grid"
    name = synth.name(k)
    assert fourier_check.check_known(KNOWN_OWN, name, own) == [], \
        fourier_check.format_rows(name + ", shelxl's own .fcf", own)


@pytest.mark.parametrize("k", CASES, ids=IDS)
def test_agrees_with_shelxl(k, tmp_path_factory):
    """takanawa's own lines against shelxl's."""
    rows, xs, out = _run(k, tmp_path_factory)
    name = synth.name(k)
    assert fourier_check.check_known(KNOWN, name, rows) == [], fourier_check.format_rows(name, rows)


def _close(a, b):
    if (a[0], a[3]) != (b[0], b[3]):
        return False
    flat = lambda g: [v for part in g[1:3] for v in part]
    return all(abs(x - y) <= 0.0015 for x, y in zip(flat(a), flat(b)))


@pytest.mark.parametrize("k", CASES, ids=IDS)
def test_grid(k, tmp_path_factory):
    rows, xs, out = _run(k, tmp_path_factory)
    name = synth.name(k)
    want = fourier_check.printed_grid(out["shelxl"][1])
    got = grids.automatic_grid(xs.space_group(), xs.unit_cell(),
                               fourier_check.data_resolution(out["takanawa_fcf"]))
    if name in KNOWN_GRID:
        want_printed, got_printed = KNOWN_GRID[name]
        assert _close(want.printed(), want_printed), "shelxl now prints %s" % (want.printed(),)
        assert not fourier_check.same_grid(want, got), "%s has shelxl's grid now: take it out" % name
        assert _close(got.printed(), got_printed), "takanawa's grid changed: %s" % (got.printed(),)
    else:
        assert fourier_check.same_grid(want, got), (want.printed(), got.printed())
