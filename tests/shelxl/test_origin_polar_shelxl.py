"""The rows that fix the origin of a polar space group against shelxl, in the forms that the deposited structures and the earlier
made-up ones do not have (step R-4, src/takanawa/origin.py, docs/findings/origin-rows.md): the diagonal direction of R3 in rhombohedral
axes, atoms on a mirror (the coordinates of a special position with the coefficient 1/2), and a rigid group (AFIX 66).  Each is a
made-up structure with Br atoms (tests/shelxl/origin_synth.py), refined from shelxl's own converged structure, so that the origin along
a polar direction is the same in both programs and the coordinates are compared at the precision of their su.

The su of the Br atoms along a polar direction, and those that move with them, differ from shelxl's by up to the sizes listed in KNOWN: the
row is shelxl's up to the weights of the heavy atoms (spec I-9, D-127).  A row that no longer differs gives a warning: take it out."""

import warnings

import pytest

from takanawa.dev import compare, shelxl

import origin_synth as o

pytestmark = [
    pytest.mark.shelxl,
    pytest.mark.skipif(shelxl.find() is None, reason="shelxl not installed"),
]

D127 = "D-127: the row of the origin is shelxl's up to the weights of the heavy atoms (su along a polar direction)"
# case: (the input, [(pattern of the item, reason, limit in units of the tolerance)])
CASES = {
    "R3 (rhombohedral axes: the direction 1 1 1, an atom on the 3-fold axis)": (
        lambda: o.case("R 3 :R", 1, heavy=2), [(r"^BR1 z su$", D127, 2)]),
    "R3m (atoms on the mirror and the 3-fold axis)": (
        lambda: o.case("R 3 m :R", 1, heavy=1, n_general=3, scale=1.0),
        [(r"^BR1 [xyz] su$", D127, 6), (r"^S2 [xyz] su$", D127, 2), (r"^BR4 [xy] su$", D127, 3), (r"^BR4 z su$", D127, 9)]),
    "P3m1 (atoms on the mirror, x = y/2)": (
        lambda: o.case("P 3 m 1", 1, heavy=1, n_general=3, scale=0.9), [(r"^BR1 z su$", D127, 12), (r"^BR4 z su$", D127, 2)]),
    "P2(1) with an AFIX 66 group": (
        lambda: o.ring_case(1), [(r"^C1[1-6] y su$", "D-127: su of a rigid group along the polar axis up to 30% larger", 15)]),
}


@pytest.mark.parametrize("name", list(CASES))
def test_polar_forms_agree_with_shelxl_up_to_the_known_su(tmp_path, name):
    make, known = CASES[name]
    ins, hkl = make()
    start = o.converged(ins, hkl, tmp_path / "pre")
    result = compare.compare(start, hkl, tmp_path / "compare", name="cmp", mem="2g")
    rows, unused = o.unexpected(result, known)
    assert rows == [], compare.format_comparison(result)
    for pattern, reason, _ in unused:
        warnings.warn("%s: no longer differs: %s (%s); take it out of KNOWN" % (name, pattern, reason))
