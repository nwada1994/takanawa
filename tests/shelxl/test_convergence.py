"""Two real structures where takanawa alone did not converge, against shelxl (step 29,
docs/findings/convergence-29.md).

Both are polar (Cc): the shifts of the rotating methyl groups' torsion angle and of the weakly
determined directions (U33, U13, z) changed sign in every cycle and did not die out, as shelxl's
damping of oscillating shifts was not in takanawa; with it (`refine.damped_shift`) they converge.

COD 2020017 (inversion twin, RIGU, AFIX 137 x 3, L.S. 32 as the input has it) and COD 2237875
(EXTI, AFIX 147 x 3 and 137 x 3; L.S. 100 with and without EXTI, the input's own 15 cycles being too
few to show it).  The rows outside the criteria are the su of the polar axis (I-9) and, for 2020017,
the su of U (1 to 3%, not a matter of convergence: docs/findings/inversion-twin.md); the values,
the statistics and the last shift/su must agree.

The last shift/su is held to a bound for each input: 2237875 has it at 3e-9 and 2e-11 (shelxl prints
0.000), so the bound is 1e-3; 2020017 kept a slow movement of the polar origin (Ir1 z, 0.0106 at the last
cycle) before step R-4 and now ends at 0.000 as shelxl does, so its bound is 1e-3 too.  The rows of 2020017 that
may differ are the su of the one iridium along the polar axes (x and z of Cc) and its z, which is the common
translation of the structure along the polar axis (2.6e-6 of a fraction, 0.00003 A; the allowance of a
coordinate with su 3e-5 is 2e-6): the row that fixes the origin is shelxl's up to the weights of the heavy atoms
(spec I-9, D-127); the su of U that were outside before (564 rows) agree.

    env/bin/python -m pytest -m slow tests/shelxl/test_convergence.py
"""

import re
from pathlib import Path

import pytest

from takanawa.dev import cifref, compare, shelxl

from test_cod import excess

DATA = Path(__file__).parents[1] / "data" / "cod" / "stage4"

pytestmark = [
    pytest.mark.shelxl,
    pytest.mark.slow,
    pytest.mark.skipif(shelxl.find() is None, reason="shelxl not installed"),
]

# the rows of 2020017 that may differ, each up to a limit in units of its tolerance (as KNOWN in test_cod.py): the common
# translation of the structure along the polar axis (Ir1 z) and the su of the iridium along the polar axes; the recorded
# values (step R-4, D-127: 1.3, 2.6 and 4.7 tolerances) and a little room
LIMITS = {"2020017": [(r"^IR1 z$", 1.5), (r"^IR1 x su$", 3), (r"^IR1 z su$", 5)]}

# (COD, L.S. cycles or None for the input's own, instructions to drop, the rows that may differ, at most,
# the bound of the last shift/su)
CASES = {
    "2020017": (None, set(), r"^IR1 (z|[xz] su)$", 3, 1e-3),
    "2237875": (100, set(), r"^\S+ [xz] su$", 12, 1e-3),
    "2237875-without-EXTI": (100, {"EXTI"}, r"^\S+ [xz] su$", 12, 1e-3),
}


def within_limit(row, limits):
    """The row is within the limit of the pattern in `limits` that matches it: (pattern, limit in units of its tolerance)."""
    return any(re.search(pattern, row.item) and excess(row) <= limit + 1e-9 for pattern, limit in limits)


@pytest.mark.parametrize("case", sorted(CASES))
def test_the_refinement_converges_as_shelxl_does(case, tmp_path):
    cycles, drop, allowed, most, last_shift = CASES[case]
    d = cifref.read_deposit(DATA / (case.split("-")[0] + ".cif"))
    ins = shelxl.edited(d.res_text, drop={"ACTA"} | drop, ls_cycles=cycles)
    c = compare.compare(ins, d.hkl_text, tmp_path, name=case.split("-")[0], mem="2g")
    print(compare.format_comparison(c))
    limits = LIMITS.get(case.split("-")[0])
    unexpected = [r for r in c.failures if not re.search(allowed, r.item)
                  or (limits is not None and not within_limit(r, limits))]
    assert unexpected == [], compare.format_comparison(c)
    assert len(c.failures) <= most, compare.format_comparison(c)
    last = next(r for r in c.rows if r.item == "max shift/su, last cycle")
    assert abs(last.takanawa) < last_shift, last
