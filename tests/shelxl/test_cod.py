"""takanawa against shelxl on the COD structures in tests/data/cod (spec §2).

Slow (a minute or two) and only where shelxl is installed:

    env/bin/python -m pytest -m slow tests/shelxl/test_cod.py

Rows outside the criteria are allowed only where KNOWN lists them, up to a
limit, with the item that tracks the difference
(docs/findings/cod-comparison.md).  An entry that no longer matches any row
gives a warning: take it out of KNOWN.

COD 1572657 (extra/) is compared too: its Fo > 4 sigma count differs by the one
reflection exactly at 2 sigma that shelxl counts (D-53, docs/findings/fo4sig-count.md).
"""

import re
import warnings
from pathlib import Path

import pytest

from takanawa.dev import cifref, compare, shelxl

DATA = Path(__file__).parents[1] / "data" / "cod"
CIFS = sorted(DATA.glob("*.cif")) + [DATA / "extra" / "1572657.cif"]

pytestmark = [
    pytest.mark.shelxl,
    pytest.mark.slow,
    pytest.mark.skipif(shelxl.find() is None, reason="shelxl not installed"),
]

# The row that fixes the origin of a polar space group is shelxl's up to the weights of the heavy atoms (step R-4, D-127,
# docs/findings/origin-rows.md): the su of a heavy atom along the polar axis is up to 0.0002 A larger or smaller than shelxl's
# (2022948's C11 and C12 z su are 0.00010 A smaller), and so is the su of the light atoms that move with it.  1571068 and
# 2023249 left the table: the su along the polar axis of Pca2_1 and the su of the disordered atoms agree with shelxl now.
D127 = "D-127: origin-fixing row (su of heavy atoms along a polar axis, up to 0.0002 A larger or smaller)"
# (pattern of the item, reason, limit): the difference may be up to `limit`
# times the row's tolerance (wR2, GooF and Restrained GooF are judged with the
# printing noise of D-52 and have no entry)
KNOWN = {
    "2022948": [(r"^(FE1|C11|C12) z su$", D127, 3)],
    "2243787": [(r"^BR1 z su$", D127, 4)],
    "2243994": [(r"^CU1 z su$", D127, 3)],
    "2244034": [(r"^CL1 [xy] su$", D127, 4)],
}


def excess(row):
    """The difference in units of the row's tolerance (or, for 'n digits',
    of the last printed digit)."""
    if row.tolerance.endswith("digits"):
        return abs(row.shelxl - row.takanawa) * 10 ** int(row.tolerance.split()[0])
    try:
        return abs(row.shelxl - row.takanawa) / float(row.tolerance.split()[0])
    except (TypeError, ValueError):
        return float("inf")


@pytest.mark.parametrize("cif", CIFS, ids=[c.stem for c in CIFS])
def test_cod_agrees_with_shelxl(cif, tmp_path):
    d = cifref.read_deposit(cif)
    ins = shelxl.edited(d.res_text, drop={"ACTA"}, ls_cycles=10)
    c = compare.compare(ins, d.hkl_text, tmp_path, name=cif.stem, mem="2g")
    print(compare.format_comparison(c))
    known = KNOWN.get(cif.stem, [])
    unexpected = []
    used = set()
    for r in c.failures:
        match = next((k for k in known if re.search(k[0], r.item)), None)
        if match is None or excess(r) > match[2] + 1e-9:
            unexpected.append((r.item, r.shelxl, r.takanawa, r.tolerance))
        else:
            used.add(match[0])
    assert unexpected == [], compare.format_comparison(c)
    for pattern, reason, _ in known:
        if pattern not in used:
            warnings.warn("%s: no longer differs: %s (%s); take it out of KNOWN"
                          % (cif.stem, pattern, reason))
