"""The automatic grid where two layer axes need the same number of layers, and the Q peaks that
follow (step 29, docs/findings/qpeaks-centric.md).

shelxl takes the shorter of the two axes (the finer layer spacing); the rule took the later one.  The
grid is the one shelxl prints, and the Q peaks of the synthetic P2(1)/c (14 x 15 x 16 A, the form of
probe_swat) are the 20 of shelxl in the same order to the printed digits, where they were 0 to 1 of 20
on the other grid.  The weak, flat peaks of a map (0.09-0.10 e/A^3 here) move by 0.02-0.1 A when the
nodes of the grid move; with shelxl's grid they agree to 0.002 A.
"""

import sys
from pathlib import Path

import pytest

from takanawa import grids
from takanawa.dev import fourier_check as fc, shelxl
from takanawa.shelx import build, insfile

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts/dev"))
import probe_qpeaks_centric as pq                                    # noqa: E402

pytestmark = [pytest.mark.shelxl,
              pytest.mark.skipif(shelxl.find() is None, reason="shelxl not installed")]

# (space group of probe_swat, cell, d_min, the layer axis shelxl printed (1-3)): of the axes with
# the same number of layers the shorter one, and the later one of equal lengths (a = b)
TIES = [
    ("p21c", (11, 12, 13), 1.1, 2), ("p21c", (11, 11, 12), 1.0, 2),
    ("p212121", (12, 12, 13), 1.1, 2), ("p212121", (11, 11, 12), 0.9, 2),
    ("pna21", (12, 13, 11), 1.1, 1), ("pna21", (11, 12, 11), 0.9, 1),
    ("p2122", (12, 13, 11), 1.1, 1), ("p2122", (11, 12, 11), 1.0, 1),
]


@pytest.mark.parametrize("kind, cell, d_min, axis", TIES,
                         ids=["%s-%s" % (t[0], "x".join(str(c) for c in t[1])) for t in TIES])
def test_the_layer_axis_of_equal_layer_counts_is_shelxls(tmp_path, kind, cell, d_min, axis):
    ins, hkl = pq.tie_input(kind, cell, d_min)
    (tmp_path / "t.ins").write_text(ins, encoding="latin-1")
    (tmp_path / "t.hkl").write_text(hkl, encoding="latin-1")
    shelxl.run(tmp_path, "t", flags=("-t1",), mem="2g")
    printed = fc.printed_grid((tmp_path / "t.lst").read_text(encoding="latin-1"))
    assert printed.axis + 1 == axis
    cs = build.crystal_symmetry(insfile.read(ins))
    d = fc.data_resolution((tmp_path / "t.fcf").read_text(encoding="latin-1"))
    assert grids.automatic_grid(cs.space_group(), cs.unit_cell(), d).axis + 1 == axis


def test_the_q_peaks_of_the_synthetic_p21c_are_shelxls(tmp_path):
    """probe_swat's P2(1)/c, seed 151, without SWAT: the grid and the 20 Q peaks."""
    import probe_swat as ps
    ins, hkl, _ = ps.synthetic(dict(kind="p21c", seed=151, g=0.0, u=1.0, start=""))
    summary = ps.run_main(ps.with_outputs(ps.without_swat(ins), 6), hkl, tmp_path, None, False)
    q = summary["qpeaks"]
    assert q["paired"] == q["shelxl"] == q["takanawa"] == 20 and q["misordered"] == 0, q
    assert q["max_d_height"] <= 0.0100001 and q["max_d_position"] <= 0.02, q
    printed = fc.printed_grid((tmp_path / "shelxl" / "t.lst").read_text(encoding="latin-1"))
    mine = fc.printed_grid((tmp_path / "takanawa" / "t.lst").read_text(encoding="latin-1"))
    assert fc.same_grid(printed, mine), (printed.printed(), mine.printed())
