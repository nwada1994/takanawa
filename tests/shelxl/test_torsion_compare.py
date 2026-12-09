"""The torsion angle that shelxl finds for HFIX 137 and 147 groups, from noise-free data
(tests/torsion_synth.py) and from the deposited structures of tests/data/cod
(docs/findings/hfix.md section 6).  takanawa finds the angle with a direct Fourier sum of its own;
shelxl searches a grid of about one degree, with weights that are not known, so the positions
agree to a degree or two on noise-free data and to a few degrees on real data.  The names (which
atom is H1) are the same.
"""

import math

import pytest
from cctbx import uctbx
from scitbx.matrix import col

import hinputs
import torsion_synth as synth
from takanawa.dev import shelxl
from takanawa.shelx import lexer
from test_hfix import groups
from test_stop_read import run_both

pytestmark = [
    pytest.mark.shelxl,
    pytest.mark.skipif(shelxl.find() is None, reason="shelxl not installed"),
]

# distances (A) between the same hydrogen atom of the two programs
NOISE_FREE = 0.03
REAL = 0.10


def sites(res, cell):
    unit_cell = uctbx.unit_cell(cell)
    out = {}
    for r in lexer.lex(res):
        if r.kind == lexer.INSTRUCTION and r.keyword == "END":
            break
        if r.kind == lexer.ATOM and r.keyword.startswith("H"):
            out[r.keyword] = col(unit_cell.orthogonalize([float(w) for w in r.words[1:4]]))
    return out


@pytest.mark.parametrize("degrees", [-170.0, -100.0, -45.0, 0.0, 5.0, 9.0, 60.0, 130.0])
def test_a_methyl_group_in_noise_free_data(tmp_path, degrees):
    ins, hkl, _ = synth.case(degrees)
    r = run_both(tmp_path, ins, hkl)
    a, b = (sites(r[p]["res"], synth.CELL + (90, 90, 90)) for p in ("shelxl", "takanawa"))
    assert sorted(a) == sorted(b) == ["H1A", "H1B", "H1C"]
    for name in a:
        assert (a[name] - b[name]).length() < NOISE_FREE, (name, degrees)


@pytest.mark.parametrize("degrees", [-170.0, -60.0, 0.0, 100.0])
def test_a_hydroxyl_group_in_noise_free_data(tmp_path, degrees):
    ins, hkl, _ = synth.case(degrees, "O")
    r = run_both(tmp_path, ins, hkl)
    a, b = (sites(r[p]["res"], synth.CELL + (90, 90, 90)) for p in ("shelxl", "takanawa"))
    assert (a["H1"] - b["H1"]).length() < NOISE_FREE


def groups_with_torsion(cod):
    ins, hkl, made = hinputs.stripped(cod)
    return ins, hkl, [g for g in made if g[0] // 10 in (13, 14)]


@pytest.mark.parametrize("cod", sorted(p.stem for p in hinputs.COD.glob("*.cif")))
def test_the_torsion_groups_of_a_cod_structure(tmp_path, cod):
    ins, hkl, made = groups_with_torsion(cod)
    if not made:
        pytest.skip("no CH3 or OH group with a torsion angle")
    r = run_both(tmp_path, ins, hkl)
    assert r["shelxl"]["res"], r["shelxl"]["stars"]
    cell = hinputs.cell_of(ins)
    a, b = sites(r["shelxl"]["res"], cell), sites(r["takanawa"]["res"], cell)
    assert sorted(a) == sorted(b)
    far = {n: round((a[n] - b[n]).length(), 3) for n in a if (a[n] - b[n]).length() >= REAL}
    assert not far, far


@pytest.mark.parametrize("zero", [[0], [0, 1], [0, 2], [0, 1, 2]])
@pytest.mark.parametrize("degrees", [30.0, -100.0])
def test_a_methyl_group_whose_first_atom_has_no_coordinates_is_searched(tmp_path, degrees, zero):
    # AFIX 137 with H1A at 0 0 0: shelxl takes the torsion angle from the difference density
    # whatever coordinates H1B and H1C have (here: 50 degrees from the data's torsion angle).
    # With H1A given and another atom at 0 0 0 the result depends on where the origin is, and
    # takanawa refuses such an input (tests/unit/test_hfix_anis_unit.py)
    from test_hfix_anis_unit import explicit_methyl
    ins, hkl, _ = synth.case(degrees)
    r = run_both(tmp_path, ins, hkl)
    explicit = explicit_methyl(r["shelxl"]["res"], zero).replace("HFIX 137 C1\n", "")
    (tmp_path / "again").mkdir()
    rr = run_both(tmp_path / "again", explicit, hkl)
    a, b = (sites(rr[p]["res"], synth.CELL + (90, 90, 90)) for p in ("shelxl", "takanawa"))
    assert sorted(a) == sorted(b) == ["H1A", "H1B", "H1C"]
    for name in a:
        assert (a[name] - b[name]).length() < NOISE_FREE, (name, degrees, zero)


# ---------------------------------------------------------------- after refinement

CONVERGED = 0.001       # A: the riding hydrogen atoms of a refined structure (spec §2)


@pytest.mark.slow
@pytest.mark.parametrize("degrees", [-170.0, -100.0, -45.0, 5.0, 60.0, 130.0])
def test_a_methyl_group_after_refinement(tmp_path, degrees):
    # AFIX 137 refines the torsion angle: after 15 cycles the hydrogen atoms are where shelxl
    # has them (the first cycles are not compared, spec §2; docs/findings/hfix.md §6)
    ins, hkl, _ = synth.case(degrees, ls=15)
    r = run_both(tmp_path, ins, hkl)
    a, b = (sites(r[p]["res"], synth.CELL + (90, 90, 90)) for p in ("shelxl", "takanawa"))
    assert sorted(a) == sorted(b) == ["H1A", "H1B", "H1C"]
    for name in a:
        assert (a[name] - b[name]).length() < CONVERGED, (name, degrees)


@pytest.mark.slow
@pytest.mark.parametrize("degrees", [-170.0, -60.0, 0.0, 100.0])
def test_a_hydroxyl_group_after_refinement(tmp_path, degrees):
    ins, hkl, _ = synth.case(degrees, "O", ls=15)
    r = run_both(tmp_path, ins, hkl)
    a, b = (sites(r[p]["res"], synth.CELL + (90, 90, 90)) for p in ("shelxl", "takanawa"))
    assert (a["H1"] - b["H1"]).length() < CONVERGED, degrees
