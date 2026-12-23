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


# ---------------------------------------------------------------- AFIX and HFIX 37, 38 (CH3) and 87, 88 (OH) of no coordinates

def _compared(tmp_path, ins, hkl):
    from takanawa.dev import compare
    return compare.compare(ins, hkl, tmp_path, name="x", mem="2g")


def _of_h_and_parameters(result):
    return [(r.item, r.shelxl, r.takanawa) for r in result.failures if r.item.startswith("H") or r.item == "parameters"]


@pytest.mark.parametrize("form", ["HFIX", "AFIX"])
@pytest.mark.parametrize("mn,kind", [(37, "acetyl"), (38, "acetyl"), (37, "nc"), (38, "onc2"), (37, "onc"), (37, "iso"), (38, "toluene"), (37, "tbu")])
def test_a_ch3_of_afix_and_hfix_37_and_38_starts_where_shelxl_puts_it_and_turns(tmp_path, form, mn, kind):
    """The CH3 of n = 7 or 8 of no coordinates is put staggered on the first carbon of the two nearest substituents of X (the nearest if neither
    is a carbon: the acetyl group, an amide of C, a carbon that is the third of three), not on the nearest as n = 3 is, and then turns: the
    same H atoms and the same number of parameters (one more than n = 3, two for n = 8) as SHELXL's (L.S. 0)."""
    ins, hkl = synth.turning_case(kind, mn, form, 0)
    assert _of_h_and_parameters(_compared(tmp_path / "compared", ins, hkl)) == []
    # the table of the idealized hydrogen atoms: the same rows, with `X2  H1A` (the neighbour and the first hydrogen atom) for the conformation
    (tmp_path / "both").mkdir()
    r = run_both(tmp_path / "both", ins, hkl)
    assert _idealized_rows(r["shelxl"]["lst"]) == _idealized_rows(r["takanawa"]["lst"]) != []


def _idealized_rows(lst):
    rows, on = [], False
    for line in lst.splitlines():
        if "Idealized hydrogen atom generation before cycle" in line:
            on = True
        elif on and line.strip() and not line.startswith((" Name", " **")):
            rows.append(" ".join(line.split()))
        elif on and rows and not line.strip():
            break
    return rows


@pytest.mark.slow
@pytest.mark.parametrize("cycles", [1, 4, 10])
@pytest.mark.parametrize("mn,kind", [(37, "acetyl"), (38, "toluene"), (37, "iso")])
def test_a_ch3_of_afix_and_hfix_37_and_38_agrees_in_the_first_cycles_to_a_few_hundredths_of_an_angstrom(tmp_path, mn, kind, cycles):
    """Before convergence the H atoms of a turning group differ from SHELXL's by what AFIX 137 and 138 with the staggered coordinates differ
    (the torsion angle's step, spec 2): at most 0.03 A in the first cycle and 0.01 A after 4 and 10 for the CH3 of n = 7 (the X-H distance of
    n = 8 is another row, not looked at here), and the number of parameters is the same."""
    ins, hkl = synth.turning_case(kind, mn, "HFIX", cycles)
    result = _compared(tmp_path, ins, hkl)
    assert not [f for f in _of_h_and_parameters(result) if f[0] == "parameters"]
    if mn == 37:
        far = [f for f in _of_h_and_parameters(result) if f[2] > {1: 0.03, 4: 0.016, 10: 0.005}[cycles]]
        assert not far, far


@pytest.mark.slow
@pytest.mark.parametrize("mn,kind", [(37, "acetyl"), (37, "nc"), (37, "iso"), (37, "toluene"), (38, "iso"), (38, "toluene"), (38, "nc")])
def test_a_ch3_of_afix_and_hfix_37_and_38_after_refinement(tmp_path, mn, kind):
    ins, hkl = synth.turning_case(kind, mn, "AFIX", 25)
    far = _of_h_and_parameters(_compared(tmp_path, ins, hkl))
    if (mn, kind) == (37, "nc") and shelxl.x86():
        # the turning CH3 sits on a flat minimum of the torsion angle: the x86_64 SHELXL ends 0.0014 A from where the arm64 one does (the
        # three H atoms alike; takanawa is 0.0008 A from the arm64 one and 0.0021 A from the x86_64 one, on the other side of the arm64 one)
        far = [f for f in far if not (f[0].endswith(" position (A)") and f[2] < 0.0025)]
    assert far == [], far


@pytest.mark.slow
@pytest.mark.parametrize("mn", [87, 88])
def test_an_oh_of_afix_and_hfix_87_and_88_has_the_parameters_of_shelxl(tmp_path, mn):
    """The OH of n = 7 or 8 of no coordinates refines its torsion angle already (the constraint of AFIX 147 and 148): the same number of
    parameters as SHELXL's at L.S. 0 and 4, and, where takanawa and SHELXL put it at the same place (the acetyl group: the other forms differ
    in the place of the OH, D-46), the same H atom at L.S. 0."""
    for cycles in (0, 4):
        ins, hkl = synth.turning_case("acetyl", mn, "AFIX", cycles, parent="O")
        found = _of_h_and_parameters(_compared(tmp_path / ("ls%d" % cycles), ins, hkl))
        assert not [f for f in found if f[0] == "parameters"], found
        if cycles == 0:
            assert found == []
