"""The highest peak and the deepest hole of the difference map, against shelxl
(spec §2, §8.6, §9.2; docs/findings/fourier.md).

shelxl and takanawa refine the same .ins and .hkl (10 cycles, FMAP 2) and the two
lines are compared as spec §2 asks of Q peaks: heights within 0.02 e/A^3,
positions within 0.02 A as points of the crystal, the atom named in the brackets
the same and its distance within 0.025 A; peaks of the same printed height may
come in the other order (D-39).  Two comparisons are made from one run of each
program, so that a miss is told apart from a difference of the refinements:

- own .fcf: the map calculated here from shelxl's own .fcf (LIST 6) and the grid
  shelxl prints, against shelxl's two lines.  Nothing of takanawa's refinement
  enters: it tests the grid, the weights, the phase shift (fourier.TWIST) and
  the finding of the peaks;
- both programs: takanawa's own lines against shelxl's.  It adds the differences of
  the two refinements, which are up to 0.05 su in the parameters.

The grid takanawa sets is compared with the FMAP and GRID shelxl prints
(grids.py).  Slow (a minute or two for a structure) and only where shelxl is
installed:

    env/bin/python -m pytest -m slow tests/shelxl/test_fourier_compare.py

Rows outside the criteria are allowed only where KNOWN lists them, with limits close to
the differences seen (fourier_check.check_known) and the reason.  An entry that is no
longer needed gives a warning.  Structures made up for the purpose, in more space
groups, are in test_fourier_synth.py.
"""

from pathlib import Path

import pytest

from takanawa import grids
from takanawa.dev import cifref, fourier_check, shelxl

import probe

COD = Path(__file__).parents[1] / "data" / "cod"
CIFS = sorted(COD.glob("*.cif"))

pytestmark = [
    pytest.mark.shelxl,
    pytest.mark.skipif(shelxl.find() is None, reason="shelxl not installed"),
]

# (height e/A^3, position A, distance A, the atom takanawa names in the brackets (None:
# the one shelxl names), why): how far a row may miss by, seen with margin
# The entries of the cubic, tetragonal and shared-site structures (1569783, 1570560, 1570811, 2022948)
# are taken out, as their rows agree now (decisions D47, 2026-10-24): KNOWN_OWN has none left.
KNOWN_OWN = {}
GRID_PNNM = "Pnnm: the grid takanawa sets is not shelxl's (KNOWN_GRID)"
KNOWN = {
    ("2244157", "Highest peak"): (0.05, 0.12, 0.12, None, GRID_PNNM),
    ("2244157", "Deepest hole"): (0.11, 5.01, 0.66, "H8A", GRID_PNNM),
}
# structures whose automatic grid differs from shelxl's, and why: (the grid shelxl prints, the grid
# takanawa sets), both as Grid.printed() gives them (axis, starts and increments times 100, nodes).
# Both are fixed, so that a change of the rule is seen: take the entry out when it agrees
KNOWN_GRID = {
    "1570811": ("Fd-3m: the box in shelxl starts at 0.11 on the third axis, a rule not found",
                (3, (-1.786, -2.0, 11.0), (1.786, 2.0, 1.0), (10, 53, 53)),
                (3, (-1.786, -2.0, -1.0), (1.786, 2.0, 1.0), (10, 53, 53))),
    "2244157": ("Pnnm: shelxl takes the layers along c, takanawa along b (the fewest layers, but "
                "its sections are too coarse for shelxl)",
                (3, (-1.786, -1.0, -2.0), (1.786, 1.0, 2.0), (17, 53, 53)),
                (2, (-2.273, -1.0, -2.0), (2.273, 1.0, 2.0), (14, 53, 53))),
}

_RUNS = {}


def _run(key, make, tmp_path_factory):
    """One run of both programs per structure, shared by the two comparisons."""
    if key not in _RUNS:
        ins, hkl = make()
        _RUNS[key] = fourier_check.run(ins, hkl, tmp_path_factory.mktemp(key), key)
    return _RUNS[key]


def _cod(cif, tmp_path_factory):
    d = cifref.read_deposit(cif)
    return _run(cif.stem, lambda: (fourier_check.prepared(d.res_text), d.hkl_text), tmp_path_factory)


def _probe(tmp_path_factory):
    def make():
        ins = shelxl.edited(probe.ins_text(ls_cycles=10), drop={"FMAP", "PLAN", "GRID"},
                            add=["FMAP 2", "PLAN 20"])
        return ins, probe.hkl_text(ins)
    return _run("probe", make, tmp_path_factory)


def _check_own(name, run):
    rows, _ = fourier_check.shelxl_own_rows(run[2])
    assert rows is not None, "shelxl printed no grid"
    unexpected = fourier_check.check_known(KNOWN_OWN, name, rows)
    assert unexpected == [], fourier_check.format_rows(name + ", shelxl's own .fcf", rows)


def _check_both(name, run):
    rows, xs, out = run
    print(fourier_check.format_rows(name, rows))
    unexpected = fourier_check.check_known(KNOWN, name, rows)
    assert unexpected == [], fourier_check.format_rows(name, rows)


def test_probe_own_fcf(tmp_path_factory):
    _check_own("probe", _probe(tmp_path_factory))


def test_probe_agrees_with_shelxl(tmp_path_factory):
    _check_both("probe", _probe(tmp_path_factory))


@pytest.mark.parametrize("nl", [1, 2, -1, -2, 3, 4, -3])
def test_few_layers_against_shelxl(nl, tmp_path):
    """FMAP 2 3 nl with GRID 0 0 0 2 2 2: the layers are 0, 0.02, ... and the peak is searched among
    the nodes that have a neighbour on both sides.  With one or two layers there is none, and
    shelxl (2025/1) prints neither line and says nothing (docs/findings/fourier.md section 2.10);
    from three layers on it prints both."""
    ins = shelxl.edited(probe.ins_text(ls_cycles=0), drop={"FMAP", "PLAN", "GRID"},
                        add=["PLAN 20", "FMAP 2 3 %d" % nl, "GRID 0 0 0 2 2 2"])
    rows, xs, out = fourier_check.run(ins, probe.hkl_text(ins), tmp_path, "few")
    if abs(nl) < 3:
        assert fourier_check.parse(out["shelxl"][0]) == {}
        assert fourier_check.parse(out["takanawa"][0]) == {}
        assert fourier_check.parse(out["takanawa"][1]) == {}
    else:
        assert all(r.ok for r in rows), fourier_check.format_rows("few %d" % nl, rows)
        assert all(r.shelxl is not None and r.takanawa is not None for r in rows)


@pytest.mark.slow
@pytest.mark.skipif(not COD.exists(), reason="COD structures not in tests/data/cod")
@pytest.mark.parametrize("cif", CIFS, ids=[c.stem for c in CIFS])
def test_cod_own_fcf(cif, tmp_path_factory):
    """shelxl's map from its own .fcf and the grid it prints gives its two lines."""
    _check_own(cif.stem, _cod(cif, tmp_path_factory))


@pytest.mark.slow
@pytest.mark.skipif(not COD.exists(), reason="COD structures not in tests/data/cod")
@pytest.mark.parametrize("cif", CIFS, ids=[c.stem for c in CIFS])
def test_cod_agrees_with_shelxl(cif, tmp_path_factory):
    _check_both(cif.stem, _cod(cif, tmp_path_factory))


def printed_close(a, b):
    """Whether two Grid.printed() tuples are the same grid, to the printed decimals."""
    if (a[0], a[3]) != (b[0], b[3]):
        return False
    flat = lambda g: [v for part in g[1:3] for v in part]
    return all(abs(x - y) <= 0.0015 for x, y in zip(flat(a), flat(b)))


@pytest.mark.slow
@pytest.mark.skipif(not COD.exists(), reason="COD structures not in tests/data/cod")
@pytest.mark.parametrize("cif", CIFS, ids=[c.stem for c in CIFS])
def test_cod_grid_is_shelxls(cif, tmp_path_factory):
    # the grid first: a different grid explains a different peak
    rows, xs, out = _cod(cif, tmp_path_factory)
    want = fourier_check.printed_grid(out["shelxl"][1])
    got = grids.automatic_grid(xs.space_group(), xs.unit_cell(),
                               fourier_check.data_resolution(out["takanawa_fcf"]))
    if cif.stem in KNOWN_GRID:
        why, want_printed, got_printed = KNOWN_GRID[cif.stem]
        assert printed_close(want.printed(), want_printed), \
            "shelxl now prints another grid for %s: %s" % (cif.stem, want.printed())
        assert not fourier_check.same_grid(want, got), \
            "%s now has shelxl's grid: take it out of KNOWN_GRID" % cif.stem
        assert printed_close(got.printed(), got_printed), \
            "takanawa's grid for %s changed (%s: %s): now %s" % (cif.stem, why, got_printed, got.printed())
    else:
        assert fourier_check.same_grid(want, got), (want.printed(), got.printed())
