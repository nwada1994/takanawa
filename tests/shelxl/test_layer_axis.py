"""The weight of the reflections along the layer axis in shelxl's map (spec I-27; docs/findings/qpeaks.md
section 6), in many space groups and settings.

A reflection that has an index along the layer axis of the grid only ((0 0 l) for layers perpendicular to
c) counts twice in shelxl's map when one of the SYMM operators of the .ins reverses that index.  The map
made from shelxl's own .fcf with that weight (fourier.layer_axial) has the Q peaks of shelxl's .res: the same
peaks in the same order to the printed digits, but for a peak or two on a flat ridge; without it, 10-20 of the
20 peaks of the made-up structures here are another, and the strongest is 1-3 % off.  The structures are
made up for the purpose (groups_synth.py) and have a strong peak where an atom was left out.

    env/bin/python -m pytest -m slow tests/shelxl/test_layer_axis.py

The tetragonal, trigonal (with a 2-fold axis or a mirror), hexagonal and cubic groups are not all explained by
it and are not here (section 7 of the findings).
"""

import pytest

from takanawa import fourier
from takanawa.dev import fourier_check as fc, shelxl
from takanawa.shelx import build

import groups_synth as gs

pytestmark = [
    pytest.mark.shelxl,
    pytest.mark.slow,
    pytest.mark.skipif(shelxl.find() is None, reason="shelxl not installed"),
]

GROUPS = [
    "P 1", "P -1",
    "P 1 2 1", "P 1 21 1", "P 1 m 1", "P 1 c 1", "P 1 a 1", "C 1 2 1", "C 1 c 1", "P 1 2/m 1", "P 1 21/m 1",
    "P 1 2/c 1", "P 1 21/c 1", "C 1 2/c 1", "P 1 21/n 1", "I 1 2/a 1", "P 1 1 21/b", "P 21/c 1 1", "P 1 1 2/a",
    "P 2/m 1 1", "P 21 1 1",
    "P 2 2 2", "P 2 2 21", "P 21 21 2", "P 21 21 21", "C 2 2 21", "P m m 2", "P m c 21", "P c a 21", "P n a 21",
    "P n n 2", "A m m 2", "P m m m", "P b a m", "P b c m", "P n n m", "P b c n", "P b c a", "P n m a", "C m c m",
    "I b c a", "P c c n",
    "P 3", "P 31", "R 3 :H", "P -3", "R -3 :H",
]
SEED = 11
_RUNS = {}


def _run(symbol, tmp_path_factory):
    if symbol not in _RUNS:
        ins, hkl = gs.case(symbol, SEED)
        name = symbol.replace(" ", "").replace("/", "o").replace(":", "")
        d = tmp_path_factory.mktemp(name)
        (d / (name + ".ins")).write_text(ins)
        (d / (name + ".hkl")).write_text(hkl)
        shelxl.run(d, name, flags=("-t1",), mem="2g")
        _RUNS[symbol] = {kind: (d / (name + "." + kind)).read_text(encoding="latin-1") for kind in ("res", "lst", "fcf")}
    return _RUNS[symbol]


def _list_from_fcf(out, keep_listed=True):
    xs = build.build(out["res"]).xray_structure
    grid = fc.printed_grid(out["lst"])
    operators = fc.operators_of(out["res"]) if keep_listed else ()
    ours = fc.FcfMap(out["fcf"], xs, grid, operators).peaks(20)
    return fc.compare_peak_lists(fc.q_lines(out["res"]), ours, xs, count=20), xs


@pytest.mark.parametrize("symbol", GROUPS)
def test_the_list_from_shelxls_fcf_is_shelxls(symbol, tmp_path_factory):
    out = _run(symbol, tmp_path_factory)
    result, _ = _list_from_fcf(out)
    assert result.n_wrong <= 3 and not result.misordered and result.max_d_position <= 0.02, fc.format_list(symbol, result)
    # the highest peak of the REM line to its three digits, and the 1-sigma level
    assert fc.compare_rem(out["res"], _rem_of_map(out)) == []


def _rem_of_map(out):
    """A .res-like text with the REM line of the map made from the .fcf, for compare_rem."""
    from takanawa import fourier
    from takanawa.shelx import write_res
    xs = build.build(out["res"]).xray_structure
    grid = fc.printed_grid(out["lst"])
    m = fc.FcfMap(out["fcf"], xs, grid, fc.operators_of(out["res"]))
    lines = m.lines()
    return write_res.rem_peak_line(lines["Highest peak"].height, lines["Deepest hole"].height,
                                   fourier.sigma_level(m.values))


def test_the_weight_matters_where_it_is_given(tmp_path_factory):
    """Without the weight the lists of P222 and P21/c (a along a) differ from shelxl's: the test above would
    not see the rule if the map did not depend on it."""
    out = _run("P 2 2 2", tmp_path_factory)
    with_weight, _ = _list_from_fcf(out)
    without, _ = _list_from_fcf(out, keep_listed=False)
    assert with_weight.n_wrong <= 3 < without.n_wrong


def test_a_centric_group_follows_the_operators_the_ins_lists(tmp_path):
    """P2(1)/c with the improper operator listed instead of the 2(1) axis (X,1/2-Y,1/2+Z): the layer axis b is
    reversed by the operator listed, and the weight appears."""
    ins, hkl = gs.case("P 1 21/c 1", SEED)
    swapped = "\n".join("SYMM X,0.5-Y,0.5+Z" if l.startswith("SYMM") else l for l in ins.split("\n"))
    d = tmp_path / "p21c"
    d.mkdir()
    (d / "x.ins").write_text(swapped)
    (d / "x.hkl").write_text(hkl)
    shelxl.run(d, "x", flags=("-t1",), mem="2g")
    out = {kind: (d / ("x." + kind)).read_text(encoding="latin-1") for kind in ("res", "lst", "fcf")}
    result, xs = _list_from_fcf(out)
    assert result.n_wrong <= 3, fc.format_list("P21/c improper", result)
    layer = fc.printed_grid(out["lst"]).physical_axes()[0]
    assert layer == 1 and fourier.reverses_axis(fc.operators_of(out["res"]), layer)
    # the proper operator would not reverse b: the weight is not there, and the list is not shelxl's
    proper = [op for op in xs.space_group().smx() if op.r().is_unit_mx() is False and op.r().determinant() == 1]
    assert not fourier.reverses_axis(proper, layer)
    without, _ = _list_from_fcf(out, keep_listed=False)
    assert without.n_wrong > 3
