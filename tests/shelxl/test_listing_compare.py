"""takanawa's listing against shelxl (spec §9.2, §9.3): the lines of those sections
have the same layout, the final values agree in their printed digits (wR2, GooF and
Restrained GooF within shelxl's printing noise, D-52), and the most disagreeable reflections
have the same values (listing_check.py).

The exceptions are listed where they are: docs/findings/listing.md.  Runs
shelxl only where it is installed (shelxl's own lines are compared, not kept).
"""

from pathlib import Path

import pytest

from takanawa import reflections
from takanawa.dev import cifref, listing_check, shelxl
from takanawa.shelx import build

import probe

COD = Path(__file__).parents[1] / "data" / "cod"

pytestmark = [
    pytest.mark.shelxl,
    pytest.mark.skipif(shelxl.find() is None, reason="shelxl not installed"),
]

# Both values of Flack x, the number of quotients and shelxl's remarks on them are checked (0.3.0).
# Native restraint table comparisons are in test_restraint_table_compare.py.  Highest peak and Deepest hole are written for an .ins with
# FMAP 2 (their values are compared in test_fourier_compare.py, the layout here)
NOT_YET = set()
# the names where the last row of the table may be one of the reflections that print the same
# Error/esd as the last row of the other table.  2244034 (docs/findings/hfix.md §9): the 50th and
# 51st have Error/esd 2.900498 and 2.900483 (print 2.90 and 2.90), and shelxl keeps the second
KNOWN_TIES = {"2244034"}

# SHEL and OMIT h k l: the probe loses 798 + 2 reflections (shelxl: 1861 unique,
# 800 rejected)
PROBE_CUT = ["SHEL 99 0.9", "OMIT 3 1 0", "OMIT 6 3 0"]


def with_lines_before_hklf(ins, lines):
    out = ins.split("\n")
    k = out.index("HKLF 4")
    return "\n".join(out[:k] + lines + out[k:])


def tied_at_the_end(report):
    """Do the rows that only one of the tables has pair up, and do they all print the Error/esd
    of the last row of both tables (a tie at the printed digits, which no program can order)?"""
    rows = report.table_failures
    only_shelxl = [r.shelxl for r in rows if r.takanawa is None and r.shelxl is not None]
    only_takanawa = [r.takanawa for r in rows if r.shelxl is None and r.takanawa is not None]
    if not rows or len(only_shelxl) + len(only_takanawa) != len(rows) \
            or len(only_shelxl) != len(only_takanawa):
        return False
    last = {min(r.shelxl[3] for r in report.table if r.shelxl),
            min(r.takanawa[3] for r in report.table if r.takanawa)}
    return len(last) == 1 and {row[3] for row in only_shelxl + only_takanawa} == last


def check_listing(tmp_path, ins, hkl, name):
    out = listing_check.run_both(ins, hkl, tmp_path, name, mem="2g")
    report = listing_check.check(out["shelxl"][0], out["shelxl"][1],
                                 out["takanawa"][0], out["takanawa"][1], name,
                                 symmetry=out["symmetry"], ties=out["ties"])
    print(listing_check.format_report(report))
    failures = [p for p in report.pairs if p.kind not in NOT_YET
                and (not p.layout_ok or p.values_ok is False)]
    assert failures == [], listing_check.format_report(report)
    if report.table_failures and name.split("_")[0] in KNOWN_TIES and tied_at_the_end(report):
        pass
    else:
        assert report.table_failures == [], listing_check.format_report(report)
    assert report.extra == [], report.extra
    return report


def test_probe_listing_agrees_with_shelxl(tmp_path):
    ins = probe.ins_text(ls_cycles=10)
    report = check_listing(tmp_path, ins, probe.hkl_text(ins), "probe")
    assert report.table and all(r.ok for r in report.table)


def test_probe_with_omit_hkl_agrees_with_shelxl(tmp_path):
    ins = with_lines_before_hklf(probe.ins_text(ls_cycles=10), PROBE_CUT)
    report = check_listing(tmp_path, ins, probe.hkl_text(ins), "probe_omit")
    data = [p for p in report.pairs if p.kind == "data"]
    assert len(data) == 1 and " 1861 unique," in data[0].shelxl, data
    assert " 0 suppressed" in data[0].shelxl


@pytest.mark.slow
@pytest.mark.skipif(not COD.exists(), reason="COD structures not in tests/data/cod")
@pytest.mark.parametrize("cod_id", ["1573263", "2244206", "2244034"])
def test_cod_listing_agrees_with_shelxl(cod_id, tmp_path):
    d = cifref.read_deposit(COD / ("%s.cif" % cod_id))
    ins = shelxl.edited(d.res_text, drop={"ACTA"}, ls_cycles=10)
    check_listing(tmp_path, ins, d.hkl_text, cod_id)


def class_representatives(d, n):
    """The representatives (the largest (l, k, h)) of the first n classes of the
    data of a deposit: the indices that shelxl matches an OMIT h k l with
    (docs/findings/omit.md)."""
    model = build.build(d.res_text)
    cs = model.xray_structure.crystal_symmetry()
    raw = reflections.read_hklf4(d.hkl_text, cs)
    fo, report = reflections.prepare(raw, model.wavelength,
                                     reflections.options_for(model))
    reps = []
    for h in fo.indices():
        r = reflections.representative(h, cs.space_group(),
                                       friedel=not report.anomalous_flag)
        if r not in reps:
            reps.append(r)
        if len(reps) == n:
            break
    return reps


@pytest.mark.slow
@pytest.mark.skipif(not COD.exists(), reason="COD structures not in tests/data/cod")
def test_cod_omit_hkl_with_equivalents_agrees_with_shelxl(tmp_path):
    # 1573263 is centrosymmetric: the class holds the Friedel opposites.  Two OMIT
    # of two different classes (their representatives), and the opposite of the
    # first, which is not its representative and removes nothing.  unique, R(int)
    # and R(sigma) are those of the rest
    d = cifref.read_deposit(COD / "1573263.cif")
    reps = class_representatives(d, 2)
    assert len(reps) == 2 and reps[0] != reps[1]
    opposite = tuple(-v for v in reps[0])
    cut = ["OMIT %d %d %d" % h for h in reps] + ["OMIT %d %d %d" % opposite]
    ins = with_lines_before_hklf(
        shelxl.edited(d.res_text, drop={"ACTA"}, ls_cycles=10), cut)
    report = check_listing(tmp_path, ins, d.hkl_text, "1573263_omit")
    # the final line: wR2, GooF and Restrained GooF within the printing noise (D-52)
    pair = next(p for p in report.pairs if p.kind == "final wR2")
    assert pair.values_ok, pair


@pytest.mark.slow
@pytest.mark.skipif(not COD.exists(), reason="COD structures not in tests/data/cod")
def test_cod_omit_hkl_non_representatives_remove_nothing_agrees_with_shelxl(tmp_path):
    # 2244206 (P2_1 2_1 2_1, not centrosymmetric): the representative of the class
    # (-10, 3, 4) removes the class; the other members (10, 3, -4) and (-10, -3, -4)
    # are not representatives and remove nothing (docs/findings/omit.md)
    d = cifref.read_deposit(COD / "2244206.cif")
    cut = ["OMIT -10 3 4", "OMIT 10 3 -4", "OMIT -10 -3 -4"]
    ins = with_lines_before_hklf(
        shelxl.edited(d.res_text, drop={"ACTA"}, ls_cycles=10), cut)
    check_listing(tmp_path, ins, d.hkl_text, "2244206_omit")


@pytest.mark.slow
@pytest.mark.skipif(not COD.exists(), reason="COD structures not in tests/data/cod")
def test_cod_omit_hkl_removes_one_friedel_opposite_shelxl(tmp_path):
    # 2244034 (P1, not centrosymmetric): OMIT (-8, -1, 2) removes that reflection
    # only; its Friedel opposite (8, 1, -2), which is in the data, stays
    d = cifref.read_deposit(COD / "2244034.cif")
    ins = with_lines_before_hklf(
        shelxl.edited(d.res_text, drop={"ACTA"}, ls_cycles=10), ["OMIT -8 -1 2"])
    report = check_listing(tmp_path, ins, d.hkl_text, "2244034_omit")
    data = [p for p in report.pairs if p.kind == "data"]
    assert len(data) == 1 and " 4419 unique," in data[0].shelxl, data
