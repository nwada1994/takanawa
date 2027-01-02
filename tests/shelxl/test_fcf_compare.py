"""takanawa's .fcf against shelxl's (spec §2, §9.4; docs/findings/fcf.md).

The header (title, list code, symmetry in shelxl's order, cell, F(000), maximum
|F|, resolution), the reflections (same order) and Fc^2 and the phase within
the limits of spec §2 are checked with fcf_check.compare.  Runs shelxl only
where it is installed.
"""

from pathlib import Path

import pytest

from takanawa.dev import cifref, compare, fcf_check, listing_check, shelxl
from takanawa.shelx import build, insfile

import probe

COD = Path(__file__).parents[1] / "data" / "cod"

pytestmark = [
    pytest.mark.shelxl,
    pytest.mark.skipif(shelxl.find() is None, reason="shelxl not installed"),
]


def with_list(ins, list_code):
    """The .ins with every LIST instruction (the deposits have some, in any case)
    replaced by `LIST list_code`, put before HKLF."""
    lines = shelxl.edited(ins, drop={"LIST"}).split("\n")
    k = next(i for i, line in enumerate(lines) if line.upper().startswith("HKLF"))
    return "\n".join(lines[:k] + ["LIST %d" % list_code] + lines[k:])


def run_and_compare(tmp_path, ins, hkl, name, list_code=None):
    """shelxl and takanawa on the same input; the .fcf of LIST `list_code` (or the
    default LIST 6 when None) compared with fcf_check."""
    if list_code is not None:
        ins = with_list(ins, list_code)
    out = listing_check.run_both(ins, hkl, tmp_path, name)
    assert out["shelxl_fcf"] and out["takanawa_fcf"], name
    rep = fcf_check.compare(out["shelxl_fcf"], out["takanawa_fcf"], name)
    print(fcf_check.format_report(rep))
    return rep


def test_probe_fcf_list6_agrees_with_shelxl(tmp_path):
    ins = probe.ins_text(ls_cycles=10)
    rep = run_and_compare(tmp_path, ins, probe.hkl_text(ins), "probe_fcf6")
    assert rep.header == [] and rep.same_reflections, rep
    assert rep.fc2_over == 0 and rep.phase_over == 0, fcf_check.format_report(rep)
    assert rep.fo2_over == 0 and rep.sigma_over == 0, fcf_check.format_report(rep)


def test_probe_fcf_list4_agrees_with_shelxl(tmp_path):
    ins = probe.ins_text(ls_cycles=10)
    rep = run_and_compare(tmp_path, ins, probe.hkl_text(ins), "probe_fcf4", list_code=4)
    assert rep.header == [] and rep.same_reflections, rep
    assert rep.fc2_over == 0, fcf_check.format_report(rep)
    # LIST 4 gives Fo^2 and sigma too, and they are judged (review of step 28b)
    assert rep.fo2_over == 0 and rep.sigma_over == 0, fcf_check.format_report(rep)


# ---------------------------------------------------------------- centring

# (LATT, the SYMM generators, the cell): the symmetry of the .fcf is written in
# shelxl's order (centring outermost, the point operators inside, then for a
# centrosymmetric LATT (positive) the inversion, docs/findings/fcf.md)
MONOCLINIC = (8.0, 9.0, 10.0, 90.0, 100.0, 90.0)
HEXAGONAL = (9.0, 9.0, 12.0, 90.0, 90.0, 120.0)
CENTRING_CASES = [
    (1, ["-X,0.5+Y,0.5-Z"], MONOCLINIC),
    (-1, ["-X,0.5+Y,0.5-Z"], MONOCLINIC),
    (2, ["-X,Y,-Z"], MONOCLINIC),
    (-2, ["-X,Y,-Z"], MONOCLINIC),
    (3, ["-Y,X-Y,Z", "-X+Y,-X,Z"], HEXAGONAL),      # SYMM lists every operator
    (-3, ["-Y,X-Y,Z", "-X+Y,-X,Z"], HEXAGONAL),
    (4, ["-X,Y,-Z"], MONOCLINIC),
    (-4, ["-X,Y,-Z"], MONOCLINIC),
    (5, ["-X,Y,-Z"], MONOCLINIC),
    (-5, ["-X,Y,-Z"], MONOCLINIC),
    (6, ["-X,Y,-Z"], MONOCLINIC),
    (-6, ["-X,Y,-Z"], MONOCLINIC),
    (7, ["-X,Y,-Z"], MONOCLINIC),
    (-7, ["-X,Y,-Z"], MONOCLINIC),
]


def centring_ins(latt, symm, cell):
    """One carbon in a general position.  UNIT is the number of carbons in the cell
    (shelxl's F(000) comes from it, and it must agree with the atoms: shelxl says
    so otherwise); the atom is at x + z = 0.5, so that some structure factors of
    the model vanish exactly (docs/findings/fcf.md)."""
    text = "\n".join([
        "TITL centring test LATT %d" % latt,
        "CELL 0.71073 %.4f %.4f %.4f %.3f %.3f %.3f" % cell,
        "ZERR 1 0.001 0.001 0.001 0 0.01 0",
        "LATT %d" % latt,
        *["SYMM %s" % s for s in symm],
        "SFAC C",
        "DISP $C 0.0033 0.0016 0",
        "UNIT 1",
        "L.S. 0",
        "WGHT 0.1 0",
        "C1 1 0.13 0.21 0.37 11.0 0.05",
        "HKLF 4",
        "END",
        ""])
    n = build.crystal_symmetry(insfile.read(text)).space_group().order_z()
    return text.replace("UNIT 1", "UNIT %d" % n)


def centring_hkl(n=3):
    """Fo^2 = 100 + 7 (h^2 + k^2 + l^2) for all indices in [-n, n], sigma 5; the
    systematic absences of the centring are removed by both programs."""
    lines = []
    for h in range(-n, n + 1):
        for k in range(-n, n + 1):
            for l in range(-n, n + 1):
                if (h, k, l) == (0, 0, 0):
                    continue
                i = 100.0 + 7.0 * (h * h + k * k + l * l)
                lines.append("%4d%4d%4d%8.2f%8.2f%4d" % (h, k, l, i, 5.0, 1))
    lines.append("   0   0   0    0.00    0.00   0")
    return "\n".join(lines) + "\n"


@pytest.mark.parametrize("latt, symm, cell", CENTRING_CASES,
                         ids=["LATT%d" % c[0] for c in CENTRING_CASES])
def test_centring_symmetry_order_agrees_with_shelxl(tmp_path, latt, symm, cell):
    ins = centring_ins(latt, symm, cell)
    rep = run_and_compare(tmp_path, ins, centring_hkl(), "centring_%d" % latt)
    # the operators (their text and order) are in the header, and the reflections
    # are the same ones in the same order
    assert rep.header == [], fcf_check.format_report(rep)
    assert rep.same_reflections and rep.n_rows > 0, fcf_check.format_report(rep)
    assert rep.fc2_over == 0 and rep.phase_over == 0, fcf_check.format_report(rep)
    # Fo'^2 and sigma are not judged here: these inputs have L.S. 0, where the scale of
    # takanawa and shelxl differ (docs/findings/fcf.md §5), and Fo'^2 divides by it


# ---------------------------------------------------------------- the deposited structures

COD_IDS = ["1569783", "1571068", "1573263", "2022811", "2022948", "2023085", "2023249",
           "2243787", "2243923", "2243994", "2244034", "2244157", "2244206"]
# The differences from shelxl beyond the 0.05 sigma of spec §2, with the limit on
# Fc^2 (in sigma(Fo^2)) and the other allowances, and the item that tracks them
# (docs/findings/fcf.md).  Every other structure is within 0.05 sigma.
KNOWN_COD = {}


@pytest.mark.skipif(not COD.exists(), reason="COD structures not in tests/data/cod")
def test_merg3_list4_representatives_agree_with_shelxl(tmp_path):
    # MERG 3 merges the Friedel opposites of a structure that is not centrosymmetric
    # (2244206, P 21 21 21): a LIST 4 class then holds both, and its representative
    # is the largest (l, k, h) of the pair (docs/findings/fcf.md)
    d = cifref.read_deposit(COD / "2244206.cif")
    text = with_list(shelxl.edited(d.res_text, drop={"ACTA", "MERG"}, ls_cycles=10), 4)
    # shelxl writes no CIF with MERG 3 (no ACTA), so the DISP values are learnt from the
    # same input with MERG 2, and written into the .ins (as run_both does)
    disp = compare.learn_disp(text, d.hkl_text, tmp_path / "disp", "x")
    text = shelxl.with_disp(text, disp)
    lines = text.split("\n")
    k = next(i for i, line in enumerate(lines) if line.upper().startswith("HKLF"))
    text = "\n".join(lines[:k] + ["MERG 3"] + lines[k:])
    rep = run_and_compare(tmp_path, text, d.hkl_text, "2244206_merg3")
    assert rep.header == [] and rep.same_reflections and rep.n_rows > 0, \
        fcf_check.format_report(rep)
    assert rep.fc2_over == 0, fcf_check.format_report(rep)
    assert rep.fo2_over == 0 and rep.sigma_over == 0, fcf_check.format_report(rep)


@pytest.mark.slow
@pytest.mark.skipif(not COD.exists(), reason="COD structures not in tests/data/cod")
@pytest.mark.parametrize("list_code", [6, 4])
@pytest.mark.parametrize("cod_id", COD_IDS)
def test_cod_fcf_agrees_with_shelxl(cod_id, list_code, tmp_path):
    d = cifref.read_deposit(COD / ("%s.cif" % cod_id))
    ins = with_list(shelxl.edited(d.res_text, drop={"ACTA"}, ls_cycles=10), list_code)
    out = listing_check.run_both(ins, d.hkl_text, tmp_path, cod_id)
    rep = fcf_check.compare(out["shelxl_fcf"], out["takanawa_fcf"], cod_id)
    print(fcf_check.format_report(rep))
    known = KNOWN_COD.get(cod_id, {})
    assert rep.same_reflections and rep.n_rows > 0, fcf_check.format_report(rep)
    unexpected = [h for h in rep.header if not h.startswith(known.get("header", ()))]
    assert unexpected == [], fcf_check.format_report(rep)
    assert rep.fc2_beyond_max < known.get("fc2", fcf_check.FC2_LIMIT), \
        fcf_check.format_report(rep)
    assert rep.phase_over <= known.get("phase_over", 0), fcf_check.format_report(rep)
    # Fo'^2 (Fo^2 of LIST 4) and sigma are judged like Fc^2 (D-35; LIST 4 since the review of
    # step 28b)
    limit = known.get("fc2", fcf_check.FC2_LIMIT)
    assert rep.fo2_beyond_max < known.get("fo2", limit), fcf_check.format_report(rep)
    assert rep.sigma_beyond_max < known.get("sigma", limit), fcf_check.format_report(rep)


# ---------------------------------------------------------------- LIST 0, a bare LIST and LIST 1

def list_1_rows(text):
    """[(hkl, Fo, Fc, phase)] of a .fcf of LIST 1 (`index h k l fobs Fo fcalc Fc phase`)."""
    rows = []
    for line in text.split("\n"):
        if line:
            words = line.split()
            assert words[0] == "index" and words[4] == "fobs" and words[6] == "fcalc" and len(words) == 9, line
            rows.append((tuple(int(w) for w in words[1:4]), float(words[5]), float(words[7]), float(words[8])))
    return rows


def test_probe_fcf_list1_agrees_with_shelxl(tmp_path):
    """The rows of LIST 6 with Fo (not Fo^2, 0.00 where Fo'^2 is negative) and no header."""
    ins = with_list(probe.ins_text(ls_cycles=10), 1)
    out = listing_check.run_both(ins, probe.hkl_text(ins), tmp_path, "probe_fcf1")
    theirs, ours = list_1_rows(out["shelxl_fcf"]), list_1_rows(out["takanawa_fcf"])
    assert [r[0] for r in theirs] == [r[0] for r in ours]
    for (hkl, fo, fc, phase), (_, our_fo, our_fc, our_phase) in zip(theirs, ours):
        assert abs(fo - our_fo) <= 0.021 and abs(fc - our_fc) <= 0.021, hkl
        if fc >= 1:
            assert abs(phase - our_phase) <= 1.0 or abs(abs(phase - our_phase) - 360) <= 1.0, hkl


@pytest.mark.parametrize("acta, lines, code", [
    (False, ["LIST"], 4), (False, ["LIST 0"], 6), (False, ["LIST 6", "LIST"], 4), (False, ["LIST 4", "LIST 0"], 6),
    (True, ["LIST 6", "LIST 0"], 4),
])
def test_bare_list_and_list_0_give_the_list_of_shelxl(tmp_path, acta, lines, code):
    """A LIST without a number is LIST 4; LIST 0 is as no LIST (4 with ACTA, else 6)."""
    ins = shelxl.edited(probe.ins_text(ls_cycles=4), drop={"LIST"})
    add = (["ACTA"] if acta else []) + lines
    ins = ins.replace("HKLF 4", "\n".join(add + ["HKLF 4"]))
    out = listing_check.run_both(ins, probe.hkl_text(probe.ins_text(ls_cycles=4)), tmp_path, "probe_list")
    for program in ("shelxl", "takanawa"):
        assert "_shelx_refln_list_code          %d\n" % code in out[program + "_fcf"], program
