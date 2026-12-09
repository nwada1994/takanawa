"""The tables of the geometry of takanawa's name.lst against shelxl's (step L-6d, docs/findings/listing-geometry.md):
the torsion angles of CONF, the tables of RTAB (TORS, DIST, ANGL), the specified hydrogen bonds of `HTAB D A`, the
least-squares planes of MPLA and the table of the HTAB search, and the REM and HTAB lines that shelxl appends to the .res.

COD 2244206 (P2(1)2(1)2(1), a rigid sugar ring system with a sulfonyl azide), 2023085 (Pbca, Au and Cl: distances and
angles about Au, CONF with the limit of 2.4 A) and 2244034 (P1, O-H...Cl, N-H...O, C-H...F), refined for a few cycles
and at L.S. 0 by both programs.  The criteria are those of takanawa.dev.listing_geometry_check (spec section 2):
the form (heading, blank lines, digits of every line), the values within 0.05 of shelxl's su and the rounding of the
last digit, the su within 1 %.  Two things are left out of the comparison and named here:

- the su of the angle between planes, whose formula in shelxl ("approximate esd") was not found (takanawa's agrees
  above 50 degrees);
- the table of the HTAB search with L.S. 2 or more where shelxl leaves out a contact that meets its conditions
  (listing-geometry.md): the comparison of that table is for the structure of the survey, 2244206, in which the
  two programs agree.

Runs shelxl; skipped where it is not installed.
"""

import re
import sys
from pathlib import Path

import pytest

from takanawa.dev import cifref, compare, listing_format_check as lfc, listing_geometry_check as lgc, shelxl

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts" / "dev"))

pytestmark = [pytest.mark.shelxl, pytest.mark.skipif(shelxl.find() is None, reason="shelxl not installed")]

COD = ROOT / "tests" / "data" / "cod"
DROP = {"ACTA", "MORE", "BOND", "CONF", "HTAB", "MPLA", "RTAB", "EQIV", "LIST", "FMAP", "PLAN"}

CASES = {
    # the instructions of the input of the survey (out/l6survey/nc_conf_htab)
    "2244206": ["BOND $H", "CONF", "HTAB", "MPLA O1 C1 C2 C3 C4 C5", "MPLA C2 C1 O5 C9 O4", "MPLA O2 O3 C3 C4 C6",
                "MPLA 4 C2 C1 O5 C9 O4", "MPLA 4 O2 O3 C3 C4 C6", "MPLA 3 O3 C4 C6 O2 C3",
                "RTAB tors C2 C1 C12 O6", "RTAB tors C1 C12 O6 S1", "RTAB tors C12 O6 S1 N1", "RTAB tors O6 S1 N1 N2"],
    "2023085": ["BOND $H", "CONF 2.4", "EQIV $1 -x+1/2, y+1/2, z", "EQIV $2 x+1/2, -y+1/2, -z",
                "EQIV $3 -x+1, y+1/2, -z+1/2", "EQIV $4 x+1/2, y, -z+1/2", "EQIV $5 -x+1/2, y-1/2, z",
                "HTAB N11 Cl1_$1", "HTAB C15 Cl1_$1", "HTAB C13 Cl2_$2", "HTAB C15 Cl3_$3", "HTAB C15 Cl3_$4",
                "HTAB C16 Cl3_$1", "RTAB DIST Au1 Au1_$1", "RTAB DIST Au1 Au1_$5", "RTAB DIST Au1 Cl2_$5",
                "RTAB DIST Au1 Cl3_$1", "RTAB DIST Cl1 Cl2_$5", "RTAB ANGL Au1 Cl1 Cl2_$5", "RTAB DIST Cl2 Au1_$1",
                "RTAB ANGL Au1 Cl2 Au1_$1", "RTAB DIST Cl2 CL3_$1", "RTAB ANGL Au1 Cl2 Cl3_$1",
                "RTAB DIST Cl3 Au1_$5", "RTAB ANGL Au1 Cl3 Au1_$5", "RTAB DIST Cl3 Cl2_$5", "RTAB ANGL Au1 Cl3 Cl2_$5"],
    "2244034": ["BOND $H", "CONF", "EQIV $2 +X,1+Y,-1+Z", "EQIV $3 +X,-1+Y,+Z", "EQIV $5 -1+X,+Y,+Z", "EQIV $6 +X,1+Y,+Z",
                "HTAB O2 O3", "HTAB N3 O1_$2", "HTAB N3 Cl1", "HTAB C10 F1_$3", "HTAB C14 F1", "HTAB O4 Cl1",
                "HTAB O6 Cl1_$6", "HTAB C16 Cl1_$5"],
}
ANGLE = "Angle to previous plane (with approximate esd)"


def without_plane_angles(text):
    """The listing without the lines of the angle between two planes: the su of it is not compared (see above)."""
    return "\n".join(line for line in text.split("\n") if ANGLE not in line)


def run_case(tmp_path, cif, cycles, extra=(), cgls=False):
    d = cifref.read_deposit(COD / (cif + ".cif"))
    ins = shelxl.edited(d.res_text, drop=DROP, add=list(CASES[cif]) + list(extra), ls_cycles=cycles)
    if cycles:
        ins = shelxl.with_disp(ins, compare.learn_disp(ins, d.hkl_text, tmp_path / "disp", cif, mem="2g"))
    if cgls:
        ins = ins.replace("L.S. %d" % cycles, "CGLS %d" % cycles)
        assert "CGLS %d" % cycles in ins
    return lfc.run_both(ins, d.hkl_text, tmp_path, cif)


def agree(out, kinds):
    """The tables of `kinds` are in both listings with equal form and values within the criteria."""
    s, t = without_plane_angles(out["shelxl"][1]), without_plane_angles(out["takanawa"][1])
    a, b = lgc.sections(s), lgc.sections(t)
    for kind in kinds:
        assert kind in a and kind in b, (kind, sorted(a), sorted(b))
    differences, counts = lgc.differences(s, t)
    assert [d for d in differences if d[0] in kinds] == [], differences[:6]
    return counts


@pytest.mark.parametrize("cycles", [2, 0])
def test_sugar_sulfonyl_azide_has_conf_rtab_mpla_and_the_hydrogen_bonds_of_the_search(tmp_path, cycles):
    out = run_case(tmp_path, "2244206", cycles)
    counts = agree(out, ("conf", "TORS", "mpla", "htab"))
    assert counts["tables"] >= 4 and counts["values_ok"] == counts["values"]
    if cycles == 0:
        # no su in any table, as L.S. 0 has none
        assert counts["su"] == 0
    else:
        assert counts["su_ok"] == counts["su"]
    # the REM and HTAB lines of the .res: the lines SHELXL appends after the WGHT
    shelxl_res = (tmp_path / "shelxl" / "2244206.res").read_text(encoding="latin-1").split("\n")
    takanawa_res = (tmp_path / "takanawa" / "2244206.res").read_text(encoding="latin-1").split("\n")
    marker = "REM Instructions for potential hydrogen bonds"

    def appended(lines):
        # the last one: the deposited .res has the REM line of the first run before the atoms
        return lines[len(lines) - 1 - lines[::-1].index(marker):]
    assert appended(shelxl_res) == appended(takanawa_res)


def test_cgls_writes_the_tables_without_su_as_ls_0_does(tmp_path):
    # step L-6r: SHELXL's conjugate gradients give no covariance matrix, so its BOND, CONF, RTAB, HTAB and MPLA tables
    # have no su (the form of L.S. 0: out/l6r/cgls); takanawa solves the full matrix but writes none either
    out = run_case(tmp_path, "2244206", 2, cgls=True)
    counts = agree(out, ("conf", "TORS", "mpla", "htab"))
    assert counts["tables"] >= 4 and counts["values_ok"] == counts["values"]
    for program in ("shelxl", "takanawa"):
        tables = lgc.sections(without_plane_angles(out[program][1]))
        assert tables and not [line for lines in tables.values() for line in lines if re.search(r"\d\(\d+\)", line)]


def test_cgls_writes_distances_angles_and_planes_without_su_in_the_form_of_ls_0(tmp_path):
    # step L-6r (a run on the probe: out/l6r/cgls): the RTAB tables of distances and angles and MPLA, converged
    import probe
    base = probe.ins_text(ls_cycles=10)
    ins = shelxl.edited(base, add=["BOND $H", "RTAB DIST C1 C2", "RTAB ANGL C1 C2 C3", "RTAB TORS C1 C2 C3 O1",
                                   "MPLA C1 C2 C3 O1"]).replace("L.S. 10", "CGLS 10")
    out = lfc.run_both(ins, probe.hkl_text(base), tmp_path, "probe_cgls")
    counts = agree(out, ("DIST", "ANGL", "TORS", "mpla"))
    assert counts["tables"] >= 4 and counts["values_ok"] == counts["values"] and counts["su"] == 0


def test_the_tables_are_written_with_more_0_as_with_the_other_more(tmp_path):
    # shelxl leaves out some sections with MORE 0 (the connectivity table, the principal values), not these
    out = run_case(tmp_path, "2244206", 2, extra=["MORE 0"])
    counts = agree(out, ("conf", "TORS", "mpla", "htab"))
    assert counts["tables"] >= 4 and counts["values_ok"] == counts["values"]


def test_cgls_writes_the_specified_hydrogen_bonds_without_su(tmp_path):
    # step L-6r: the rows of `HTAB D A` (with EQIV) and the torsion angles of CONF in the form of L.S. 0 under CGLS
    out = run_case(tmp_path, "2023085", 3, cgls=True)
    counts = agree(out, ("conf", "DIST", "ANGL", "specified"))
    assert counts["tables"] >= 4 and counts["values_ok"] == counts["values"] and counts["su"] == 0


def test_au_chloride_has_distances_angles_and_the_specified_bonds_with_conf_limit_2_4(tmp_path):
    out = run_case(tmp_path, "2023085", 4)
    counts = agree(out, ("conf", "DIST", "ANGL", "specified"))
    assert counts["values_ok"] == counts["values"] and counts["su_ok"] == counts["su"]


@pytest.mark.slow
def test_triclinic_salt_has_the_specified_bonds_and_conf(tmp_path):
    out = run_case(tmp_path, "2244034", 4)
    agree(out, ("conf", "specified"))
