"""The diagnostic sections of takanawa's name.lst against shelxl's (step L-6e, docs/findings/listing-diagnostics.md):
the first summary of restraints (MORE 3), the idealized hydrogen atoms before each cycle and before the final
calculation, the analysis of variance, the Q peaks with their nearest atoms and the shortest distances between peaks.

COD 2244206 (P2(1)2(1)2(1), a sugar with riding H and CH3 groups, a sulfonyl azide) and COD 2023085 (Pbca, Au and
Cl), refined for two cycles by both programs.  The criteria are those of takanawa.dev.listing_diagnostics_check
(spec section 2): the form of every line (digits as '#') and the blank lines in front of the headings must agree; the
values within the rounding and the tolerances that the check names (a Q peak and an atom of a table are values that
the refinement moved by a few thousandths).  What is left out and why:

- the boundaries of the groups of the analysis of variance and the numbers in them: a group of shelxl can differ from
  takanawa's, usually by a step of 0.001 and by more where the input has few reflections (the rule for the boundaries
  agrees with shelxl for about nine boundaries in ten, docs/findings/listing-diagnostics.md, sections 2.1 and 13), so
  the test asks for most of the boundaries and for the values of the groups whose numbers are the same;
- the ^a marks of the PART of the nearest atoms, which the check leaves out of the form.

Runs shelxl; skipped where it is not installed."""

import sys
from pathlib import Path

import pytest

from takanawa.dev import cifref, compare, listing_diagnostics_check as ldc, listing_format_check as lfc, shelxl

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts" / "dev"))

pytestmark = [pytest.mark.shelxl, pytest.mark.skipif(shelxl.find() is None, reason="shelxl not installed")]

COD = ROOT / "tests" / "data" / "cod"
DROP = {"ACTA", "MORE", "BOND", "CONF", "HTAB", "MPLA", "RTAB", "EQIV", "LIST", "FMAP", "PLAN", "DFIX", "DANG", "SADI",
        "SAME", "DELU", "SIMU", "RIGU", "ISOR", "FLAT", "CHIV"}

CASES = {
    "2244206": ["MORE 3", "FMAP 2", "PLAN 12", "DFIX 1.43 0.02 C1 O5", "DANG 2.40 0.04 C2 O5",
                "SADI 0.02 C3 C4 C4 C6", "FLAT 0.1 C1 C2 O5 C9 O4", "DELU 0.01 0.01", "SIMU 0.04", "RIGU"],
    "2023085": ["MORE 3", "FMAP 2", "PLAN 8", "DELU 0.01 0.01", "SIMU 0.04 0.08"],
}


def run_case(tmp_path, cif, cycles, extra=()):
    d = cifref.read_deposit(COD / (cif + ".cif"))
    ins = shelxl.edited(d.res_text, drop=DROP, add=list(CASES[cif]) + list(extra), ls_cycles=cycles)
    if cycles:
        ins = shelxl.with_disp(ins, compare.learn_disp(ins, d.hkl_text, tmp_path / "disp", cif, mem="2g"))
    return lfc.run_both(ins, d.hkl_text, tmp_path, cif)


def compared(out):
    s, t = out["shelxl"][1], out["takanawa"][1]
    return s, t, *ldc.differences(s, t)


def test_the_sections_are_in_both_listings_with_the_same_form_and_the_summary_and_the_hydrogen_atoms_agree(tmp_path):
    out = run_case(tmp_path, "2244206", 2)
    s, t, differences, counts = compared(out)
    a, b = ldc.sections(s), ldc.sections(t)
    assert sorted(a) == sorted(b) == ["hydrogens", "pairs", "qpeaks", "summary", "variance"]
    assert len(a["hydrogens"]) == len(b["hydrogens"]) == 3        # before cycle 1, 2 and the final calculation
    # the form of every section and the blank lines in front of the headings
    assert [d for d in differences if d[1] in ("form", "number of lines", "number of blocks",
                                                 "blank lines before the heading")] == []
    assert counts["form_ok"] == counts["sections"]
    # the pairs of the summary (the line breaks of the long lines of DELU, SIMU and RIGU are not compared: the rule of
    # shelxl for the number of pairs in a line was not found) and the hydrogen atoms
    assert counts["items_ok"] == counts["items"] > 0
    assert counts["lines_ok"] >= 0.5 * counts["lines"]
    # the Q peaks and their nearest atoms, the shortest distances
    assert counts["peaks_ok"] == counts["peaks"] > 0 and counts["neighbours_ok"] == counts["neighbours"]
    assert counts["pairs_ok"] >= 0.95 * counts["pairs"] > 0


def test_the_groups_of_the_analysis_of_variance_agree_where_the_boundaries_do(tmp_path):
    out = run_case(tmp_path, "2244206", 2)
    s, t, differences, counts = compared(out)
    # step L-6r (review 5): the tolerances are 0.6 % of the GooF and 0.002 of K (listing_diagnostics_check.
    # VARIANCE_TOLERANCE), the share of the values that agree 95 % (it was 90 %), and no group has two of its values
    # off (a group that differs systematically would not be seen in the share)
    assert counts["edges_ok"] >= 0.9 * counts["edges"]
    assert counts["values_ok"] >= 0.95 * counts["values"] > 0
    assert counts["groups_off"] == 0, [d for d in differences if d[0] == "variance"]


def test_a_second_structure_with_heavy_atoms_has_the_same_sections(tmp_path):
    out = run_case(tmp_path, "2023085", 2)
    s, t, differences, counts = compared(out)
    assert [d for d in differences if d[1] in ("form", "number of lines", "number of blocks",
                                                 "blank lines before the heading")] == []
    assert counts["peaks_ok"] == counts["peaks"] > 0
    assert counts["edges_ok"] >= 0.9 * counts["edges"]
    assert counts["values_ok"] >= 0.95 * counts["values"] > 0
    assert counts["groups_off"] == 0, [d for d in differences if d[0] == "variance"]


def test_with_ls_0_the_hydrogen_atoms_are_listed_once_before_the_final_calculation(tmp_path):
    out = run_case(tmp_path, "2244206", 0)
    s, t, differences, counts = compared(out)
    a, b = ldc.sections(s), ldc.sections(t)
    assert len(a["hydrogens"]) == len(b["hydrogens"]) == 1
    assert [d for d in differences if d[1] in ("form", "number of lines", "number of blocks")] == []


@pytest.mark.parametrize("more, hydrogens, summary", [("-1", 1, 0), ("-2", 3, 1)])
def test_a_negative_more_writes_the_diagnostic_sections_of_its_absolute_value(tmp_path, more, hydrogens, summary):
    # step L-6r: MORE -2 writes the first Summary of restraints and the table of the idealized hydrogen atoms before
    # every cycle, as MORE 2 does (a run of step L-6r: out/l6r/shelxl-A); MORE -1 only the table before the final
    # calculation, as MORE 1.  The probe is not converged after two cycles: the shifts of the hydrogen atoms are not
    # compared (the form of every section and the blank lines in front of the headings are)
    import probe
    base = probe.ins_text(ls_cycles=2)
    ins = shelxl.edited(base, add=["MORE " + more, "DFIX 1.52 0.02 C2 C3", "DANG 2.4 0.04 C1 C3",
                                   "SIMU 0.04 C1 C2 C3", "DELU 0.01 0.01 C1 C2 C3"])
    out = lfc.run_both(ins, probe.hkl_text(base), tmp_path, "t")
    s, t, differences, counts = compared(out)
    a, b = ldc.sections(s), ldc.sections(t)
    assert sorted(a) == sorted(b)
    assert len(a["hydrogens"]) == len(b["hydrogens"]) == hydrogens
    assert ("summary" in a) == ("summary" in b) == bool(summary)
    assert [d for d in differences if d[1] in ("form", "number of lines", "number of blocks",
                                                 "blank lines before the heading")] == []
    assert counts["form_ok"] == counts["sections"]
    if summary:
        assert counts["items_ok"] == counts["items"] > 0


def test_a_signed_fmap_lists_the_holes_among_the_peaks_as_shelxl_does(tmp_path):
    # step L-6r (review 1-6): FMAP -2 puts the deepest holes among the Q peaks (negative heights, and a table of the
    # distances between all of them); the probe converged in 10 cycles, the saved run is out/listing-basics/probe_fmap_minus2
    import probe
    base = probe.ins_text(ls_cycles=10)
    ins = shelxl.edited(base, add=["FMAP -2", "PLAN 10"])
    out = lfc.run_both(ins, probe.hkl_text(base), tmp_path, "t")
    s, t, differences, counts = compared(out)
    a, b = ldc.sections(s), ldc.sections(t)
    assert sorted(a) == sorted(b) and "qpeaks" in a and "pairs" in a
    assert any(line.startswith(" Q") and " -0." in line for line in s.splitlines())       # a hole among the peaks
    assert [d for d in differences if d[1] in ("form", "number of lines", "number of blocks",
                                                 "blank lines before the heading")] == []
    # every peak and hole with its nearest atoms, and the distances between them
    assert counts["peaks_ok"] == counts["peaks"] == 10
    assert counts["neighbours_ok"] == counts["neighbours"] > 0
    assert counts["pairs_ok"] == counts["pairs"] > 0
