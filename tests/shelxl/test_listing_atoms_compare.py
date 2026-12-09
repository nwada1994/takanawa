"""The table of the atoms, the parameter tables and the correlation tables of takanawa's name.lst against
shelxl's (step L-6c, docs/findings/listing-atoms.md).

Made-up structures and a COD structure refined to convergence by both programs, with MORE 3, 2, 1 and 0.  For
each run `agree` checks, with the readers and the criteria of takanawa.dev.listing_atoms_check (spec section 2):

- the table of the atoms: the same atoms, rows of the same form (blank lines and blanks at the end included),
  the values within 0.05 of shelxl's esd, the esds within 1% (a printed esd below 0.0005 within one unit of its
  last digit), and the first column of the esd rows (takanawa's estimate, docs/findings/listing-atoms.md)
  within 3% for most atoms;
- the parameter tables: as many tables, the same rows with the same numbers and names in every one (with MORE
  3; below it in the last, the rows depend on the shifts), the values and esds of the last table as above (the torsion of a rotating group is named: its esd is up to 10%
  off);
- the correlation tables: as many tables, in the last the same pairs with values within 0.01 (a pair at the
  limit of the table may be in one and not in the other).

Runs shelxl; skipped where it is not installed.  The COD run is slow.
"""

import sys
from pathlib import Path

import pytest

from takanawa.dev import cifref, compare, listing_atoms_check as lac, listing_format_check as lfc, shelxl

import probe

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts" / "dev"))
import compare_eadp_exyz as cases  # noqa: E402

pytestmark = [pytest.mark.shelxl, pytest.mark.skipif(shelxl.find() is None, reason="shelxl not installed")]

COD = ROOT / "tests" / "data" / "cod"
FORM = ("names", "row form", "esd row form", "esd row", "title line", "table")


def shown(table):
    return [(n, name) for n, _, _, _, name in table]


def agree(out, more, first_share=0.8, known_coordinate_esds=False):
    """`known_coordinate_esds`: the esds of the coordinates differ as they do in the comparison of the COD run
    of this structure (tests/shelxl/test_cod.py KNOWN, I-9: the origin-fixing weights of a polar axis), by up
    to 3 times the tolerance, and so do the correlations of the coordinates; they are left out."""
    s, t = out["shelxl"][1], out["takanawa"][1]
    more = abs(more)         # MORE -1 and -2 write the tables of MORE 1 and 2 (step L-6r)
    sa, ta = lac.read_atom_table(s), lac.read_atom_table(t)
    if more == 0:
        assert sa is None and ta is None
    else:
        differences, counts = lac.atom_differences(sa, ta)
        if known_coordinate_esds:
            differences = [d for d in differences if not d[0] in ("esd 1", "esd 2", "esd 3", "esd 1 (rounding)",
                                                                  "esd 2 (rounding)", "esd 3 (rounding)")]
        assert differences == [], differences[:6]
        assert counts["atoms"] > 0 and counts["values_ok"] == counts["values"]
        if not known_coordinate_esds:
            assert counts["su_ok"] == counts["su"]
        assert counts["first_ok"] >= first_share * counts["first"], counts
    sp, tp = lac.read_parameter_tables(s), lac.read_parameter_tables(t)
    assert len(sp) == len(tp)
    # below MORE 3 the rows that are listed depend on the shifts, which the programs' first cycles do not share
    # (spec section 2: values on the way to convergence are not compared): the last table, at convergence, is
    assert [shown(table) for table in (sp if more >= 3 else sp[-1:])] == \
        [shown(table) for table in (tp if more >= 3 else tp[-1:])]
    differences, counts = lac.parameter_differences(sp, tp)
    differences = [d for d in differences if not str(d[1]).startswith("tors")]
    if known_coordinate_esds:
        differences = [d for d in differences if not (d[0].startswith("esd") and str(d[1])[:1] in "xyz")]
    assert differences == [], differences[:6]
    sc, tc = lac.read_correlations(s), lac.read_correlations(t)
    differences, counts = lac.correlation_differences(sc, tc)
    if known_coordinate_esds:
        # the correlations between coordinates along the polar axis differ with their esds (up to 0.07 here)
        differences = [d for d in differences if not d[0].startswith("pair")]
    limit = {0: None, 1: 0.5, 2: 0.25}.get(more, 0.1)
    differences = [d for d in differences if not (d[0].startswith("pair") and limit is not None and
                                                  abs(abs(d[2] if d[2] is not None else d[3]) - limit) < 0.003)]
    assert differences == [], differences[:6]
    return sp, sc


def probe_run(tmp_path, more, cycles=10):
    base = probe.ins_text(ls_cycles=cycles)
    ins = base if more is None else shelxl.edited(base, add=["MORE %s" % more])
    return lfc.run_both(ins, probe.hkl_text(base), tmp_path, "probe")


@pytest.mark.parametrize("more", [3, 2, None, 0, -1, -2])
def test_converged_probe_agrees_with_shelxl(tmp_path, more):
    # P2(1)/c with a rotating CH3 (a torsion parameter), a disordered water on a free variable (FVAR 2) and an
    # isotropic U per disordered atom
    out = probe_run(tmp_path, more)
    parameters, correlations = agree(out, 1 if more is None else more)
    if more in (-1, -2):
        # the tables of every cycle that MORE 2 writes and of the last one that MORE 1 writes: as many as the cycles
        # and one, and the table of the correlations after each cycle with MORE -2
        assert len(parameters) == 10 and len(correlations) == (10 if more == -2 else 1)
    if more == 3:
        names = [name for _, name in shown(parameters[-1])]
        assert names[:3] == ["OSF", "FVAR  2", "x  Co1"] and "tors H3A" in names
        assert any(name == "U11 O2A^a" for name in names)
    if more == 0:
        assert len(parameters) == 1


def test_a_run_of_two_cycles_has_the_tables_of_every_cycle(tmp_path):
    out = probe_run(tmp_path, 3, cycles=2)
    sp = lac.read_parameter_tables(out["shelxl"][1])
    tp = lac.read_parameter_tables(out["takanawa"][1])
    assert len(sp) == len(tp) == 2
    assert shown(sp[0]) == shown(tp[0])
    # a table after a cycle and the correlations after it: three blank lines follow the last atom's esds
    assert lac.read_correlations(out["shelxl"][1])[0][0] and lac.read_correlations(out["takanawa"][1])[0][0]


@pytest.mark.parametrize("name", ["t_exyz_same_site", "t_disorder_eadp", "t_riding_h", "h_exyz_p1",
                                  "h_eadp_pbca", "h_disorder_pbca"])
def test_made_up_structures_agree_with_shelxl(tmp_path, name):
    # EXYZ and EADP of two atoms of one site (their U and sof esds equal, no row of the second one's U),
    # PART with EADP and a free variable, riding H with a rotating group, and in P-1, Pbca
    ins, hkl = cases.CASES[name][1]()
    out = lfc.run_both(shelxl.edited(ins, add=["MORE 3"]), hkl, tmp_path, "t")
    agree(out, 3, first_share=0.7)


def test_ls0_has_the_table_without_esds(tmp_path):
    base = probe.ins_text(ls_cycles=0)
    out = lfc.run_both(base, probe.hkl_text(base), tmp_path, "probe")
    sa, ta = lac.read_atom_table(out["shelxl"][1]), lac.read_atom_table(out["takanawa"][1])
    assert sa is not None and all(a.su_row is None for a in sa.atoms) and all(a.su_row is None for a in ta.atoms)
    differences, counts = lac.atom_differences(sa, ta)
    assert differences == [], differences[:6]
    assert "correlation matrix" not in out["takanawa"][1] and "shift/esd  parameter" not in out["takanawa"][1]


@pytest.mark.slow
@pytest.mark.parametrize("cif", ["1573263", "2244034"])
def test_cod_structures_agree_with_shelxl(tmp_path, cif):
    # COD 1573263 is P2(1)/c (the saved inputs of the survey), 2244034 is triclinic
    d = cifref.read_deposit(COD / (cif + ".cif"))
    ins = shelxl.edited(d.res_text, drop={"ACTA", "MORE", "BOND", "CONF", "HTAB", "LIST"}, add=["MORE 3"], ls_cycles=10)
    # both programs get the f', f'' that shelxl uses (spec section 2)
    ins = shelxl.with_disp(ins, compare.learn_disp(ins, d.hkl_text, tmp_path / "disp", cif, mem="2g"))
    out = lfc.run_both(ins, d.hkl_text, tmp_path, cif)
    agree(out, 3, first_share=0.5, known_coordinate_esds=cif == "2244034")
