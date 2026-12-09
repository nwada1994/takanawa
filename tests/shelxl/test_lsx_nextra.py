"""`L.S. n 0 m` and `CGLS n 0 m` (nextra, the m extra parameters of GooF) against shelxl (issue takanawa_private#16, docs/findings/lsx-nextra.md).

shelxl adds nextra to p in GooF, Restrained GooF, the su (the classical Flack x too), the next WGHT and the analysis of variance;
the parameters of the cycle lines and of the REM line, R1, wR2 and the .fcf are those of nextra 0.  What these tests hold takanawa to:
the statistics, the parameters and the su of both programs (compare), the sections of name.lst and of the standard output, the .fcf
and the table of the most disagreeable reflections (test_abin.agree, which is the whole comparison of the ABIN tests), the next
WGHT and the analysis of variance.  That R1, wR2, the parameters and the .fcf of takanawa do not change with nextra is in
tests/unit/test_nextra.py.

Inputs: the synthetic structures of scripts/dev/probe_lsx_nextra.py (six atoms of C in P-1 and P2(1)2(1)2(1), with and without
restraints; probe.py's P2(1)/c structure with riding H, with and without DFIX), the one of test_absolute_structure_observations for the
classical Flack x; the values of nextra are a large one, a negative one, a fraction and 13; CGLS with nextra 0 and 100.  The COD
structures with ABIN and their real `L.S. n 0 m` lines (2023248 26, 2023273 111, 2023029 13; 2023029 and 2023343 were not used to set
any rule) are in test_abin.py (`-m slow`).
"""

import io
import os
import re
import sys
from pathlib import Path

import pytest

from takanawa import job
from takanawa.dev import cifref, shelxl

import test_abin as ab

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts" / "dev"))
import probe_lsx_nextra as probe          # noqa: E402

pytestmark = ab.pytestmark


def synthetic(name):
    ins, hkl = probe.cases()[name]()
    return ins, hkl.rstrip("\n").split("\n")


def agree_with_nextra(tmp_path, name, nextra, keyword=None, known=(), **kwargs):
    ins, lines = synthetic(name)
    text = probe.with_extra(ins, nextra, keyword=keyword)
    ab.agree(tmp_path, text, lines, None, name="x", known=known, **kwargs)


@pytest.mark.parametrize("nextra", ["100", "-5", "2.5"])
def test_nextra_agrees_with_shelxl(tmp_path, nextra):
    agree_with_nextra(tmp_path, "micro", nextra)


def test_nextra_with_restraints_agrees_with_shelxl(tmp_path):
    agree_with_nextra(tmp_path, "micro_dfix", "100")


def test_nextra_of_a_data_set_with_friedel_pairs_agrees_with_shelxl(tmp_path):
    agree_with_nextra(tmp_path, "micro_nonpolar", "100")


def test_nextra_at_l_s_0_agrees_with_shelxl(tmp_path):
    """The table of the most disagreeable reflections is left out: at L.S. 0 with an osf far from the scale of the data it is the open
    question I-25 of the spec (it differs from shelxl's with nextra 0 too)."""
    agree_with_nextra(tmp_path, "micro_ls0", "100", table=False)


def with_cycles(ins, cycles):
    return re.sub(r"(?m)^L\.S\. \d+", "L.S. %d" % cycles, ins)


@pytest.mark.parametrize("nextra", ["0", "100"])
def test_nextra_with_cgls_agrees_with_shelxl(tmp_path, nextra):
    """CGLS 300: takanawa solves the full matrix and shelxl's conjugate gradients are not quite at the minimum after 300 cycles (30 leave
    50 parameters apart); eight U differ by one unit of their last digit, with nextra 0 as with nextra 100, which are known here."""
    ins, lines = synthetic("micro")
    text = probe.with_extra(with_cycles(ins, 300), nextra, keyword="CGLS")
    ab.agree(tmp_path, text, lines, None, name="x", known={r"^(C2 U1[12]|C3 U(22|23|12)|C4 U1[12]|C5 U22)$": 1.1e-5})


FLACK = re.compile(r" Flack x =\s*([-\d.]+)\((\d+)\) by classical fit to all intensities")


@pytest.mark.parametrize("seed", [79, 73])
def test_nextra_in_the_classical_flack_x_agrees_with_shelxl(tmp_path, seed):
    """The synthetic structure of test_absolute_structure_observations (P2(1)2(1)2(1), S with f'', L.S. 1), whose classical Flack x
    agrees with shelxl's within one digit of the su: with nextra 0 and 100 it still does, and the su grows with nextra (its divisor
    takes nextra as the su of the parameters do).  The synthetic `flack` and `flack_polar` of the probe were left out: they differ from
    shelxl with nextra 0 too (the Parsons line, and the coordinates along the polar axis)."""
    from probe_twin_synth import case
    from takanawa.dev import listing_check

    ins, hkl = case(seed, 0, cycles=1)
    ins = ins.replace("TWIN\nBASF 0.2\n", "")
    su = {}
    for nextra in ("0", "100"):
        directory = tmp_path / nextra
        directory.mkdir()
        out = listing_check.run_both(probe.with_extra(ins, nextra), hkl, directory, "x")
        values = []
        for program in ("shelxl", "takanawa"):
            match = FLACK.search(out[program][1])
            assert match, program
            values.append((float(match.group(1)), int(match.group(2))))
        assert abs(values[0][0] - values[1][0]) < values[0][1] * 0.001 * 0.05 + 0.001, values
        assert abs(values[0][1] - values[1][1]) <= 1, values
        su[nextra] = values
    assert su["100"][0][1] > su["0"][0][1] and su["100"][1][1] > su["0"][1][1], su


@pytest.mark.parametrize("name", ["probe", "probe_dfix"])
def test_nextra_of_a_structure_with_restraints_and_hydrogen_atoms_agrees_with_shelxl(tmp_path, name):
    agree_with_nextra(tmp_path, name, "13")


def test_nextra_in_the_wght_suggestion_and_the_analysis_of_variance_agrees_with_shelxl(tmp_path):
    """COD 2244206 with the restraints of test_listing_diagnostics_compare, L.S. 2, nextra 100: the GooF line, the next WGHT (b
    different from 0; shelxl 0.0581 0.1921, the same four decimals here) and every value of the analysis of variance agree with
    shelxl's (review of issue takanawa_private#16, M1: test_abin.agree does not compare these values)."""
    import test_listing_diagnostics_compare as dc
    from takanawa.dev import compare, listing_diagnostics_check as ldc, listing_format_check as lfc

    deposit = cifref.read_deposit(dc.COD / "2244206.cif")
    ins = shelxl.edited(deposit.res_text, drop=dc.DROP, add=list(dc.CASES["2244206"]), ls_cycles=2)
    ins = shelxl.with_disp(ins, compare.learn_disp(ins, deposit.hkl_text, tmp_path / "disp", "2244206", mem="2g"))
    out = lfc.run_both(probe.with_extra(ins, "100"), deposit.hkl_text, tmp_path, "x")
    _, counts = ldc.differences(out["shelxl"][1], out["takanawa"][1])
    assert counts["values_ok"] == counts["values"] > 0 and counts["groups_off"] == 0, counts
    goof = [[line for line in out[p][1].splitlines() if "GooF = S" in line][-1] for p in ("shelxl", "takanawa")]
    assert goof[0] == goof[1], goof
    s, t = (shelxl.read_suggestion((tmp_path / p / "x.res").read_text(encoding="latin-1")) for p in ("shelxl", "takanawa"))
    assert s[1] != 0 and abs(s[0] - t[0]) <= 1.5e-4 and abs(s[1] - t[1]) <= 1.5e-4, (s, t)


class Prefixes(tuple):
    """Kinds of listing_format_check named by their start (`kind in Prefixes(...)`)."""

    def __contains__(self, kind):
        return any(kind.startswith(p) for p in self)


@pytest.mark.parametrize("variant", ["inversion twin", "EXTI", "SWAT"])
def test_nextra_with_an_inversion_twin_exti_and_swat_agrees_with_shelxl(tmp_path, variant):
    """nextra 100 with the corrections whose su it goes through (review of issue takanawa_private#16, M2).  The inversion twin and EXTI are the
    P2(1)2(1)2(1) structure of probe_twin_synth (L.S. 6), SWAT the P-1 case t-p-1-14b of probe_swat.  The differences named here
    are the same with nextra 0: with EXTI takanawa does not write the Parsons line and one cycle line of wR2 differs, with SWAT one
    blank line of name.lst."""
    from probe_twin_synth import case
    import probe_swat as ps

    known_check, known_format = (), ()
    if variant == "SWAT":
        ins, hkl, _ = ps.case("t-p-1-14b")
        known_format = Prefixes(("blank lines (name.lst,",))     # the kind carries the count of the pairs
    else:
        ins, hkl = case(79, 0, cycles=6)
        if variant == "EXTI":
            ins = ins.replace("TWIN\nBASF 0.2\n", "").replace("FVAR 1.0", "EXTI 0.02\nFVAR 1.0")
            known_check = ("Parsons x", "cycle wR2")
    ab.agree(tmp_path, probe.with_extra(ins, "100"), hkl.rstrip("\n").split("\n"), None, name="x",
             known_check=known_check, known_format=known_format)
