"""The combinations that crystal-sponge refinements use, against shelxl (docs/findings/sponge-combinations.md).

A crystal-sponge structure has a framework with disordered guests, many restraints (SAME, SADI, DFIX, SIMU, RIGU, ISOR, FLAT ...),
free occupancies with PART, riding groups, a chiral space group, and the options TWIN with BASF (the inversion twin), EXTI and ABIN
(the .fab of SQUEEZE).  Each step of the work lets one more option be added to such an input, and these tests hold it to shelxl:

A. the inversion twin (`TWIN`, `TWIN -1 0 0 0 -1 0 0 0 -1 2`, one BASF) with every restraint, AFIX and HFIX of the plain path;
B. ABIN for a space group that has no centre of symmetry, and with the inversion twin;
C. EXTI with the restraints, the riding groups, the free occupancies, and with the inversion twin.

The inputs are the COD structures of tests/data/cod (CC0) with restraints that their own bonds make (sponge_inputs.restraint_lines),
and made-up structures of the other tests; the structures of the CCDC (tests/data, not in git) are used where they are there.
Both programs start from shelxl's own converged structure, so the comparison is of the minimum and not of the way to it.  A comparison
is of the input with the option and of the same input without it (the control): what the control gets wrong (a difference of the plain
path that has nothing to do with the option) is not charged to the option.
"""

import sys
from pathlib import Path

import numpy as np
import pytest

import sponge_inputs as si
import test_abin as ta
from takanawa.dev import compare, shelxl

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts" / "dev"))
CCDC = ROOT / "tests" / "data"

pytestmark = [pytest.mark.shelxl,
              pytest.mark.skipif(shelxl.find() is None, reason="shelxl not installed")]

KINDS = ["DFIX", "DANG", "SADI", "SIMU", "DELU", "RIGU", "ISOR", "FLAT", "CHIV", "EADP"]
# non-centrosymmetric COD structures that nothing of the twin was tuned with (the inversion twin was tuned with synthetic inputs
# and looked at with 2020017, 2023184 and 2023137): a polar one with riding groups of 13 and 147 together, AFIX 163 and 33,
# a P1, and a P2(1)2(1)2(1) with 13, 23 and 137
COD_NON_CENTRIC = ["2243994", "1571068", "2244034", "2244206"]
POLAR_COD = {"2243994", "1571068", "2244034"}         # Pna2(1), Pca2(1), P1: the origin along the polar axis is not fixed (D-127)


def agrees_as_the_control(option, control, minimum=100, known=()):
    """The option's comparison has no failing item that the control's has not, and compared enough rows (a stop is a failure row).
    `known`: {pattern: bound} of the items that may differ by that much (`test_hklf5.excused`: the origin of a polar group, D-127)."""
    assert sum(row.ok is not None for row in option.rows) > minimum, compare.format_comparison(option)
    excused = {row.item for row in option.failures if ta.t.excused(row, known)}
    new = sorted(set(si.failing_items(option)) - set(si.failing_items(control)) - excused)
    assert not new, "not in the control: %s\n%s" % (new, compare.format_comparison(option))


def twin_rows(result):
    """The rows of BASF (value and su) that a comparison with a twin has."""
    return [row for row in result.rows if row.item in ("BASF", "BASF su")]


# ---- A. the inversion twin ----------------------------------------------------------------------------------------------

@pytest.mark.parametrize("cod", COD_NON_CENTRIC)
def test_inversion_twin_with_restraints_on_cod_agrees_as_without_the_twin(cod, tmp_path):
    deposit = si.cod_deposit(cod)
    lines = si.restraint_lines(deposit.res_text, KINDS)
    assert len(lines) >= 10
    drop = {"ACTA"}
    twin = si.compare_converged(shelxl.edited(deposit.res_text, drop=drop, add=lines + ["TWIN", "BASF 0.2"]),
                                deposit.hkl_text, tmp_path / "twin", basf_start="0.02")
    control = si.compare_converged(shelxl.edited(deposit.res_text, drop=drop, add=lines), deposit.hkl_text, tmp_path / "control")
    assert len(twin_rows(twin)) == 2 and all(row.ok for row in twin_rows(twin)), compare.format_comparison(twin)
    agrees_as_the_control(twin, control)


def test_inversion_twin_with_hfix_agrees_with_shelxl(tmp_path):
    """The riding groups made by HFIX (13 and 147 together, 137, 43 and 23: the pair that was refused) with the twin."""
    import hinputs
    cod = "2243994"
    ins, hkl, groups = hinputs.stripped(cod, ls_cycles=40, directory=si.cod_path(cod).parent)
    assert {mn for mn, _ in groups} >= {13, 147, 137, 43, 23}
    twin = si.compare_converged(shelxl.edited(ins, add=["TWIN", "BASF 0.2"]), hkl, tmp_path / "twin", basf_start="0.02")
    control = si.compare_converged(ins, hkl, tmp_path / "control")
    assert len(twin_rows(twin)) == 2 and all(row.ok for row in twin_rows(twin)), compare.format_comparison(twin)
    agrees_as_the_control(twin, control)


RIDING_GROUPS = "C13,C23,C33,C43,C93,C163,N33,N43_CC,S83,O83"


def test_inversion_twin_with_every_riding_group_agrees_as_without_the_twin(tmp_path):
    """HFIX 13, 23, 33, 43, 93, 163, 83 on made-up groups (P1) with the data of an inversion twin (S83 gives the anomalous signal)."""
    import hinputs
    ins, _ = hinputs.synthetic(RIDING_GROUPS.split(","), u=0.03, fvar="0.9")
    ins = ins.replace("UNIT", "DISP $S 0.3 0.8 0\nUNIT", 1)
    hkl = si.twinned_hkl(ins, 0.3, d_min=0.9, seed=3)
    twin = si.compare_converged(shelxl.edited(ins, add=["TWIN", "BASF 0.2"]), hkl, tmp_path / "twin", cycles_before=60, basf_start="0.1")
    control = si.compare_converged(ins, hkl, tmp_path / "control", cycles_before=60)
    assert len(twin_rows(twin)) == 2 and all(row.ok for row in twin_rows(twin)), compare.format_comparison(twin)
    agrees_as_the_control(twin, control, minimum=100)


def test_inversion_twin_with_the_ring_of_afix_66_agrees_as_without_the_twin(tmp_path):
    """AFIX 66 (the regular hexagon that is fitted) with TWIN alone (BASF fixed at 0.5), in P2(1)."""
    import probe_afix_shapes_compare as probe
    ins, hkl = probe.case(6, 6, "P 1 21 1", 31, .1)
    twin = compare.compare(shelxl.edited(ins, add=["TWIN"]), hkl, tmp_path / "twin", name="cmp", mem="2g")
    control = compare.compare(ins, hkl, tmp_path / "control", name="cmp", mem="2g")
    agrees_as_the_control(twin, control, minimum=40)


def disordered_rings(options):
    """(input, data, name.fab or None): a guest in two components (two residues, PART 1 and 2, occupancies by FVAR 2), each an anisotropic
    AFIX 66 ring with riding hydrogen atoms between its atoms, the restraints of the owner's inputs and EADP on the rings, beside two
    zinc atoms (the anomalous signal) and four solvent atoms in P2(1)2(1)2(1).  The data are those of an inversion twin of 0.3; with EXTI
    they have an extinction; with ABIN the solvent atoms are in name.fab and not in the model."""
    import residue_synth as rs

    def text(shake, restraints=()):
        b = rs.disordered_guests("two_residues", shake=shake, cycles=40, latt=-1, rigid=66, methyl=True)
        frame = [("ZN1", 3.2, 4.1, 5.6), ("ZN2", 14.1, 13.3, 9.9), ("C91", 13.5, 12.0, 4.6), ("C92", 14.2, 3.3, 14.4), ("C93", 3.5, 13.6, 12.3),
                 ("C94", 12.2, 8.4, 16.1)]
        b.lines[:0] = ["%-4s %d %.6f %.6f %.6f 11 0.05" % (n, 3 if n.startswith("ZN") else 1, x / 18, y / 17, z / 19) for n, x, y, z in frame]
        ins = b.text(restraints)
        ins = ins.replace("SFAC C H\n", "SYMM 0.5-X, -Y, 0.5+Z\nSYMM -X, 0.5+Y, 0.5-Z\nSYMM 0.5+X, 0.5-Y, -Z\nSFAC C H ZN\n", 1)
        import re
        return re.sub(r"^UNIT.*$", "DISP ZN 0.28 1.43 0\nUNIT 72 64 8", ins, count=1, flags=re.M)

    truth = text(0.0)
    hkl = si.twinned_hkl(truth, 0.3, d_min=0.85, seed=3)
    ins = text(0.04, ["SAME_TOL .02 C1 > C7", "SIMU_TOL", "RIGU_TOL", "DELU_TOL", "ISOR_TOL", "EADP_TOL C2 C3 C4 C5 C6"])
    fab = None
    if "ABIN" in options:
        solvent = ["C91", "C92", "C93", "C94"]
        _, fab = si.abin_input_named(truth, hkl, solvent)
        ins = "".join(line for line in ins.splitlines(keepends=True) if line.split()[:1] not in [[n] for n in solvent])
        ins = shelxl.edited(ins, add=["ABIN"])
    if "EXTI" in options:
        hkl = exti_hkl(truth, hkl)
        ins = shelxl.edited(ins, add=["EXTI 0.01"])
    return shelxl.edited(ins, add=["TWIN", "BASF 0.2"]), hkl, fab


@pytest.mark.parametrize("options", [(), ("EXTI",), ("ABIN",), ("EXTI", "ABIN")], ids=lambda o: "+".join(("TWIN",) + o))
def test_two_disordered_afix_66_rings_with_the_options_agree_with_shelxl(options, tmp_path, monkeypatch):
    """The form that the owner's inputs have: the fitted rings of two components of a guest with TWIN and BASF, EXTI and ABIN.  The rings
    differ by what they differ by without the options (test_afix_rings_owner.py: two rings 2 A apart, up to 0.0008 A)."""
    import residue_synth as rs
    import test_afix_rings_owner as rings
    monkeypatch.setattr(rs, "SEPARATION", 2.0)
    ins, hkl, fab = disordered_rings(options)
    result = si.compare_converged(ins, hkl, tmp_path, cycles_before=60, basf_start="0.1", cycles=20, fab_text=fab)
    assert len(twin_rows(result)) == 2 and all(row.ok for row in twin_rows(result)), compare.format_comparison(result)
    assert [row for row in result.rows if row.item == "FVAR 2 su" and row.ok], compare.format_comparison(result)
    if "EXTI" in options:
        exti_rows(result)
    tolerances = rings.TOLERANCES["two rings 2 A apart"]
    assert not [row for row in result.failures if not rings.known(row, tolerances)], compare.format_comparison(result)


def _synthetic_p212121(name):
    import compare_eadp_exyz as c
    p = c.P212121
    return {
        # a mixed site (the nitrogen atom of the same site as an atom, EXYZ and EADP, occupancies by FVAR 2)
        "exyz": lambda: c._same_site(p, 2, ["EXYZ {1} N99", "EADP {1} N99"], n=8, fvar="0.667 0.6"),
        "exyz_restraints": lambda: c._same_site(p, 2, ["EXYZ {1} N99", "EADP {1} N99", "SADI {2} {1} {2} N99", "SIMU {1} N99 {2}",
                                                       "ISOR {1}"], n=8, fvar="0.667 0.6"),
        # a disorder over two sites with the sum of the two free occupancies restrained
        "disorder_sump": lambda: c._disorder(p, 3, ["EADP {2}A {2}B", "SUMP 1 .01 1 2 1 3"], fvar="1.0 0.6 0.4",
                                             occupancies=("21", "31"), n=8),
        "restraints": lambda: c._chain_case(["EADP {2} {4}", "EADP {5} {6}", "DFIX 1.5 .02 {1} {2}", "SADI {2} {4} {3} {4}",
                                             "DELU {2} > {7}", "SIMU {2} > {7}", "RIGU {2} > {7}", "ISOR {5}"], seed=14, symbol=p),
        "riding": lambda: c._h_case(["EADP {2} {4}"], hfix="HFIX 43 {2} {3}\nHFIX 23 {4}", seed=11, symbol=p, n=7),
    }[name]()


@pytest.mark.parametrize("name", ["exyz", "exyz_restraints", "disorder_sump", "restraints", "riding"])
def test_inversion_twin_with_constraints_agrees_with_shelxl(name, tmp_path):
    """EXYZ, EADP, SUMP, PART with free occupancies, the restraints and HFIX of made-up P2(1)2(1)2(1) structures (eadp_synth) with
    TWIN and BASF; the data are those of the model (no twin fraction in them: BASF is refined to about 0)."""
    from takanawa.dev import shelxl as sh
    ins, hkl = _synthetic_p212121(name)
    twin = si.compare_converged(sh.edited(ins, add=["TWIN", "BASF 0.2"]), hkl, tmp_path / "twin", cycles_before=60, basf_start="0.02")
    assert len(twin_rows(twin)) == 2, compare.format_comparison(twin)
    assert not twin.failures, compare.format_comparison(twin)


@pytest.mark.parametrize("sump", ["SUMP 1 0.01 1 2 1 3", "SUMP 1.1 0.02 1 2 1 3 1 4"])
def test_inversion_twin_with_a_split_atom_and_sump_agrees_with_shelxl(sump, tmp_path, monkeypatch):
    """An atom of COD 2244206 split in two (PART 1 and 2, the occupancies FVAR 2 and 3, as the sponge guests are), SUMP on them (in
    the second the BASF number, 4, is a term too) and TWIN with BASF."""
    ins, hkl = si.split_atom_input("2244206", monkeypatch)
    twin = si.compare_converged(shelxl.edited(ins, add=["TWIN", "BASF 0.2", sump]), hkl, tmp_path / "twin", cycles_before=60,
                                basf_start="0.02")
    assert len(twin_rows(twin)) == 2 and not twin.failures, compare.format_comparison(twin)
    assert [row for row in twin.rows if row.item == "FVAR 3 su"], compare.format_comparison(twin)


STATISTIC = {"wR2": 2e-4, "GooF": 2e-3, "Restrained GooF": 2e-3}      # two units of the last printed digit


def check_ccdc_twin(result, position=0.01, su=0.03):
    """What a comparison of the CCDC structures with `TWIN` and `BASF 0.05` and L.S. 10 holds: both programs ran to the end, the counts
    and the R values agree, BASF and the free variables with their su agree, and the rest differs only as the way to the minimum does
    (`position` A for a riding atom, `su` relative for an su, two units of the last printed digit for wR2 and GooF)."""
    assert not [r for r in result.rows if r.item in ("takanawa finished", "shelxl finished")], compare.format_comparison(result)
    rows = {r.item: r for r in result.rows}
    for item in ("R1(Fo>4sig)", "R1(all)", "reflections", "parameters", "restraints", "BASF", "BASF su", "FVAR 2", "FVAR 2 su"):
        assert rows[item].ok, compare.format_comparison(result)
    for row in result.failures:
        if row.item in STATISTIC:
            assert abs(row.shelxl - row.takanawa) <= STATISTIC[row.item] + 1e-9, row
        elif row.item.endswith(" position (A)"):
            assert row.takanawa < position, row
        elif row.item.endswith(" su"):
            assert abs(row.shelxl - row.takanawa) <= su * row.shelxl, row
        else:
            pytest.fail("%s: %s" % (row.item, compare.format_comparison(result)))


@pytest.mark.slow
@pytest.mark.skipif(not (CCDC / "2333601.cif").exists(), reason="CCDC data not in tests/data")
def test_ccdc_2333601_with_twin_and_basf_runs_and_agrees(tmp_path):
    """The framework with disordered guests (456 restraints with SAME, SADI, DFIX, DANG, FLAT, SIMU, RIGU, ISOR; eight free variables
    with PART; AFIX 13, 23 and 43) with `TWIN` and `BASF 0.05`, L.S. 10, as the deposit has it: the cycles do not end at the minimum
    (the largest shift is 0.14 of its su in the last cycle), so the positions of the riding atoms and some su differ by the way
    (docs/findings/sponge-combinations.md, A: from shelxl's own structure after 30 cycles, the next 40 cycles agree in every row)."""
    from takanawa.dev import cifref
    deposit = cifref.read_deposit(CCDC / "2333601.cif")
    ins = shelxl.edited(deposit.res_text, drop={"ACTA"}, ls_cycles=10, add=["TWIN", "BASF 0.05"])
    result = compare.compare(ins, deposit.hkl_text, tmp_path, name="cmp", mem="2g")
    check_ccdc_twin(result)
    assert len(result.failures) < 60


@pytest.mark.slow
@pytest.mark.skipif(not (CCDC / "2506278.cif").exists(), reason="CCDC data not in tests/data")
def test_ccdc_2506278_with_twin_and_basf_runs_and_agrees(tmp_path):
    """The same for the chiral P2(1) MOF with guests (RESI classes, AFIX 6 and 7 waters, SIMU, RIGU, ISOR; 511 restraints): it ends at
    the minimum, and what differs (wR2 and the restrained GooF by a unit of the last digit, two riding atoms by 0.0012 A) is what
    the same input without the twin differs by."""
    from takanawa.dev import cifref
    deposit = cifref.read_deposit(CCDC / "2506278.cif")
    ins = shelxl.edited(deposit.res_text, drop={"ACTA"}, ls_cycles=10, add=["TWIN", "BASF 0.05"])
    result = compare.compare(ins, deposit.hkl_text, tmp_path, name="cmp", mem="2g")
    check_ccdc_twin(result, position=0.002, su=0.01)
    assert len(result.failures) <= 6


# ---- B. ABIN for a space group that has no centre of symmetry -----------------------------------------------------------------
#
# What shelxl does with the .fab of such a group (scripts/dev/probe_sponge_abin.py, docs/findings/sponge-combinations.md, B): a line
# at h gives A + iB at h and its conjugate at the Friedel opposite -h (the line at -h counts for -h and gives the conjugate to h:
# the later line of the two wins); the phase of a rotation or a screw carries A + iB to the other indices of the class.  The
# .fcf (LIST 6) and the difference map have F0 + A + iB (the B too, where a group with a centre has F0 + A), and the classical Flack
# fit has |F(-h) + the conjugate of A + iB at h|^2 (that is A + iB of -h where the part has no f''; with f'' in the part it is not, and the
# inversion twin has the same: test_abin_with_an_inversion_twin_and_f_double_prime_on_both_sides_agrees_with_shelxl).  The omitted atoms of
# the synthetic structures have no anomalous scattering, as a density from SQUEEZE has none.

# (symbol, seed): the seeds are those whose omitted atoms (the last two) are no sulphur atom, which would have an f''
ACENTRIC_GROUPS = [("P 21 21 21", 20), ("P 1 21 1", 5), ("C 1 2 1", 5), ("P 1", 20), ("P n a 21", 20), ("P 41 21 2", 20),
                   ("R 3 :H", 20), ("P 61", 20), ("P 21 3", 20)]
# the polar groups: the origin along the polar axis is fixed by a row that is shelxl's up to the weight of the heavy atom (D-127)
POLAR = {r"^\S+ [xyz]( su)?$": 2e-5}
POLAR_GROUPS = {"P 1 21 1", "C 1 2 1", "P 1", "P n a 21", "R 3 :H", "P 61"}


@pytest.mark.parametrize("ls", [0, 6])
@pytest.mark.parametrize("symbol,seed", ACENTRIC_GROUPS, ids=[g[0] for g in ACENTRIC_GROUPS])
def test_abin_without_a_centre_agrees_with_shelxl(tmp_path, symbol, seed, ls):
    """Nine groups with no centre (orthorhombic, monoclinic, triclinic, polar and not, tetragonal, rhombohedral, hexagonal, cubic): the
    model lacks two atoms that name.fab has; the statistics, the parameters, the sections of name.lst, the .fcf of LIST 6, the Flack x of the
    classical fit, the difference map and the Q peaks are shelxl's (L.S. 0 and 6)."""
    s = ta.synth(symbol, seed, anomalous=True, cell=None)
    ins, lines, fab = ta.case(s, ls=ls, extra=["ABIN"], fmap=True, lists=("LIST 6",))
    ta.agree(tmp_path, ins, lines, fab, known=POLAR if symbol in POLAR_GROUPS else (), weak_peak=True, table=ls == 0, flat=0.1)


def _friedel_edit(mode, s):
    import random
    from cctbx import miller
    rng = random.Random(11)
    if mode == "equivalent":
        group = s.xs.space_group()

        def edit(indices):
            return [rng.choice(sorted({tuple(int(v) for v in e.h()) for e in miller.sym_equiv_indices(group, tuple(h)).indices()}))
                    for h in indices]
        return edit
    if mode == "opposite":
        return lambda indices: [tuple(-v for v in h) for h in indices]

    def edit(indices, second=mode == "second"):
        idx = [tuple(h) for h in indices]
        present, out, done = set(idx), [], set()
        for h in idx:
            m = tuple(-v for v in h)
            if h in done:
                continue
            if m in present and m != h:
                out.append(m if second else h)
                done.update((h, m))
            else:
                out.append(h)
                done.add(h)
        return out
    return edit


@pytest.mark.parametrize("mode", ["equivalent", "opposite", "first", "second"])
@pytest.mark.parametrize("symbol,seed", [("P 21 21 21", 20), ("P 1 21 1", 5), ("C 1 2 1", 5), ("R 3 :H", 20), ("P 41 21 2", 20)])
def test_a_line_at_any_index_or_at_one_member_of_a_friedel_pair_agrees_with_shelxl(tmp_path, symbol, seed, mode):
    """The .fab has, for each reflection, a line at a random equivalent index (the rotations and screws of the group), at the Friedel
    opposite, or for each Friedel pair of the data at the first or at the second member only (the other member is the conjugate of it):
    the true A + iB written at that index; every Fc^2 is shelxl's."""
    s = ta.synth(symbol, seed, anomalous=True, cell=None)
    ins, lines, fab = ta.case(s, ls=0, extra=["ABIN"], fmap=True, lists=("LIST 6",), edit=_friedel_edit(mode, s))
    ta.agree(tmp_path, ins, lines, fab, weak_peak=True, table=False, flat=0.1)


@pytest.mark.parametrize("extra", [["MERG 3"], ["SHEL 20 1.1"], ["OMIT 1 0 0", "OMIT -3"], ["DAMP 2 5"], ["WGHT 0.05 1.2"], ["EXTI 0.03"]],
                         ids=["merg 3", "shel", "omit", "damp", "wght", "exti"])
def test_the_commands_that_go_with_abin_agree_with_shelxl_without_a_centre(tmp_path, extra):
    s = ta.synth("P 21 21 21", 20, anomalous=True, cell=None)
    ins, lines, fab = ta.case(s, ls=6, extra=["ABIN"] + extra, fmap=True, lists=("LIST 6",))
    ta.agree(tmp_path, ins, lines, fab, weak_peak=True, table=False, flat=0.1)


@pytest.mark.parametrize("what", ["no file", "3 classes", "20 percent"])
def test_the_stops_of_the_first_calculation_without_a_centre_are_shelxls(tmp_path, what):
    """The classes of a group with no centre that the file has no line for (a Friedel pair is two classes): the same count, the same first
    twenty named, the same name.res and name.fcf as shelxl's."""
    s = ta.synth("P 21 21 21", 20, anomalous=True, cell=None, d_min=1.1)
    ins, lines, fab = ta.case(s, ls=0, lists=("LIST 4",), noise=0.0)
    rows = fab.splitlines()[:-1]
    fabs = {"no file": None, "3 classes": "\n".join(rows[:-3]) + "\n0 0 0 0 0\n",
            "20 percent": "\n".join(rows[: int(len(rows) * 0.8)]) + "\n0 0 0 0 0\n"}
    out = ta.run_both(tmp_path, ins, lines, fabs[what], shelxl_may_stop=True)
    assert ta.stars_and_lines(out["shelxl"][0]) == ta.stars_and_lines(out["takanawa"][0])
    assert ta.stars_and_lines(out["shelxl"][1]) == ta.stars_and_lines(out["takanawa"][1])
    assert ta.stars_and_lines(out["shelxl"][0])


@pytest.mark.parametrize("cod", COD_NON_CENTRIC)
def test_abin_on_cod_with_the_hydrogen_atoms_in_name_fab_agrees_with_shelxl(cod, tmp_path):
    """The hydrogen atoms of a COD structure (AFIX and HFIX out of the model) are the part that name.fab has; the data are the
    deposited ones.  L.S. 0 with the whole listing, the .fcf and the map (P1: the map is not compared, the automatic grid that the
    helper reads is not there for it, with or without ABIN), and L.S. 10 with the restraints that the bonds make, as the control."""
    deposit = si.cod_deposit(cod)
    ins, fab = si.abin_input(deposit.res_text, deposit.hkl_text)
    lines = deposit.hkl_text.splitlines()
    zero = shelxl.edited(ins, ls_cycles=0, add=["LIST 6"] + ([] if cod == "2244034" else ["FMAP 2", "PLAN 20"]))
    ta.agree(tmp_path / "ls0", zero, lines, fab, weak_peak=True)
    restraints = si.restraint_lines(deposit.res_text, KINDS)
    refined = shelxl.edited(ins, add=restraints)
    abin = si.compare_converged(refined, deposit.hkl_text, tmp_path / "abin", cycles_before=30, fab_text=fab)
    control_ins = shelxl.edited(deposit.res_text, drop={"ACTA", "HTAB"}, add=restraints)
    control = si.compare_converged(control_ins, deposit.hkl_text, tmp_path / "control", cycles_before=30)
    agrees_as_the_control(abin, control, known=POLAR if cod in POLAR_COD else ())


@pytest.mark.slow
@pytest.mark.skipif(not (CCDC / "2333601.cif").exists(), reason="CCDC data not in tests/data")
def test_ccdc_2333601_abin_with_the_hydrogen_atoms_in_name_fab_agrees_with_shelxl(tmp_path):
    """The chiral C2 framework with its hydrogen atoms (the riding groups and the guests' H) in name.fab (no AFIX in the model; 456
    restraints stay), from shelxl's own structure of that input after 40 cycles, 10 more cycles in both: the statistics, the counts, every
    parameter and su as shelxl's (from the deposited structure after 3 cycles the largest shift is 0.1 of its su, and 25 su of 1 to 2 %
    are outside the criteria: the way to the minimum)."""
    from takanawa.dev import cifref
    deposit = cifref.read_deposit(CCDC / "2333601.cif")
    ins, fab = si.abin_input(deposit.res_text, deposit.hkl_text)
    result = si.compare_converged(ins, deposit.hkl_text, tmp_path, cycles_before=40, fab_text=fab)
    assert not [r for r in result.rows if r.item in ("takanawa finished", "shelxl finished")], compare.format_comparison(result)
    summary = [r for r in result.rows if r.summary and r.ok is False]
    assert not summary, compare.format_comparison(result)
    assert len(result.failures) <= 5, compare.format_comparison(result)


# ---- B. ABIN with an inversion twin ---------------------------------------------------------------------------------------------
#
# The sponge input with SQUEEZE: the structure is an inversion twin, name.fab has A + iB for every index, and the second component
# of a measurement (the index -h) has F(-h) + the conjugate of A + iB at h (= A + iB of -h where the part has no f''; scripts/dev/probe_sponge_abin.py, `exp_twin`;
# docs/findings/sponge-combinations.md, B).  The synthetic data are k^2 ((1 - x)|F + A + iB|^2 (h) + x |F + A + iB|^2 (-h)), x = 0.3.
# The map of a twin is not compared (takanawa warns, as spec 8.6 has it).

TWIN_GROUPS = [("P 21 21 21", 20), ("P 1 21 1", 5), ("P n a 21", 20), ("R 3 :H", 20), ("P 1", 20)]


@pytest.mark.parametrize("ls", [6, 10])
@pytest.mark.parametrize("symbol,seed", TWIN_GROUPS, ids=[g[0] for g in TWIN_GROUPS])
def test_abin_with_an_inversion_twin_agrees_with_shelxl(tmp_path, symbol, seed, ls):
    """Five groups with no centre; BASF refined (L.S. 6 and 10: the first cycles of a twin refinement are not compared, with ABIN or
    without, the steps of BASF of the first one differ), the .fcf of LIST 6 and the sections of name.lst."""
    s = ta.synth(symbol, seed, anomalous=True, cell=None)
    ins, lines, fab = ta.case(s, ls=ls, extra=["ABIN", "TWIN", "BASF 0.2"], lists=("LIST 6",), twin=0.3)
    ta.agree(tmp_path, ins, lines, fab, known=POLAR if symbol in POLAR_GROUPS else (), table=False)


@pytest.mark.parametrize("symbol,seed", [("P 21 21 21", 20), ("P 1 21 1", 5)], ids=["P 21 21 21", "P 1 21 1"])
def test_abin_with_twin_alone_agrees_with_shelxl(tmp_path, symbol, seed):
    """TWIN without BASF (the two components have half of the crystal each)."""
    s = ta.synth(symbol, seed, anomalous=True, cell=None)
    ins, lines, fab = ta.case(s, ls=8, extra=["ABIN", "TWIN"], lists=("LIST 6",), twin=0.5)
    ta.agree(tmp_path, ins, lines, fab, known=POLAR if symbol in POLAR_GROUPS else (), table=False)


@pytest.mark.parametrize("symbol", ["P 21 21 21", "P 41 21 2", "P 21 3"])
def test_abin_with_an_inversion_twin_and_f_double_prime_on_both_sides_agrees_with_shelxl(tmp_path, symbol):
    """The model has an S atom with f'' of 3 e and so has the part in name.fab (`BOTH_SIDES`), so that A + iB at -h is not the conjugate of A + iB
    at h: the second component of the twin, F(-h), takes the conjugate of A + iB at h (not the line's value at -h: the rule of the first version,
    whose R1 was 0.1083 for shelxl's 0.1009 and BASF 0.43 for 0.56 in P2(1)2(1)2(1)); the LIST 4 .fcf has the same.  L.S. 10 from BASF 0.2, the
    data an inversion twin of 0.3 (two groups with no polar axis, a cubic one that the rule was not set with, and P4(1)2(1)2: GooF 3.331 and 3.332,
    one unit of the last printed digit).  The polar groups (P2(1), P4) have the same rule, with the origin along the polar axis that is known
    to differ (docs/findings/hklf5-abin-twst.md, `ABIN and HKLF 5`, 3.2)."""
    s = ta.synth(symbol, 11, d_min=1.1, cell=None, **ta.BOTH_SIDES)
    ins, lines, fab = ta.case(s, ls=10, extra=["ABIN", "TWIN", "BASF 0.2"], lists=("LIST 4",), twin=0.3)
    ta.agree(tmp_path, ins, lines, fab, table=False, known={r"^(Restrained )?GooF$": 1.1e-3} if symbol == "P 41 21 2" else ())


@pytest.mark.parametrize("extra", [["EXTI 0.03"], ["WGHT 0.05 1.2"], ["DAMP 2 5"]], ids=["exti", "wght", "damp"])
def test_the_commands_that_go_with_abin_and_an_inversion_twin_agree_with_shelxl(tmp_path, extra):
    """EXTI, WGHT with a b term and DAMP with the twin and ABIN; the .fcf of LIST 4 (the mixed Fc^2 of every reflection and its header)."""
    s = ta.synth("P 21 21 21", 20, anomalous=True, cell=None)
    ins, lines, fab = ta.case(s, ls=8, extra=["ABIN", "TWIN", "BASF 0.2"] + extra, lists=("LIST 4",), twin=0.3)
    ta.agree(tmp_path, ins, lines, fab, table=False)


@pytest.mark.parametrize("symbol,seed", [("P 21 21 21", 20), ("P 1 21 1", 5), ("R 3 :H", 20)], ids=lambda v: str(v))
def test_the_difference_map_of_abin_with_an_inversion_twin_agrees_with_shelxl(tmp_path, symbol, seed):
    """F0 of the map is F0 + A + iB of the index of the reflection (takanawa warns that the map of a twin may differ, spec 8.6): with an atom
    that is in neither the model nor name.fab, the heights and positions of the 20 Q peaks and the lines of the map are shelxl's."""
    import random
    hs = ta.hs
    s = ta.synth(symbol, seed, anomalous=True, cell=None)
    indices = [tuple(int(v) for v in h) for h in s.indices]
    keep = [0, 1, 2, 3]
    f_keep, f_rest = hs.partial_factors(s, keep, indices)
    _, f_fab = hs.partial_factors(s, [0, 1, 2, 3, 4], indices)           # the last two atoms only
    f_keep_m, f_rest_m = hs.partial_factors(s, keep, [tuple(-v for v in h) for h in indices])
    values = ta.K ** 2 * (0.7 * np.abs(f_keep + f_rest) ** 2 + 0.3 * np.abs(f_keep_m + f_rest_m) ** 2)
    rng = random.Random(1)
    lines = []
    for h, x in zip(indices, values):
        sigma = 0.03 * abs(float(x)) + 2.0
        lines.append(hs.hklf_line(h, float(x) + rng.gauss(0, sigma), sigma))
    lines.append("   0   0   0    0.00    0.00")
    ins = hs.subset_ins(s, keep, ls=6, extra_lines=["ABIN", "TWIN", "BASF 0.2", "FMAP 2", "PLAN 20"], fvar="%g" % ta.K, lists=("LIST 6",))
    fab = hs.fab_text(indices, f_fab, "3I4-2F10.4")
    problems = ta.map_problems(tmp_path, ins, "\n".join(lines) + "\n", fab, "cmp", 20, True, False, 0.0)
    assert not problems, "\n".join(problems)


def test_abin_with_an_inversion_twin_and_riding_groups_in_the_model_agrees_as_without_the_twin(tmp_path):
    """COD 2243994 (Pna2(1)) with its hydrogen atoms made by HFIX 13, 147, 137, 43 and 23 together (they stay in the model) and the
    four atoms that no riding group needs (O2, O5, C7, C17: the two carboxylate groups that Cu holds) in name.fab; TWIN and BASF; from
    shelxl's converged structure.  The control is the same input without the twin."""
    import hinputs
    cod = "2243994"
    ins, hkl, groups = hinputs.stripped(cod, ls_cycles=40, directory=si.cod_path(cod).parent)
    assert {mn for mn, _ in groups} >= {13, 147, 137, 43, 23}
    ins, fab = si.abin_input_named(ins, hkl, ["O2", "O5", "C7", "C17"])
    twin = si.compare_converged(shelxl.edited(ins, add=["TWIN", "BASF 0.2"]), hkl, tmp_path / "twin", cycles_before=40, basf_start="0.02",
                                fab_text=fab)
    control = si.compare_converged(ins, hkl, tmp_path / "control", cycles_before=40, fab_text=fab)
    assert len(twin_rows(twin)) == 2 and all(row.ok for row in twin_rows(twin)), compare.format_comparison(twin)
    agrees_as_the_control(twin, control, known=POLAR)


@pytest.mark.parametrize("cod", COD_NON_CENTRIC)
def test_abin_with_an_inversion_twin_on_cod_agrees_as_without_the_twin(cod, tmp_path):
    """The hydrogen atoms in name.fab, the restraints that the bonds make, TWIN and BASF (from 0.02: the data are no twin), from shelxl's
    converged structure; the control is the same input without the twin (ABIN alone, compared above)."""
    deposit = si.cod_deposit(cod)
    ins, fab = si.abin_input(deposit.res_text, deposit.hkl_text)
    restraints = si.restraint_lines(deposit.res_text, KINDS)
    twin = si.compare_converged(shelxl.edited(ins, add=restraints + ["TWIN", "BASF 0.2"]), deposit.hkl_text, tmp_path / "twin",
                                cycles_before=30, basf_start="0.02", fab_text=fab)
    control = si.compare_converged(shelxl.edited(ins, add=restraints), deposit.hkl_text, tmp_path / "control", cycles_before=30,
                                   fab_text=fab)
    assert len(twin_rows(twin)) == 2 and all(row.ok for row in twin_rows(twin)), compare.format_comparison(twin)
    agrees_as_the_control(twin, control, known=POLAR if cod in POLAR_COD else ())


@pytest.mark.slow
@pytest.mark.parametrize("name", ["2333601", "2506278"])
@pytest.mark.skipif(not (CCDC / "2333601.cif").exists(), reason="CCDC data not in tests/data")
def test_ccdc_abin_with_an_inversion_twin_agrees_with_shelxl(name, tmp_path):
    """The hydrogen atoms in name.fab, TWIN and BASF (from 0.05: the data are no twin), from shelxl's own structure of that input after
    40 cycles, 10 more cycles in both: the statistics, the counts, BASF and every parameter and su as shelxl's."""
    from takanawa.dev import cifref
    deposit = cifref.read_deposit(CCDC / (name + ".cif"))
    ins, fab = si.abin_input(deposit.res_text, deposit.hkl_text)
    result = si.compare_converged(shelxl.edited(ins, add=["TWIN", "BASF 0.2"]), deposit.hkl_text, tmp_path, cycles_before=40,
                                  basf_start="0.05", fab_text=fab)
    assert not [r for r in result.rows if r.item in ("takanawa finished", "shelxl finished")], compare.format_comparison(result)
    assert len(twin_rows(result)) == 2 and all(row.ok for row in twin_rows(result)), compare.format_comparison(result)
    # (the statistics of 2506278 differ by one or two units of the last printed digit, as they do for the input without ABIN and
    # without the twin: sponge-combinations.md, A)
    for row in result.failures:
        assert row.item in STATISTIC and abs(row.shelxl - row.takanawa) <= STATISTIC[row.item] + 1e-9, compare.format_comparison(result)
    assert len(result.failures) <= 5, compare.format_comparison(result)


# ---- C. EXTI --------------------------------------------------------------------------------------------------------------------
#
# The data have an extinction in them (`sponge_inputs.extinguished_hkl`: Fo^2 and sigma times m), so that EXTI refines to something
# (an EXTI that stays at 0 has no weight and no derivative to differ by).  The control is the same input without EXTI and with the
# same data.

def exti_hkl(ins, hkl):
    """The data with an extinction in them that a crystal has: the strongest reflections (the 99.5th percentile) have the term q - 1 of the
    multiplier 0.5, Fo^2 of about 0.8 of what it would be (`sponge_inputs.extinction_x_for`)."""
    return si.extinguished_hkl(ins, hkl, si.extinction_x_for(ins, hkl))


def exti_rows(result):
    """The rows of EXTI and its su: they agree, and the value is not 0 (the extinction of the data is in the refinement: it is more than 5
    times its su; its size depends on the scale of the Fo^2 of the data)."""
    rows = [r for r in result.rows if r.item in ("EXTI", "EXTI su")]
    assert len(rows) == 2 and all(r.ok is not False for r in rows) and rows[0].ok, compare.format_comparison(result)
    assert abs(rows[0].shelxl) > 5 * abs(rows[1].shelxl) and rows[0].shelxl != 0, compare.format_comparison(result)


@pytest.mark.parametrize("cod", COD_NON_CENTRIC)
def test_exti_with_restraints_and_riding_groups_on_cod_agrees_as_without_exti(cod, tmp_path):
    """The restraints that the bonds make (SADI, DFIX, DANG, FLAT, SIMU, DELU, RIGU, ISOR, CHIV, EADP) and the AFIX and HFIX of the deposit
    (13 with 147, 33, 163, 137, 43, 23, where there are) with EXTI, from shelxl's converged structure."""
    deposit = si.cod_deposit(cod)
    hkl = exti_hkl(deposit.res_text, deposit.hkl_text)
    restraints = si.restraint_lines(deposit.res_text, KINDS)
    option = si.compare_converged(shelxl.edited(deposit.res_text, drop={"ACTA"}, add=restraints + ["EXTI 0.01"]), hkl, tmp_path / "exti",
                                  cycles_before=40)
    control = si.compare_converged(shelxl.edited(deposit.res_text, drop={"ACTA"}, add=restraints), hkl, tmp_path / "control", cycles_before=40)
    exti_rows(option)
    agrees_as_the_control(option, control, known=POLAR if cod in POLAR_COD else ())


def test_exti_with_same_agrees_with_shelxl(tmp_path):
    """SAME (the second three atoms are the first three), DFIX and DANG with EXTI, six atoms of a made-up cell."""
    import probe_restraint_weight_rule as p
    sites = np.array([(2, 2, 2), (3.4, 2, 2), (4.7, 2.5, 2), (8, 7, 6), (9.45, 7, 6), (10.8, 7.55, 6)])
    ins, hkl = p.micro_inputs(sites, None, 1)
    ins = ins.replace("\nC4 1 ", "\nSAME C1 > C3\nC4 1 ", 1)
    hkl = exti_hkl(ins, hkl)
    option = si.compare_converged(shelxl.edited(ins, add=["DFIX 2 .04 C1 C2", "DANG 1.8 .03 C2 C3", "EXTI 0.01"]), hkl, tmp_path / "exti",
                                  cycles_before=60)
    exti_rows(option)
    assert not option.failures, compare.format_comparison(option)
    assert [row for row in option.rows if row.item == "restraints" and row.shelxl == 5], compare.format_comparison(option)


def test_exti_with_every_riding_group_agrees_as_without_exti(tmp_path):
    """HFIX 13, 23, 33, 43, 93, 163, 83 on made-up groups (P1) with EXTI: the groups that EXTI could not take before (93, and 13 with 33,
    83 and 163)."""
    import hinputs
    ins, _ = hinputs.synthetic(RIDING_GROUPS.split(","), u=0.03, fvar="0.9")
    hkl = exti_hkl(ins, si.twinned_hkl(ins, 0.0, d_min=0.9, seed=3))
    option = si.compare_converged(shelxl.edited(ins, add=["EXTI 0.01"]), hkl, tmp_path / "exti", cycles_before=60)
    control = si.compare_converged(ins, hkl, tmp_path / "control", cycles_before=60)
    exti_rows(option)
    # (the su of the sulphur atom is printed with one digit: 2e-5 and 2.6e-5, which the control has for x too)
    agrees_as_the_control(option, control, minimum=100, known={r"^S9 [xyz] su$": 1e-5})


def test_exti_with_a_split_atom_and_sump_agrees_with_shelxl(tmp_path, monkeypatch):
    """An atom of COD 2244206 split in two (PART 1 and 2, the occupancies FVAR 2 and 3), SUMP on them, EXTI."""
    ins, hkl = si.split_atom_input("2244206", monkeypatch)
    hkl = exti_hkl(ins, hkl)
    option = si.compare_converged(shelxl.edited(ins, add=["SUMP 1 0.01 1 2 1 3", "EXTI 0.01"]), hkl, tmp_path / "exti", cycles_before=60)
    exti_rows(option)
    assert not option.failures, compare.format_comparison(option)
    assert [row for row in option.rows if row.item == "FVAR 3 su"], compare.format_comparison(option)


@pytest.mark.parametrize("name", ["exyz", "exyz_restraints", "disorder_sump", "restraints", "riding"])
def test_exti_with_constraints_agrees_with_shelxl(name, tmp_path):
    """EXYZ, EADP, SUMP, PART with free occupancies, the restraints and HFIX of made-up P2(1)2(1)2(1) structures with EXTI."""
    ins, hkl = _synthetic_p212121(name)
    hkl = exti_hkl(ins, hkl)
    option = si.compare_converged(shelxl.edited(ins, add=["EXTI 0.01"]), hkl, tmp_path / "exti", cycles_before=60)
    exti_rows(option)
    assert not option.failures, compare.format_comparison(option)


@pytest.mark.parametrize("cod", COD_NON_CENTRIC)
def test_exti_with_an_inversion_twin_on_cod_agrees_as_without_the_twin(cod, tmp_path):
    """EXTI with TWIN and BASF (from 0.02: the data are no twin) and the restraints and riding groups of the deposit; the control is
    the same input without the twin."""
    deposit = si.cod_deposit(cod)
    hkl = exti_hkl(deposit.res_text, deposit.hkl_text)
    restraints = si.restraint_lines(deposit.res_text, KINDS)
    base = shelxl.edited(deposit.res_text, drop={"ACTA"}, add=restraints + ["EXTI 0.01"])
    twin = si.compare_converged(shelxl.edited(base, add=["TWIN", "BASF 0.2"]), hkl, tmp_path / "twin", cycles_before=40, basf_start="0.02")
    control = si.compare_converged(base, hkl, tmp_path / "control", cycles_before=40)
    assert len(twin_rows(twin)) == 2 and all(row.ok for row in twin_rows(twin)), compare.format_comparison(twin)
    exti_rows(twin)
    agrees_as_the_control(twin, control, known=POLAR if cod in POLAR_COD else ())


def test_exti_with_a_real_inversion_twin_agrees_with_shelxl(tmp_path):
    """Riding groups in P1 (the S atom gives the anomalous signal), data of an inversion twin of 0.3 with an extinction of 0.05: BASF and
    EXTI refined together."""
    import hinputs
    ins, _ = hinputs.synthetic(RIDING_GROUPS.split(","), u=0.03, fvar="0.9")
    ins = ins.replace("UNIT", "DISP $S 0.3 0.8 0\nUNIT", 1)
    hkl = exti_hkl(ins, si.twinned_hkl(ins, 0.3, d_min=0.9, seed=3))
    twin = si.compare_converged(shelxl.edited(ins, add=["TWIN", "BASF 0.2", "EXTI 0.01"]), hkl, tmp_path / "twin", cycles_before=60,
                                basf_start="0.1")
    control = si.compare_converged(shelxl.edited(ins, add=["EXTI 0.01"]), hkl, tmp_path / "control", cycles_before=60)
    assert len(twin_rows(twin)) == 2 and all(row.ok for row in twin_rows(twin)), compare.format_comparison(twin)
    exti_rows(twin)
    # takanawa's wR2 of these noisy data (0.29) is 0.0001 to 0.0002 above SHELXL's, with the twin and without it, and on main as well;
    # whether the four printed places show it in the control too depends on the data, which have takanawa's f' and f''
    # (docs/findings/dispersion.md)
    agrees_as_the_control(twin, control, minimum=100, known={"^wR2$": 2.5e-4})


@pytest.mark.slow
@pytest.mark.parametrize("name,twin", [("2333601", False), ("2506278", False), ("2333601", True)], ids=["2333601", "2506278", "2333601 twin"])
@pytest.mark.skipif(not (CCDC / "2333601.cif").exists(), reason="CCDC data not in tests/data")
def test_ccdc_with_exti_agrees_with_shelxl(name, twin, tmp_path):
    """The deposited structure (SAME, SADI, DFIX, DANG, FLAT, SIMU, RIGU, ISOR, PART with free occupancies, AFIX 13, 23, 43, 6, 7) with
    EXTI (the data carry an extinction, `exti_hkl`), and for 2333601 also with TWIN and BASF, from shelxl's own structure after 40 cycles
    (the twin: BASF starts again at 0.05, which it needs 20 cycles to leave for its minimum, with the free variables of the occupancies
    that it is correlated with: 60 cycles before and 30 cycles of the comparison, which end at the minimum)."""
    from takanawa.dev import cifref
    deposit = cifref.read_deposit(CCDC / (name + ".cif"))
    hkl = exti_hkl(deposit.res_text, deposit.hkl_text)
    ins = shelxl.edited(deposit.res_text, drop={"ACTA"}, add=["EXTI 0.01"] + (["TWIN", "BASF 0.2"] if twin else []))
    result = si.compare_converged(ins, hkl, tmp_path, cycles=30 if twin else 10, cycles_before=60 if twin else 40,
                                  basf_start="0.05" if twin else None)
    assert not [r for r in result.rows if r.item in ("takanawa finished", "shelxl finished")], compare.format_comparison(result)
    exti_rows(result)
    if twin:
        assert len(twin_rows(result)) == 2 and all(row.ok for row in twin_rows(result)), compare.format_comparison(result)
    # (2506278 differs without EXTI too, by what A found: wR2 and the restrained GooF by a unit of the last printed digit, two riding atoms
    # by 0.0012 A, sponge-combinations.md)
    for row in result.failures:
        if row.item in STATISTIC:
            assert abs(row.shelxl - row.takanawa) <= STATISTIC[row.item] + 1e-9, compare.format_comparison(result)
        else:
            assert name == "2506278" and row.item.endswith(" position (A)") and row.takanawa < 0.002, compare.format_comparison(result)
    assert len(result.failures) <= (5 if name == "2506278" else 0), compare.format_comparison(result)
