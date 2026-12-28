"""BLOC against SHELXL (docs/findings/bloc.md): the parameters of every cycle, the values that the blocks converge to and
the forms that stop.  Made-up structures, and the deposited COD 1567881 where it is there.

    env/bin/python -m pytest tests/shelxl/test_bloc_shelxl.py
"""

import math
import re
import sys
from pathlib import Path

import numpy as np
import pytest
from cctbx import uctbx

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts" / "dev"))

import eadp_special_synth as S                                      # noqa: E402
import probe_bond_table as bond_probe                                # noqa: E402
import test_controls_riding as turning                              # noqa: E402
from takanawa import job                                            # noqa: E402
from takanawa.dev import cifref, compare, shelxl                    # noqa: E402
from takanawa.shelx import insfile                                  # noqa: E402

pytestmark = [pytest.mark.shelxl, pytest.mark.skipif(shelxl.find() is None, reason="shelxl not installed")]

A = S.Atom
ATOMS = [A("BR1", "Br", (0.11, 0.22, 0.13)), A("C1", "C", (0.31, 0.12, 0.43)), A("C2", "C", (0.21, 0.52, 0.23)),
         A("O1", "O", (0.61, 0.32, 0.73)), A("N1", "N", (0.81, 0.72, 0.33)), A("C3", "C", (0.41, 0.82, 0.83)),
         A("S1", "S", (0.71, 0.12, 0.13)), A("C4", "C", (0.12, 0.72, 0.63))]
COD = ROOT / "tests" / "data" / "cod" / "1567881.cif"
needs_cod = pytest.mark.skipif(not COD.exists(), reason="COD 1567881 not in tests/data/cod")


@pytest.mark.parametrize("method, cycles", [("L.S.", 40), ("CGLS", 200)])
def test_converged_blocks_agree(tmp_path, method, cycles):
    ins = S.ins("p-1", ATOMS, instructions=["BLOC 1 -1 BR1 > O1", "BLOC 2 -2 N1 > LAST"], ls=cycles, method=method)
    c = compare.compare(ins, S.data("p-1", ATOMS), tmp_path, name="x", mem="2g")
    # (a value whose next digit is a 5 can be printed either way: half of the last digit and a little)
    assert all(abs(r.shelxl - r.takanawa) < 5.1e-6 for r in c.failures), compare.format_comparison(c)


@pytest.mark.parametrize("extra, hklf5", [(["TWIN 0 1 0 1 0 0 0 0 -1 2", "BASF 0.3"], False),
                                          (["BASF 0.3"], True)])
def test_converged_blocks_agree_for_a_twin(tmp_path, extra, hklf5):
    ins = S.ins("p-1", ATOMS, instructions=extra + ["BLOC 1 -1 BR1 > O1", "BLOC 2 -2 N1 > LAST"], ls=40)
    if hklf5:
        ins = ins.replace("HKLF 4", "HKLF 5")
    c = compare.compare(ins, S.twinned("p-1", ATOMS, hklf5=hklf5), tmp_path, name="x", mem="2g")
    assert all(abs(r.shelxl - r.takanawa) < 5.1e-6 for r in c.failures), compare.format_comparison(c)


def tables(lst_text):
    """[(the parameters of the cycle line, the names of the rows of its table)] of a .lst with MORE 3."""
    found = []
    for part in re.split(r"\n wR2 = +[\d.]+ before cycle +\d+ for +\d+ data and", lst_text)[1:]:
        head = part.split("\n")[0].split("parameters")[0].strip()
        rows = []
        for line in part.split("Mean shift/esd")[0].split("\n"):
            m = re.match(r"\s+\d+\s+-?\d+\.\d+\s+\d+\.\d+\s+-?\d+\.\d+\s+(\S.*?)\s*$", line)
            if m:
                rows.append(" ".join(m.group(1).split()))
        if rows:
            found.append((head, sorted(rows)))
    return found


def both(tmp_path, ins_text, hkl_text):
    """The .lst of SHELXL and of takanawa for one input."""
    texts = []
    for program in ("shelxl", "takanawa"):
        d = tmp_path / program
        d.mkdir(parents=True, exist_ok=True)
        (d / "x.ins").write_text(ins_text, encoding="latin-1")
        (d / "x.hkl").write_text(hkl_text, encoding="latin-1")
        if program == "shelxl":
            shelxl.run(d, "x", flags=("-t1",), mem="2g")
        else:
            from takanawa import cli
            with pytest.MonkeyPatch.context() as patch:
                patch.chdir(d)
                cli.main(["x", "-t1"])
        texts.append((d / "x.lst").read_text(encoding="latin-1"))
    return texts


def cod_input(*lines, cycles=4):
    deposit = cifref.read_deposit(COD)
    ins = shelxl.edited(deposit.res_text, drop={"ACTA", "BLOC"}, ls_cycles=cycles, add=["MORE 3", *lines])
    return ins, deposit.hkl_text


@needs_cod
@pytest.mark.parametrize("lines", [
    ["BLOC 1 C1 > C5", "BLOC -2 C6 > N1"],          # riding and methyl H with their atoms, positions and U apart
    ["BLOC 1 -1 C6 H6A", "BLOC 2 C7 H7 C8"],
    ["BLOC -1", "BLOC 3 C1"],                       # block 2 is refined by nothing but the scale factor
    ["BLOC 2 C1 > C3", "BLOC -2 C1", "BLOC 1.2 N1"],
])
def test_each_cycle_refines_what_shelxl_refines(tmp_path, lines):
    theirs, ours = both(tmp_path, *cod_input(*lines))
    assert tables(theirs), theirs[-3000:]
    assert tables(ours) == tables(theirs)


@needs_cod
@pytest.mark.parametrize("line, message", [
    ("BLOC 1 H6B", "H6B CANNOT RIDE"),
    ("BLOC 1 C99", "Bad BLOC instruction"),
    ("BLOC_3 1", "Bad BLOC_3 instruction"),
    ("BLOC 1 2 3 C1", "WRONG NUMBER OF NUMERICAL PARAMETERS"),
    ("BLOC 1 C3 < C1", "< NOT ALLOWED HERE"),
])
def test_the_forms_that_stop_as_shelxl(tmp_path, line, message):
    ins, hkl = cod_input(line)
    (tmp_path / "x.ins").write_text(ins, encoding="latin-1")
    (tmp_path / "x.hkl").write_text(hkl, encoding="latin-1")
    shelxl.run(tmp_path, "x", flags=("-t1",), mem="2g")
    assert "** %s **" % message in (tmp_path / "x.lst").read_text(encoding="latin-1")
    with pytest.raises(insfile.ShelxError, match=message):
        job.refine_files(tmp_path / "x.ins")


def test_the_unnamed_atoms_of_a_rigid_group_stay_as_in_shelxl(tmp_path):
    lines = S.ins("p-1", ATOMS, instructions=["BLOC 1 C1 C2"], ls=1).split("\n")
    lines.insert(next(k for k, line in enumerate(lines) if line.startswith("C1 ")), "AFIX 6")
    lines.insert(next(k for k, line in enumerate(lines) if line.startswith("N1 ")), "AFIX 0")
    ins_text = "\n".join(lines)
    both(tmp_path, ins_text, S.data("p-1", ATOMS))
    start = insfile.read(ins_text, apply_shared=False)
    theirs, ours = (insfile.read((tmp_path / p / "x.res").read_text(encoding="latin-1"), apply_shared=False)
                    for p in ("shelxl", "takanawa"))

    def sites(parsed):
        return {a.name: np.array([c.value(parsed.fvar) for c in a.site]) for a in parsed.atoms}

    for name in ("O1",):                                    # in the group, not named
        assert np.abs(sites(theirs)[name] - sites(start)[name]).max() < 2e-6
        assert np.abs(sites(ours)[name] - sites(start)[name]).max() < 2e-6
    for name in ("C1", "C2"):
        moved, ours_moved = (sites(p)[name] - sites(start)[name] for p in (theirs, ours))
        assert np.abs(moved).max() > 1e-4
        assert np.abs(moved - ours_moved).max() < 2e-5     # (both take 0.75 of the shifts in every cycle of BLOC)


@pytest.mark.parametrize("mn, named", [(3, "C1"), (7, "C1"), (137, "C1"), (137, "H1A C1"), (8, "H1A C1")])
def test_the_unnamed_atoms_of_a_riding_group_stay_as_in_shelxl(tmp_path, mn, named):
    # a methyl group on C1, the block of the x y z of C1 without all its hydrogen atoms: they are not moved with it.  With
    # m = 0 they stay; with m = 13 SHELXL and takanawa place them again from their neighbours and where they are.
    def atoms(phase):
        x = 1.48 * turning.T[0]
        return [turning.atom("C2", turning.APART + x), turning.atom("C3", turning.APART + x + 1.5 * turning.unit(1, -1, 0)),
                turning.atom("C1", turning.APART), *turning.turning(mn, turning.APART, turning.APART + x, phase, 0.96),
                turning.atom("CU1", turning.APART + 3.2 * turning.unit(-1, 0.3, 0.1))]

    ins_text = turning.text(atoms(0.3), ["BLOC 1 C2 C3", "BLOC 2 -2 " + named], latt=1, cycles=6, disp=turning.DISP)
    hkl = turning.data(turning.text(atoms(0.9), latt=1, disp=turning.DISP), noise=0.01)
    both(tmp_path, ins_text, hkl)
    theirs, ours, first = (insfile.read(t, apply_shared=False) for t in (
        (tmp_path / "shelxl" / "x.res").read_text(encoding="latin-1"),
        (tmp_path / "takanawa" / "x.res").read_text(encoding="latin-1"), ins_text))

    def sites(parsed):
        return {a.name: np.array([c.value(parsed.fvar) for c in a.site]) for a in parsed.atoms}

    a, b, start = (sites(p) for p in (theirs, ours, first))
    assert np.abs(a["C1"] - start["C1"]).max() > 1e-4
    unnamed = [name for name in ("H1A", "H1B", "H1C") if name not in named.split()]
    for name in unnamed:
        assert np.abs(a[name] - b[name]).max() < 2e-5, name
        if mn // 10 == 0:
            assert np.abs(b[name] - start[name]).max() < 2e-6, name


@pytest.mark.parametrize("lines", [["BLOC 1", "BLOC -2"], ["BLOC 1 C2 C3", "BLOC 2 -2 H1A C1"]])
def test_a_torsion_angle_that_nothing_moves_is_listed_in_the_cycles_of_its_block(tmp_path, lines):
    # AFIX 8 on a parent without a bond: SHELXL lists and counts its torsion angle in the cycles whose block has H1A
    controls = ["CONN 0 C1", "MORE 3"]
    ins_text = turning.text(turning.lone(8, 0.3, 1.48 * turning.T[0]), controls + lines, latt=1, cycles=4, disp=turning.DISP)
    hkl = turning.data(turning.text(turning.lone(8, 0.9, 1.48 * turning.T[0], d=1.0), controls, latt=1, disp=turning.DISP),
                       noise=0.01)
    theirs, ours = both(tmp_path, ins_text, hkl)

    def counted(lst):
        return (re.findall(r"before cycle +\d+ for +\d+ data and +(\d+) / +(\d+) parameters", lst),
                [" ".join(line.split()) for line in lst.splitlines() if " tors H1A" in line])

    assert counted(ours) == counted(theirs)
    assert len(counted(theirs)[1]) == 2


@pytest.mark.parametrize("cycles", [12, 13])
def test_a_free_variable_of_two_blocks_goes_as_in_shelxl(tmp_path, cycles):
    # C1 (block 1) and C4 (block 2) share FVAR 2: each cycle determines it from its own atom only, so it swings between two values
    # and does not converge, in SHELXL as well.  Without the 0.75 of the shifts in every cycle of BLOC takanawa swung wider (by
    # 0.003 either way).
    codes = {"C1": "21.0", "C4": "-21.0"}
    atoms = [A(a.name, a.element, a.xyz, sof=codes.get(a.name)) for a in ATOMS]
    ins = S.ins("p-1", atoms, instructions=["BLOC 1 -1 BR1 > O1", "BLOC 2 -2 N1 > LAST"], ls=cycles, fvar="1.0 0.6")
    both(tmp_path, ins, S.data("p-1", atoms, fvar_values=(1.0, 0.65)))
    theirs, ours = (insfile.read((tmp_path / p / "x.res").read_text(encoding="latin-1"), apply_shared=False).fvar[1]
                    for p in ("shelxl", "takanawa"))
    assert abs(theirs - ours) < 2e-5


def solvent_data(g=0.6, u=2.0):
    """The data of ATOMS with the intensities reduced as SWAT g u reduces them."""
    cell = uctbx.unit_cell(S.CELLS["p-1"][1])
    out = []
    for line in S.data("p-1", ATOMS).split("\n"):
        index = tuple(int(line[4 * i:4 * i + 4]) for i in range(3)) if len(line) >= 28 else (0, 0, 0)
        if index != (0, 0, 0):
            factor = (1 - g * math.exp(-8 * math.pi ** 2 * u * cell.d_star_sq(index) / 4)) ** 2
            line = "%s%8.2f%8.2f%s" % (line[:12], float(line[12:20]) * factor, float(line[20:28]) * max(factor, 0.2),
                                       line[28:])
        out.append(line)
    return "\n".join(out)


@pytest.mark.parametrize("name, line", [("EXTI", "EXTI 0.01"), ("SWAT g", "SWAT 0.3 2.0")])
def test_converged_blocks_agree_with_extinction_or_solvent(tmp_path, name, line):
    ins = S.ins("p-1", ATOMS, instructions=[line, "BLOC 1 -1 BR1 > O1", "BLOC 2 -2 N1 > LAST"], ls=40)
    data = S.data("p-1", ATOMS, exti=0.02) if name == "EXTI" else solvent_data()
    c = compare.compare(ins, data, tmp_path, name="x", mem="2g")
    assert not c.failures, compare.format_comparison(c)
    rows = {r.item: r.ok for r in c.rows}
    assert rows[name] and rows[name + " su"]


def test_converged_blocks_with_solvent_from_a_start_whose_first_step_takes_u_to_zero(tmp_path):
    """The first cycle takes U below 0, where it is 0, and the blocks go on from there to the values of the data."""
    ins = S.ins("p-1", ATOMS, instructions=["SWAT 0.4 3", "BLOC 1 -1 BR1 > O1", "BLOC 2 -2 N1 > LAST"], ls=40)
    c = compare.compare(ins, solvent_data(g=0.5, u=0.8), tmp_path, name="x", mem="2g")
    assert not c.failures, compare.format_comparison(c)
    rows = {r.item: r.ok for r in c.rows}
    assert rows["SWAT g"] and rows["SWAT g su"] and rows["SWAT U"] and rows["SWAT U su"]
    first = job.refine_files(tmp_path / "takanawa" / "x.ins", strict=True).cycles[0]
    assert first.swat_rows[1][1] == 0.0 and first.swat_rows[1][3] < 0


def constrained(case, cycles, more=None):
    """(.ins, .hkl) of ATOMS with `case` (EADP, EXYZ, FVAR or SUMP) in two blocks."""
    changes, lines, values, fvar = {
        "eadp": ({}, ["EADP C1 C2", "BLOC 1 -1 BR1 > O1", "BLOC 2 -2 N1 > LAST"], (1.0,), "1.0"),
        "exyz": ({"C2": {"sof": "10.5"}, "C3": {"element": "N", "xyz": (0.21, 0.52, 0.23), "sof": "10.5"}},
                 ["EXYZ C2 C3", "EADP C2 C3", "BLOC 1 -1 BR1 > C2", "BLOC 2 -2 O1 > LAST", "BLOC -1 C3"], (1.0,), "1.0"),
        "fvar": ({"C2": {"sof": "21.0"}, "C3": {"sof": "-21.0"}},
                 ["BLOC 1 -1 BR1 > C2 C3", "BLOC 2 -2 O1 N1 S1 C4"], (1.0, 0.65), "1.0 0.6"),
        "sump": ({"C2": {"sof": "21.0"}, "C3": {"sof": "31.0"}},
                 ["SUMP 1.0 0.02 1 2 1 3", "BLOC 1 -1 BR1 > C2 C3", "BLOC 2 -2 O1 N1 S1 C4"], (1.0, 0.65, 0.35),
                 "1.0 0.6 0.4"),
    }[case]
    atoms = []
    for a in ATOMS:
        change = changes.get(a.name, {})
        atoms.append(A(a.name, change.get("element", a.element), change.get("xyz", a.xyz), sof=change.get("sof")))
    ins = S.ins("p-1", atoms, instructions=lines, ls=cycles, fvar=fvar, more=more)
    return ins, S.data("p-1", atoms, fvar_values=values)


@pytest.mark.parametrize("case", ["eadp", "exyz", "fvar", "sump"])
def test_constrained_blocks_as_shelxl(tmp_path, case):
    theirs, ours = both(tmp_path / "cycles", *constrained(case, 4, more=3))
    assert tables(theirs) and tables(ours) == tables(theirs)        # what each cycle refines
    # (an odd number of cycles: FVAR is in the first block only, and SHELXL writes 9.99999 for its su in the second)
    (tmp_path / "end").mkdir()
    c = compare.compare(*constrained(case, 39), tmp_path / "end", name="x", mem="2g")
    assert not c.failures, compare.format_comparison(c)


def test_blocks_of_a_polar_space_group_differ_as_without_bloc_only(tmp_path):
    # all atoms in one block: the differences are those of the full matrix (the su along the polar axis and where the
    # origin ends, spec D-127)
    data = S.data("p21", ATOMS)
    failures = []
    for name, lines in (("full", []), ("bloc", ["BLOC 1 -1"])):
        (tmp_path / name).mkdir()
        c = compare.compare(S.ins("p21", ATOMS, instructions=lines, ls=40), data, tmp_path / name, name="x", mem="2g")
        failures.append({r.item for r in c.failures})
    assert failures[1] <= failures[0]


def test_the_su_of_distances_and_angles_of_blocks_as_shelxl(tmp_path):
    # the largest that a block gives, which is smaller than that of the full matrix across and within the blocks
    lines = "BLOC 1 -1 C1 > C3\nBLOC 2 -2 C4 > C6\n"
    text = (bond_probe.cases()["base"].replace("L.S. 0", "L.S. 30").replace("DELU\n", "")
            .replace("SIMU .004 .008 2\n", "").replace("FVAR", "ACTA\n" + lines + "FVAR", 1))
    hkl = bond_probe.survey.probe.hkl_text(bond_probe.survey.micro(), d_min=1., seed=14)
    theirs, ours = both(tmp_path, text, hkl)
    sections = [t.split(" Bond lengths and angles\n", 1)[1].split("\n R1 =", 1)[0] for t in (theirs, ours)]
    assert sections[0] == sections[1]
    assert "(0.0011)" in sections[0]        # (the full matrix writes 0.0015 for these bonds)
    cifs = [(tmp_path / program / "x.cif").read_text(encoding="latin-1") for program in ("shelxl", "takanawa")]
    assert [re.findall(r"_refine_ls_matrix_type\s+(\S+)", c) for c in cifs] == [["fullcycle"], ["fullcycle"]]
    geometry = [[l.split() for l in c.split("_geom_bond_atom_site_label_1", 1)[1].split("_shelx_res_file", 1)[0].split("\n")
                 if re.match(r" ?C\d ", l)] for c in cifs]
    assert geometry[0] == geometry[1] and len(geometry[0]) > 10
