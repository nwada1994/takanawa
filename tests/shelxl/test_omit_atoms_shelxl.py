"""OMIT of atoms against shelxl (docs/findings/move-omit-atoms.md).

The synthetic structure of probe.py: which atoms the names stand for (the statistics with an OMIT are those of shelxl, with the
residues of omit_synth.py, whose structure sits at its refined values), refinements with atoms left out, restraints on them, the
warnings about names that find no atom and what stops the reading."""
import pytest

from takanawa.dev import compare, shelxl

import omit_synth
import probe

pytestmark = [
    pytest.mark.shelxl,
    pytest.mark.skipif(shelxl.find() is None, reason="shelxl not installed"),
]


def hkl():
    return probe.hkl_text(probe.ins_text(8))


def failures(c, omitted=()):
    """What is outside the criteria, without the su of the parameters of the omitted atoms: no reflection determines them, shelxl
    writes one and the same large number for all of them and takanawa the one of its singular matrix columns
    (docs/findings/move-omit-atoms.md)."""
    return [row for row in c.failures
            if not (row.item.endswith(" su") and row.item.split()[0] in omitted)]


@pytest.mark.parametrize("command", [
    "OMIT X", "OMIT_3 X", "OMIT_DEF X", "OMIT_* X", "OMIT X_2", "OMIT X_*", "OMIT_2 Z", "OMIT $C", "OMIT_2 $C", "OMIT_0 $C",
    "OMIT $C_2", "OMIT $H", "OMIT_2 $H", "OMIT CO1_2", "OMIT Y > Z", "OMIT Z > Y", "OMIT CO1 > O1 > X", "OMIT LAST",
    "OMIT Z > LAST", "OMIT $C_*", "OMIT X_0", "OMIT H3A",
])
def test_the_names_stand_for_the_same_atoms(command, tmp_path):
    ins = omit_synth.with_omit(omit_synth.with_residues(), command)
    c = compare.compare(ins, hkl(), tmp_path, name="m", mem="2g")
    # L.S. 0: R1, wR2 and GooF are those of the atoms that are left
    assert not failures(c, omit_synth.RESIDUE_CASES[command]), compare.format_comparison(c)


def refined(*commands, cycles=12):
    text = probe.ins_text(cycles).replace("L.S. %d" % cycles, "L.S. %d\nBOND $H\nCONF\nPLAN 5\nLIST 4" % cycles)
    return omit_synth.with_omit(text, *commands)


RESTRAINTS = ("DFIX 2.2 0.02 CO1 C1", "DFIX 3.6 0.02 O1 C1", "DFIX 3.0 0.02 N1 C1")


@pytest.mark.parametrize("commands, omitted", [
    (("OMIT C1",), ["C1"]),
    (("OMIT N1 O1",), ["N1", "O1"]),
    (("OMIT $H",), ["H3A", "H3B", "H3C"]),
    (("OMIT C2",), ["C2"]),                                  # the atom that sets the orientation of the methyl group
    (("OMIT C1", "EADP C1 C2"), ["C1"]),
    (("OMIT C1",) + RESTRAINTS, ["C1"]),                     # restraints place the atom that no reflection sees
    (("OMIT C1", "SIMU 0.04 C1 CO1", "DELU C1 CO1", "ISOR 0.01 C1"), ["C1"]),
], ids=["atom", "two", "hydrogen", "neighbour", "eadp", "distances", "adp_restraints"])
def test_a_refinement_without_atoms(commands, omitted, tmp_path):
    c = compare.compare(refined(*commands), hkl(), tmp_path, name="m", mem="2g")
    assert not failures(c, omitted), compare.format_comparison(c)
    # the atoms stay in name.res, and the OMIT line too
    for program in ("shelxl", "takanawa"):
        res = (tmp_path / program / "m.res").read_text()
        assert commands[0] in res
        assert all("\n%s " % name in res for name in omitted)


def run_shelxl(tmp_path, ins):
    (tmp_path / "m.ins").write_text(ins)
    (tmp_path / "m.hkl").write_text(hkl())
    shelxl.run(tmp_path, "m", flags=("-t1",), mem="2g")
    return (tmp_path / "m.lst").read_text()


def warnings_block(lst):
    """From the HKLF line of the echo to the connectivity table."""
    return lst[lst.index("\n HKLF 4"):lst.index("Covalent radii and connectivity table")]


def test_the_warnings_of_names_that_find_no_atom(tmp_path):
    from takanawa import job
    ins = omit_synth.with_omit(omit_synth.with_residues().replace("L.S. 0", "L.S. 1"), "OMIT QQ X RR", "OMIT_3 Z", "OMIT SS")
    theirs = run_shelxl(tmp_path, ins)
    mine = tmp_path / "takanawa"
    mine.mkdir()
    for name in ("m.ins", "m.hkl"):
        (mine / name).write_bytes((tmp_path / name).read_bytes())
    job.run(mine / "m")
    assert warnings_block((mine / "m.lst").read_text()) == warnings_block(theirs)


@pytest.mark.parametrize("line, words", [
    ("OMIT $C1", "UNKNOWN ELEMENT C1 IN OMIT INSTRUCTION"),
    ("OMIT CO1 < O1", "< NOT ALLOWED HERE"),
    ("OMIT > O1", "MISPLACED < OR >"),
    ("OMIT $C > O1", "BADLY PLACED > ON OMIT INSTRUCTION"),
    ("OMIT CO1 > $C", "BADLY PLACED $C ON OMIT INSTRUCTION"),
    ("OMIT QQ > O1", "BADLY PLACED > ON OMIT INSTRUCTION"),
    ("OMIT CO1 >O1", "SPACE NEEDED BEFORE AND AFTER < OR >"),
])
def test_what_stops_both(line, words, tmp_path):
    ins = omit_synth.with_omit(omit_synth.with_residues(), line)
    assert words in run_shelxl(tmp_path, ins)
    from takanawa.shelx import insfile
    with pytest.raises(insfile.ShelxError) as e:
        insfile.read(ins)
    assert words in str(e.value)
