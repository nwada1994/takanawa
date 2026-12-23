import pytest

from takanawa.shelx import insfile
from takanawa.shelx.insfile import Coded

FVAR = [0.5, 0.7, 0.25]   # fv1 (scale), fv2, fv3


@pytest.mark.parametrize("written, kind, value", [
    (0.12345, "free", 0.12345),
    (11.0, "fixed", 1.0),
    (10.5, "fixed", 0.5),
    (9.75, "fixed", -0.25),        # -0.25 fixed: add 10
    (21.0, "fv", 0.7),
    (-21.0, "fv_minus_1", 0.3),    # 1 - fv2
    (20.5, "fv", 0.35),
    (-20.5, "fv_minus_1", 0.15),   # 0.5 * (1 - fv2)
    (31.0, "fv", 0.25),
    (16.0, "fv", -4 * 0.7),        # |p| < 5: 16 = 20 - 4
    (-10.25, "zero", 0.0),
])
def test_coded(written, kind, value):
    c = Coded(written)
    assert c.kind == kind
    assert c.value(FVAR) == pytest.approx(value)


def test_riding_u():
    assert Coded(-1.2).is_riding_u and Coded(-1.5).is_riding_u
    assert not Coded(-0.3).is_riding_u and not Coded(0.05).is_riding_u


RES = """\
TITL t
CELL 0.71073 10 11 12 90 100 90
ZERR 2 0.001 0.001 0.001 0 0.01 0
LATT -1
SYMM -X, 1/2+Y, -Z
SFAC C H
SFAC O
DISP $O 0.01 0.006 0
UNIT 4 8 2
TEMP -100
WGHT 0.05
FVAR 1.0 0.6
FVAR 0.3
OMIT -3 50
OMIT 1 2 3
C1 1 0.1 0.2 0.3
C2 1 0.1 0.2 0.3 21 0.03 0.03 0.03 0 0 0
AFIX 43
H2 2 0.1 0.2 0.3 11 -1.2
AFIX 0
RESI 5 LIG
O1 3 0.4 0.4 0.4 -21 -1.5
RESI SOL 6
PART 1 31
O2 3 0.5 0.5 0.5 11 0.05
AFIX 3 0 10.5 0.04
H21 2 0.5 0.6 0.5 11 0.08
AFIX 0
PART 0
HKLF 4 1 0 0 1 0 1 0 -1 0 0
END
"""


def test_resolve():
    ins = insfile.read(RES)
    assert ins.wavelength == 0.71073 and ins.cell == (10, 11, 12, 90, 100, 90)
    assert ins.latt == -1 and ins.symm == ["-X, 1/2+Y, -Z"]
    assert ins.sfac == ["C", "H", "O"]
    assert ins.disp == {"O": (0.01, 0.006)}
    assert ins.fvar == [1.0, 0.6, 0.3]
    assert ins.temperature == -100
    assert ins.wght == (0.05, 0.0, 0.0, 0.0, 0.0, 1 / 3)
    assert ins.omit_s == -3 and ins.omit_two_theta == 50
    assert ins.omit_hkl == [(1, 2, 3)]
    assert ins.hklf_format == 4 and ins.hklf_scale == 1
    assert ins.hklf_matrix == (0, 0, 1, 0, 1, 0, -1, 0, 0)


    c1, c2, h2, o1, o2, h21 = ins.atoms
    assert (c1.sof.written, c1.sof_from, c1.u[0].written) == (11.0, "default", 0.05)
    assert not c2.is_isotropic and c2.sof.kind == "fv"
    assert h2.afix == 43 and h2.u_reference == c2.index and h2.riding_u_factor == 1.2
    # U = -T refers to the previous atom not constrained in this way: C2, not H2
    assert o1.u_reference == c2.index and o1.residue_number == 5
    assert o1.residue_class == "LIG" and o1.label == "O1_5"
    assert (o2.part, o2.residue_number, o2.residue_class) == (1, 6, "SOL")
    assert (o2.sof.written, o2.sof_from) == (31, "part")
    # PART sof overrides AFIX sof; AFIX U overrides the atom's
    assert (h21.sof.written, h21.sof_from) == (31, "part")
    assert (h21.u[0].written, h21.u_from) == (0.04, "afix")
    groups = [(g.mn, g.pivot, g.atoms) for g in ins.afix_groups]
    assert groups == [(43, c2.index, [h2.index]), (3, o2.index, [h21.index])]


@pytest.mark.parametrize("height", ["", " 8.15"])
def test_a_q_line_before_hklf_is_an_atom_but_later_ones_are_not(height):
    q = "Q1 1 0.2 0.3 0.4 11.0 0.05" + height
    ins = insfile.read(RES.replace("HKLF 4", q + "\nHKLF 4") + "Q3 1 0.1 0.2 0.3 11 0.05\n")
    atom = ins.atoms[-1]
    assert atom.name == "Q1" and atom.sfac == 1
    assert [v.written for v in atom.site] == [0.2, 0.3, 0.4]
    assert atom.u[0].written == 0.05 and len(ins.q_peaks) == 1
    assert all(a.name != "Q3" for a in ins.atoms)


def test_a_q_line_between_hklf_and_end_is_not_an_atom():
    ins = insfile.read(RES.replace("\nEND", "\nQ2 1 0.1 0.2 0.3 11 0.05\nEND"))
    assert not ins.q_peaks and all(a.name != "Q2" for a in ins.atoms)


def test_duplicate_atom():
    text = RES.replace("O2 3 0.5", "O1 3 0.5").replace("RESI SOL 6\n", "")
    text = text.replace("PART 1 31\n", "").replace("RESI 5 LIG\n", "")
    with pytest.raises(insfile.InsError):
        insfile.read(text)


@pytest.mark.parametrize("written, m, p", [
    (15, 2, -5), (25, 3, -5), (-15, -2, 5), (-25, -3, 5), (35, 4, -5), (5, 1, -5), (-45, -5, 5),
])
def test_coded_split_at_the_boundary(written, m, p):
    # ties go away from zero, as SHELXL reads them (findings R03, D58)
    assert (Coded(written).m, Coded(written).p) == (m, p)


def test_coded_tie_values_as_shelxl_gives_them():
    fvar = [0.8, 0.6, 1.1, 1.3, 1.2]
    assert Coded(-45).value(fvar) == pytest.approx(1.0)     # sof 1.0 in the listing
    assert Coded(-25).value(fvar[:3]) == pytest.approx(0.5)  # sof .5 (R03)
    assert Coded(15).value(fvar[:2]) == pytest.approx(-3.0)  # coded_half15: refused by policy


HEAD = """\
TITL t
CELL 0.71073 10 11 12 90 100 90
ZERR 2 0.001 0.001 0.001 0 0.01 0
LATT -1
SYMM -X, 1/2+Y, -Z
SFAC C H O
UNIT 4 8 2
FVAR 1.0
"""


def read(body):
    return insfile.read(HEAD + body + "HKLF 4\nEND\n")


def labels(ins, indices):
    return [ins.atoms[i].name for i in indices]


def test_frag_atoms_are_not_atoms():
    ins = read("FRAG 17 1 1 1 90 90 90\nC1 1 1.2 0 0\nC2 1 0 1.2 0\nFEND\n"
               "C1 1 0.1 0.2 0.3\n")
    assert [a.name for a in ins.atoms] == ["C1"]
    assert len(ins.fragments[17]) == 2


def test_a_name_in_a_fragment_is_not_an_atom_for_anis():
    # ANIS finds the atoms its names stand for among the atoms, not in a FRAG ... FEND: the C1 of
    # the fragment is not the one ANIS C1 names, so the C1 after the FEND is anisotropic (shelxl
    # does so; it was isotropic here because the fragment's C1 was taken for it)
    names, ins = anisotropic(extra_before="ANIS C1\nFRAG 17\nC1 1 0 0 0\nFEND\n",
                             atoms="C1 1 0.2 0.3 0.4 11 0.03\n")
    assert names == ["C1"]


def test_a_name_only_in_a_fragment_is_no_match_for_anis():
    # shelxl: "Warning: no match for 1 atoms in ANIS" for a name that is in a fragment only
    ins = insfile.read(ANIS_HEAD + "ANIS C9\nFRAG 17\nC9 1 0 0 0\nFEND\n"
                       "C1 1 0.2 0.3 0.4 11 0.03\nHKLF 4\nEND\n")
    assert "Warning: no match for 1 atoms in ANIS" in ins.warnings
    assert ins.atoms[0].is_isotropic


def test_nothing_after_hklf_is_applied():
    ins = insfile.read(HEAD + "C1 1 0.1 0.2 0.3\nHKLF 4\nWGHT 0.2 3.0\nC9 1 0 0 0\nEND\n")
    assert ins.wght[:2] == (0.1, 0.0)
    assert [a.name for a in ins.atoms] == ["C1"]
    assert [r.keyword for r in ins.after_hklf] == ["WGHT", "C9"]


def test_rigid_group_resumed_after_riding_atoms():
    ins = read("AFIX 6\nC2 1 0.1 0.1 0.1\nC3 1 0.2 0.1 0.1\nAFIX 43\n"
               "H3 2 0.25 0.15 0.1 11 -1.2\nAFIX 5\nC4 1 0.3 0.1 0.1\nAFIX 0\n")
    rigid, riding = ins.afix_groups
    assert (rigid.mn, labels(ins, rigid.atoms)) == (6, ["C2", "C3", "C4"])
    assert (riding.mn, labels(ins, riding.atoms)) == (43, ["H3"])
    assert ins.atoms[riding.pivot].name == "C3"


def test_rigid_methyl_with_afix_35():
    ins = read("AFIX 6\nC1 1 0.1 0.1 0.1\nAFIX 35\nH1A 2 0.1 0.2 0.1 11 -1.5\n"
               "H1B 2 0.2 0.1 0.1 11 -1.5\nH1C 2 0.1 0.1 0.2 11 -1.5\nAFIX 0\n")
    (rigid,) = ins.afix_groups
    assert labels(ins, rigid.atoms) == ["C1", "H1A", "H1B", "H1C"]


def test_afix_5_outside_a_rigid_group():
    with pytest.raises(insfile.InsError):
        read("AFIX 5\nC1 1 0.1 0.1 0.1\nAFIX 0\n")


def test_afix_d_zero_means_default():
    ins = read("C1 1 0.1 0.1 0.1\nAFIX 43 0\nH1 2 0.1 0.2 0.1 11 -1.2\nAFIX 0\n")
    assert ins.afix_groups[0].d is None


def test_errors():
    with pytest.raises(insfile.InsError):
        read("C1 1 0.1 0.2 0.3 31 0.05\n")        # fv3 but FVAR has 1 value
    with pytest.raises(insfile.InsError):
        read("DISP C 0.01\n")
    ins = read("RESI 1 INF\nC1 1 0.1 0.2 0.3 1.0 0.05\n")
    assert ins.atoms[0].residue_class == "INF"
    assert ins.atoms[0].sof.p == 1.0


def test_disp_needs_exactly_three_numbers():
    for line in ("DISP C 0.01 0.02\n", "DISP C 0.01 0.02 0.1 1.0\n", "DISP C 0.01 0.02 x\n"):
        with pytest.raises(insfile.InsError):
            read(line)
    assert read("DISP $C 0.01 0.02 0.1\n").disp["C"] == (0.01, 0.02)


def test_latt_without_number_is_an_error_as_in_shelxl():
    # the manual has LATT N[1], but SHELXL 2025/1 says PARAMETER OUT OF RANGE
    with pytest.raises(insfile.ShelxError, match="PARAMETER OUT OF RANGE"):
        read("LATT\n")


@pytest.mark.parametrize("line", [
    "SHEL 10", "SHEL 10 0.8 3", "SIZE 1 2 3 4", "SIZE 1", "DAMP 0 0 0", "MERG 2 1",
    "WGHT 0.1 0 0 0 0 0 0", "PART 0 1 2", "L.S. 0 0 0 0", "OMIT 1 2 3 4", "OMIT",
])
def test_the_number_of_numbers_is_checked_as_in_shelxl(line):
    # a su in brackets is one more number, so SHEL 10(1) 0.8 is three numbers
    with pytest.raises(insfile.ShelxError, match="WRONG NUMBER OF NUMERICAL PARAMETERS"):
        read(line + "\n")


@pytest.mark.parametrize("line", [
    "TEMP", "TEMP -100 5", "LATT 1 2", "DAMP", "MERG", "WGHT", "PART", "L.S.", "WGHT 0.1 0 0 0 0 0",
])
def test_these_counts_are_fine(line):
    read(line + "\n")


def test_ls_extra_numbers():
    assert read("L.S. 4 0 2\n").ls_extra == (0.0, 2.0)


@pytest.mark.parametrize("line, nrf, nextra", [
    ("L.S. 4", 0.0, 0.0), ("L.S. 4 0", 0.0, 0.0), ("L.S. 4 0 26", 0.0, 26.0), ("CGLS 4 0 111", 0.0, 111.0),
    ("L.S. 4 0 -5", 0.0, -5.0), ("L.S. 4 0 2.5", 0.0, 2.5), ("L.S. 4 3 7", 3.0, 7.0), ("", 0.0, 0.0),
])
def test_nrf_and_nextra_are_the_second_and_third_numbers(line, nrf, nextra):
    ins = read(line + "\n")
    assert (ins.nrf, ins.nextra) == (nrf, nextra)


# DAMP damp limse as the input writes them; a number left out is SHELXL's default for it
# (damp 0.7, limse 15), checked on the synthetic probe in docs/findings/damp.md
@pytest.mark.parametrize("line, damp", [
    ("", (0.7, 15.0)),                 # no DAMP line
    ("DAMP", (0.7, 15.0)),             # no numbers
    ("DAMP 0.7", (0.7, 15.0)),         # limse left out
    ("DAMP 5", (5.0, 15.0)),
    ("DAMP 0.7 15", (0.7, 15.0)),
    ("DAMP 0 1000", (0.0, 1000.0)),
])
def test_damp_numbers_and_their_defaults(line, damp):
    assert read(line + "\n" if line else "").damp == pytest.approx(damp)


# UNIT is checked when the first atom or the first L.S. or CGLS is read, whichever comes
# first; a second UNIT is an error where it stands (docs/findings/unit.md)
def without_unit(body):
    """HEAD without its UNIT line, then body (after FVAR) and the HKLF."""
    return HEAD.replace("UNIT 4 8 2\n", "") + body + "HKLF 4\nEND\n"


def test_unit_missing_at_the_first_atom():
    with pytest.raises(insfile.ShelxError, match="^UNIT MISSING$"):
        insfile.read(without_unit("C1 1 0.1 0.2 0.3\n"))


def test_unit_after_an_atom_is_missing():
    text = without_unit("C1 1 0.1 0.2 0.3\nUNIT 4 8 2\n")
    with pytest.raises(insfile.ShelxError, match="^UNIT MISSING$"):
        insfile.read(text)


def test_unit_missing_is_found_before_a_bad_atom():
    with pytest.raises(insfile.ShelxError, match="^UNIT MISSING$"):
        insfile.read(without_unit("L.S. 0\nC9 5 0.1 0.2 0.3\n"))


def test_wrong_unit_count_is_found_at_l_s_before_a_bad_atom():
    text = HEAD.replace("UNIT 4 8 2", "UNIT 4 8") + "L.S. 0\nC9 5 0.1 0.2 0.3\nHKLF 4\nEND\n"
    with pytest.raises(insfile.ShelxError, match="^WRONG NUMBER OF NUMERICAL PARAMETERS$"):
        insfile.read(text)


def test_wrong_unit_count_is_found_at_the_first_atom():
    text = HEAD.replace("UNIT 4 8 2", "UNIT 4 8") + "C9 5 0.1 0.2 0.3\nHKLF 4\nEND\n"
    with pytest.raises(insfile.ShelxError, match="^WRONG NUMBER OF NUMERICAL PARAMETERS$"):
        insfile.read(text)


def test_cgls_is_a_point_where_unit_is_checked():
    with pytest.raises(insfile.ShelxError, match="^UNIT MISSING$"):
        insfile.read(without_unit("CGLS 3\nUNIT 4 8 2\n"))


def test_a_second_unit_is_repeated():
    with pytest.raises(insfile.ShelxError, match="^REPEATED UNIT   INSTRUCTION$"):
        read("UNIT 4 8 2\n")


def test_unit_after_hklf_is_not_read():
    insfile.read(HEAD + "C1 1 0.1 0.2 0.3\nHKLF 4\nUNIT 1 2 3\nEND\n")


def test_shelxl_texts_for_disp_and_bad_atoms():
    with pytest.raises(insfile.ShelxError, match="^WRONG NUMBER OF NUMERICAL PARAMETERS$"):
        read("DISP C 0.01 0.02\n")
    with pytest.raises(insfile.ShelxError, match="^BAD ATOM OR UNKNOWN INSTRUCTION$"):
        read("C9 5 0.1 0.2 0.3\n")


# an AFIX group still open at HKLF with no atoms: riding (m > 0) is an error, the others
# are not; a group closed with no atoms is not a group (docs/findings/command-line.md §2)
def test_riding_group_open_at_hklf_without_atoms_is_incomplete():
    with pytest.raises(insfile.ShelxError, match="^INCOMPLETE AFIX   GROUP$"):
        read("C1 1 0.1 0.2 0.3\nAFIX 23\n")


def test_empty_groups_that_are_not_riding_or_still_open_are_no_error():
    ins = read("C1 1 0.1 0.2 0.3\nAFIX 2\n")
    assert ins.afix_groups == []
    ins = read("C1 1 0.1 0.2 0.3\nAFIX 13\nAFIX 0\nC2 1 0.4 0.5 0.6\n")
    assert ins.afix_groups == [] and ins.atoms[1].afix_group is None


def test_empty_groups_are_dropped_and_the_atoms_keep_their_group():
    ins = read("C1 1 0.1 0.2 0.3\nAFIX 2\nAFIX 0\nAFIX 1\nC2 1 0.4 0.5 0.6\nAFIX 0\n"
               "C3 1 0.7 0.8 0.9\n")
    assert [g.mn for g in ins.afix_groups] == [1]
    assert ins.atoms[1].afix_group == 0 and ins.atoms[2].afix_group is None
    assert ins.afix_groups[0].atoms == [1]


@pytest.mark.parametrize("line, t", [
    ("TEMP -173.15(10)", -173.15), ("TEMP-100", -100.0), ("TEMP -100(2)", -100.0),
    ("TEMP 20(-100)", 20.0), ("TEMP -100)", -100.0),
])
def test_temp_as_shelxl_reads_it(line, t):
    # the su in brackets is one more number, which TEMP does not use
    assert read(line + "\n").temperature == t


@pytest.mark.parametrize("line", ["TEMP -100 (2)", "TEMP -100.0(2)(3)", "TEMP -100()", "TEMP abc"])
def test_temp_with_a_word_that_is_no_number(line):
    with pytest.raises(insfile.ShelxError, match="ATOM NAMES NOT ALLOWED"):
        read(line + "\n")


def test_fvar_with_a_su_has_one_more_free_variable():
    assert read("FVAR 0.5(3)\n").fvar == [1.0, 0.5, 3.0]     # [1.0: the scale before FVAR]


# ANIS (docs/findings/anis.md)

ANIS_HEAD = """\
TITL t
CELL 0.71073 10 11 12 90 100 90
LATT 1
SYMM -X, 1/2+Y, 1/2-Z
SFAC C H Cl
UNIT 4 1 2
"""
ANIS_ATOMS = """\
CL1 3 0.10 0.20 0.30 11 0.03
CL2 3 0.20 0.20 0.30 11 0.03
C1 1 0.30 0.20 0.30 11 0.03
C2 1 0.40 0.20 0.30 11 0.03
H2 2 0.40 0.30 0.30 11 -1.2
C3 1 0.50 0.20 0.30 11 0.03
C4 1 0.60 0.20 0.30 11 0.03 0.03 0.03 0 0 0
C5 1 0.70 0.20 0.30 11 0.03
"""


def anisotropic(extra_before="", extra_after="", atoms=ANIS_ATOMS):
    ins = insfile.read(ANIS_HEAD + extra_before + atoms + extra_after + "HKLF 4\nEND\n")
    return [a.name for a in ins.atoms if not a.is_isotropic], ins


@pytest.mark.parametrize("lines, expected", [
    ("ANIS\n", ["CL1", "CL2", "C1", "C2", "C3", "C4", "C5"]),     # all but H, C4 was already
    ("ANIS 2\n", ["CL1", "CL2", "C4"]),
    ("ANIS -2\n", ["CL1", "CL2", "C4"]),
    ("ANIS 4\n", ["CL1", "CL2", "C1", "C2", "C4"]),
    ("ANIS 0\n", ["C4"]),
    ("ANIS C1 C3\n", ["C1", "C3", "C4"]),
    ("ANIS $Cl\n", ["CL1", "CL2", "C4"]),
    ("anis c1\n", ["C1", "C4"]),
    ("ANIS 2\nANIS 3\n", ["CL1", "CL2", "C1", "C4"]),          # the latest count replaces
    ("ANIS 3\nANIS 2\n", ["CL1", "CL2", "C4"]),
    ("ANIS\nANIS 1\n", ["CL1", "C4"]),
    ("ANIS C3\nANIS 1\n", ["CL1", "C3", "C4"]),                # the names stay
    ("ANIS 2\nANIS C3\n", ["C3", "C4"]),                       # a later ANIS has no count: 0
    ("ANIS C2\nANIS 3\n", ["CL1", "CL2", "C1", "C2", "C4"]),   # C2 uses up the count after C1
    ("ANIS 2 C3\n", ["CL1", "CL2", "C3", "C4"]),
    ("ANIS C3 2\n", ["CL1", "CL2", "C3", "C4"]),
    ("ANIS C1 > C3\n", ["C1", "C2", "C3", "C4"]),
    ("ANIS C3 > C1\n", ["C3", "C4"]),                          # backwards: only the first
    ("ANIS CL2 > C1 C5\n", ["CL2", "C1", "C2", "C3", "C4", "C5"]),   # a chain: CL2 to C5
    ("ANIS C1 C3 > C2\n", ["C1", "C3", "C4"]),
])
def test_anis(lines, expected):
    names, _ = anisotropic(lines)
    assert names == expected


def test_anis_after_the_atoms_names_them_all_the_same():
    names, _ = anisotropic(extra_after="ANIS C1 C5\n")
    assert names == ["C1", "C4", "C5"]


def test_anis_in_the_middle_counts_from_there():
    names, _ = anisotropic(atoms="CL1 3 0.1 0.2 0.3 11 0.03\nANIS 2\n"
                           "CL2 3 0.2 0.2 0.3 11 0.03\nC1 1 0.3 0.2 0.3 11 0.03\n"
                           "C2 1 0.4 0.2 0.3 11 0.03\n")
    assert names == ["CL2", "C1"]


def test_the_uij_of_a_round_atom():
    # in this cell (beta = 100) the three of the crystal axes that are not zero
    _, ins = anisotropic("ANIS C1\n")
    c1 = next(a for a in ins.atoms if a.name == "C1")
    u = [x.value(ins.fvar) for x in c1.u]
    assert u[:3] == pytest.approx([0.03] * 3)
    assert u[3] == pytest.approx(0.0, abs=1e-12) and u[5] == pytest.approx(0.0, abs=1e-12)
    # U13 = U cos(beta*) with beta* = 180 - beta for the monoclinic cell
    assert u[4] == pytest.approx(0.03 * 0.17364817766693041)


@pytest.mark.parametrize("line, message", [
    ("ANIS C1 < C3", "< NOT ALLOWED HERE"),
    ("ANIS > C1", "MISPLACED < OR >"),
    ("ANIS C1 >", "MISPLACED < OR >"),
    ("ANIS C1>C3", "SPACE NEEDED BEFORE AND AFTER < OR >"),
])
def test_anis_errors(line, message):
    with pytest.raises(insfile.ShelxError, match=message):
        anisotropic(line + "\n")


def test_anis_warns_of_names_with_no_atom():
    _, ins = anisotropic("ANIS C99 H2 C1\n")
    assert ins.warnings == ["Warning: no match for 2 atoms in ANIS"]


def test_anis_for_hydrogen_atoms_is_not_supported():
    _, ins = anisotropic("ANIS $H\n")
    assert any("ANIS" in u for u in ins.unsupported)


def test_anis_makes_fixed_and_free_variable_u_free():
    # SHELXL writes the Uij of such an atom as free values (docs/findings/anis.md)
    atoms = ("C1 1 0.3 0.2 0.3 11 10.04\nC2 1 0.4 0.2 0.3 11 21.0\n")
    ins = insfile.read(ANIS_HEAD + "FVAR 1.0 0.05\nANIS\n" + atoms + "HKLF 4\nEND\n")
    for atom, u in zip(ins.atoms, (0.04, 0.05)):
        assert [c.kind for c in atom.u] == ["free"] * 6
        assert [c.value(ins.fvar) for c in atom.u[:3]] == pytest.approx([u] * 3)


@pytest.mark.parametrize("exponent", ["1D-2", "1.0D0", "1d-2", "1E-2", "1e+2"])
@pytest.mark.parametrize("old,new", [
    ("WGHT 0.05", "WGHT {x}"),
    ("FVAR 1.0 0.6", "FVAR 1.0 {x}"),
    ("C1 1 0.1 0.2 0.3", "C1 1 {x} 0.2 0.3"),
    ("WGHT 0.05", "DFIX {x} C1 C2"),
    ("CELL 0.71073", "CELL {x}"),
    ("WGHT 0.05", "L.S. {x}"),
    ("WGHT 0.05", "HFIX {x} C1"),
    ("WGHT 0.05", "RESI {x} LIG"),
    ("SFAC C H", "SFAC C {x} 0 0 0"),
])
def test_exponents_are_rejected_in_numeric_fields(old, new, exponent):
    text = RES.replace(old, new.format(x=exponent), 1)
    with pytest.raises(insfile.InsError, match=r"line \d+: D/E exponent") as exc:
        insfile.read(text)
    assert exponent in str(exc.value)


@pytest.mark.parametrize("number", ["0.01", "-2", "1.", ".5"])
def test_plain_numbers_and_names_are_allowed(number):
    text = RES.replace("WGHT 0.05", "WGHT " + number)
    text = text.replace("C1 1 0.1", "C1E2 1 0.1")
    text = text.replace("TITL t", "TITL 1E-2").replace("TEMP -100", "REM 1D-2\nTEMP -100")
    ins = insfile.read(text)
    assert ins.atoms[0].name == "C1E2"


@pytest.mark.parametrize("value", ["1E0", "1D0"])
def test_wpdb_exponents_are_rejected(value):
    with pytest.raises(insfile.InsError, match="D/E exponent"):
        insfile.read(RES.replace("WGHT 0.05", "WPDB " + value, 1))


def test_wpdb_integer_is_accepted():
    insfile.read(RES.replace("WGHT 0.05", "WPDB 2", 1))


@pytest.mark.parametrize("height", ["42.50", "0.77", "-1.5"])
def test_one_number_after_uiso_is_ignored_as_in_the_files_of_shelxt(height):
    text = "TITL x\nCELL 0.71073 5 6 7 90 90 90\nZERR 1 0 0 0 0 0 0\nSFAC C H\nUNIT 1 1\nFVAR 1\n%s\nHKLF 4\nEND\n"
    line = "C1 1 0.1 0.2 0.3 11.00000 0.05000 "
    with_height, without = (insfile.read(text % (line + tail)).atoms[0] for tail in (height, ""))
    assert (with_height.site, with_height.sof, with_height.u) == (without.site, without.sof, without.u)
    with pytest.raises(insfile.ShelxError, match="^BAD ATOM OR UNKNOWN INSTRUCTION$"):
        insfile.read(text % (line + height + " 2.0"))


@pytest.mark.parametrize("line,limits", [("SHEL 999 0.9", (999.0, 0.9)), ("SHEL 0.9 999", (999.0, 0.9)), ("SHEL 4 1.0", (4.0, 1.0)),
                                         ("SHEL 1.0 4", (4.0, 1.0)), ("SHEL 0.9 0.9", (0.9, 0.9))])
def test_shel_limits_are_kept_as_low_then_high_resolution(line, limits):
    """The two numbers are the limits in either order (docs/findings/cif-inputs.md, 2.3)."""
    assert read(line + "\n").shel == limits
