"""HFIX, ANIS and the hydrogen groups they make, checked without shelxl (the same inputs are
compared with shelxl in tests/shelxl/test_hfix.py and others; docs/findings/hfix.md).  Inputs
come from tests/shelxl/hinputs.py."""

import re

import pytest
from cctbx import uctbx
from cctbx.array_family import flex
from scitbx.matrix import col

import hinputs
from takanawa import job
from takanawa.shelx import build, insfile, lexer


def model_of(ins):
    return build.build(ins)


def site(model, label):
    xs = model.xray_structure
    for s in xs.scatterers():
        if s.label.upper() == label.upper():
            return col(xs.unit_cell().orthogonalize(s.site))
    raise KeyError(label)


def run(tmp_path, ins, hkl):
    """The sites (Cartesian, A) of the atoms of the .res takanawa writes."""
    (tmp_path / "x.ins").write_text(ins)
    (tmp_path / "x.hkl").write_text(hkl)
    job.refine_files(tmp_path / "x.ins", tmp_path / "x.hkl", tmp_path / "x.res")
    return sites_of((tmp_path / "x.res").read_text(), hinputs.cell_of(ins))


def sites_of(res, cell):
    unit_cell = uctbx.unit_cell(cell)
    out = {}
    for r in lexer.lex(res):
        if r.kind == lexer.INSTRUCTION and r.keyword == "END":
            break
        if r.kind == lexer.ATOM:
            out[r.keyword.upper()] = col(unit_cell.orthogonalize([float(w) for w in r.words[1:4]]))
    return out


def hydrogens(model):
    xs = model.xray_structure
    return {s.label: col(xs.unit_cell().orthogonalize(s.site))
            for s in xs.scatterers() if s.scattering_type == "H"}


@pytest.mark.parametrize("sof", ["11", "10.5", "21"])
def test_generated_hydrogens_do_not_keep_the_origins_site_symmetry(sof):
    ins, _ = hinputs.synthetic(["C23"], fvar="0.9 0.4")
    ins = ins.replace("LATT -1", "LATT 1").replace("0.100000 11 ", "0.100000 %s " % sof)
    model = model_of(ins)
    xs = model.xray_structure
    copied = xs.select(flex.bool(xs.scatterers().size(), True))
    parent = xs.scatterers()[0]
    for i, (original, selected) in enumerate(zip(xs.scatterers(), copied.scatterers())):
        assert xs.unit_cell().distance(original.site, selected.site) < 1e-10
        if original.scattering_type == "H":
            assert not xs.site_symmetry_table().is_special_position(i)
            assert original.multiplicity() == xs.space_group().order_z()
            assert original.occupancy == pytest.approx(parent.occupancy)
    indices = flex.miller_index([(1, 0, 0), (0, 1, 0), (2, 3, 1)])
    from cctbx import miller
    ms = miller.set(xs.crystal_symmetry(), indices, anomalous_flag=False)
    a = ms.structure_factors_from_scatterers(xs, algorithm="direct").f_calc().data()
    b = ms.structure_factors_from_scatterers(copied, algorithm="direct").f_calc().data()
    assert max(abs(x - y) for x, y in zip(a, b)) < 1e-10


# ---------------------------------------------------------------- AFIX 153 (m = 15)

@pytest.mark.parametrize("group", ["B153_4", "B153_5"])
def test_hfix_153_puts_the_hydrogen_atom_on_the_boron_atom(group):
    # smtbx says polyhedral_bh_site has five constrained sites; the group has one hydrogen
    # atom and it is constrained, not left at 0 0 0 (the review of 61c44e0)
    ins, _ = hinputs.synthetic([group])
    m = model_of(ins)
    assert any(type(c).__name__ == "polyhedral_bh_site" for c in m.constraints)
    h = hydrogens(m)["H1"]
    assert (h - site(m, "B1")).length() == pytest.approx(1.10, abs=1e-6)


def test_afix_153_with_a_hydrogen_atom_at_coordinates_is_idealised(tmp_path):
    ins, hkl = hinputs.synthetic(["B153_5"])
    lines = [l for l in ins.split("\n") if not l.startswith("HFIX")]
    i = next(k for k, l in enumerate(lines) if l.startswith("B1 "))
    lines[i + 1:i + 1] = ["AFIX 153", "H1 2 0.1 0.1 0.15 11 -1.2", "AFIX 0"]
    got = run(tmp_path, "\n".join(lines), hkl)
    assert (got["H1"] - got["B1"]).length() == pytest.approx(1.10, abs=1e-5)


# ---------------------------------------------------------------- HFIX with n = 0, 1, 2

def hydrogen_sites(tmp_path, ins, hkl):
    return {k: v for k, v in run(tmp_path, ins, hkl).items() if k.startswith("H")}


def with_hfix(group, mn):
    ins, hkl = hinputs.synthetic([group])
    return re.sub(r"HFIX %d " % hinputs.GROUPS[group][0], "HFIX %d " % mn, ins), hkl


@pytest.mark.parametrize("n", [0, 1, 2])
def test_hfix_30_31_32_put_the_methyl_group_where_33_does_with_h2_and_h3_exchanged(tmp_path, n):
    # the review of 61c44e0: HFIX 30 was refused.  shelxl puts the hydrogen atoms of a CH3 group
    # with n = 0, 1, 2 at the staggered positions of n = 3, but H2 and H3 change places
    # (8 environments, tests/shelxl/test_hfix.py compares them with shelxl)
    ins, hkl = with_hfix("C33", 30 + n)
    (tmp_path / "n").mkdir()
    (tmp_path / "3").mkdir()
    a = hydrogen_sites(tmp_path / "n", ins, hkl)
    b = hydrogen_sites(tmp_path / "3", *with_hfix("C33", 33))
    assert sorted(a) == sorted(b) == ["H1A", "H1B", "H1C"]
    assert (a["H1A"] - b["H1A"]).length() < 1e-5
    assert (a["H1B"] - b["H1C"]).length() < 1e-5
    assert (a["H1C"] - b["H1B"]).length() < 1e-5


@pytest.mark.parametrize("group", ["C93", "C163"])
@pytest.mark.parametrize("n", [0, 1, 2])
def test_hfix_with_n_0_1_2_puts_other_groups_where_n_3_does(tmp_path, group, n):
    mn = hinputs.GROUPS[group][0]
    ins, hkl = with_hfix(group, mn - mn % 10 + n)
    (tmp_path / "n").mkdir()
    (tmp_path / "3").mkdir()
    a = hydrogen_sites(tmp_path / "n", ins, hkl)
    b = hydrogen_sites(tmp_path / "3", *with_hfix(group, mn - mn % 10 + 3))
    assert sorted(a) == sorted(b)
    for name in a:
        assert (a[name] - b[name]).length() < 1e-5, name


@pytest.mark.parametrize("group", ["C137", "O147"])
@pytest.mark.parametrize("n", [0, 1, 2])
def test_hfix_with_n_0_1_2_gives_the_torsion_groups_the_place_of_n_3(tmp_path, group, n):
    # the torsion angle comes from the difference density in both cases
    mn = hinputs.GROUPS[group][0]
    ins, hkl = with_hfix(group, mn - mn % 10 + n)
    (tmp_path / "n").mkdir()
    (tmp_path / "3").mkdir()
    a = hydrogen_sites(tmp_path / "n", ins, hkl)
    b = hydrogen_sites(tmp_path / "3", *with_hfix(group, mn - mn % 10 + 3))
    assert sorted(a) == sorted(b)
    for name in a:
        assert (a[name] - b[name]).length() < 1e-4, name


@pytest.mark.parametrize("group,mn", [("C23", 20), ("C23", 21), ("C13", 11), ("B153_5", 150)])
def test_hfix_with_n_0_1_2_of_a_ch_ch2_or_bh_group_is_a_bad_afix_group_as_in_shelxl(group, mn):
    ins, _ = with_hfix(group, mn)
    with pytest.raises(insfile.ShelxError) as e:
        model_of(ins)
    assert e.value.messages[0].startswith("BAD AFIX%4d  CONNECTIVITY OR PART NUMBERS" % mn)


@pytest.mark.parametrize("mn", [40, 41, 42])
def test_hfix_with_n_0_1_2_on_an_aromatic_ch_is_not_placed(mn):
    # shelxl puts the hydrogen atom in a place of its own (not on the bisector, and it
    # depends on the parent's coordinates in a way not found); takanawa says so
    from takanawa.shelx import policy
    ins, _ = with_hfix("C43", mn)
    errors = policy.check(insfile.read(ins)).errors
    assert any("does not place the hydrogen atoms of AFIX %d" % mn in e for e in errors)


# ---------------------------------------------------------------- ranges with residue numbers

from test_insfile import ANIS_HEAD, anisotropic     # noqa: E402

RESIDUE_ATOMS = """\
RESI 1
C1 1 0.10 0.20 0.30 11 0.03
C2 1 0.20 0.20 0.30 11 0.03
C3 1 0.30 0.20 0.30 11 0.03
RESI 2
C1 1 0.40 0.20 0.30 11 0.03
C2 1 0.50 0.20 0.30 11 0.03
C3 1 0.60 0.20 0.30 11 0.03
"""


def anisotropic_atoms(before="", atoms=RESIDUE_ATOMS, after=""):
    ins = insfile.read(ANIS_HEAD.replace("UNIT 4 1 2", "UNIT 6 1 2") + before + atoms + after
                       + "HKLF 4\nEND\n")
    return ["%s_%d" % (a.name, a.residue_number) for a in ins.atoms if not a.is_isotropic], ins


@pytest.mark.parametrize("line, expected", [
    ("ANIS C1_1 > C3_1", ["C1_1", "C2_1", "C3_1"]),
    ("ANIS C2_1 > C3_1", ["C2_1", "C3_1"]),
    ("ANIS C1_2 > C3_2", ["C1_2", "C2_2", "C3_2"]),
    ("ANIS C3_1 > C2_2", ["C3_1", "C1_2", "C2_2"]),        # from one residue into the next
    ("ANIS C1_1 > C3_2", ["C1_1", "C2_1", "C3_1", "C1_2", "C2_2", "C3_2"]),
    ("ANIS C1_* > C3_*", ["C1_1", "C2_1", "C3_1"]),            # the first atoms of those names
    ("ANIS C1_1 > C3_3", ["C1_1"]),      # no C3 in residue 3: the range never starts, C1_1 stays named
])
def test_a_range_before_the_atoms_with_residue_numbers_on_its_names(line, expected):
    # the review of 61c44e0: the end of the range was looked for by its bare name, so a name
    # with a residue (C3_1) was never found and only the first atom was taken
    names, _ = anisotropic_atoms(before=line + "\n")
    assert names == expected


def test_a_range_that_starts_at_a_name_with_no_atom_is_an_error():
    # a '>' needs a name found before it (shelxl: BADLY PLACED > ON ANIS INSTRUCTION)
    with pytest.raises(insfile.ShelxError, match="BADLY PLACED >"):
        anisotropic_atoms(before="ANIS C1_3 > C3_1\n")


def test_a_range_after_the_atoms_with_residue_numbers_on_its_names():
    names, _ = anisotropic_atoms(after="ANIS C1_2 > C3_2\n")
    assert names == ["C1_2", "C2_2", "C3_2"]


@pytest.mark.parametrize("before, expected", [
    ("ANIS C2\n", ["C2_1"]),                  # a name with no residue stands for the first atom
    ("RESI 2\nANIS C2\n", ["C2_1"]),         # of that name in the file, wherever the instruction is
    ("ANIS C1 > C3\n", ["C1_1", "C2_1", "C3_1"]),
    ("ANIS C2 > C1\n", ["C2_1"]),             # C1 is the one of the first residue: before C2, no range
    ("ANIS C2_1 > C1_1 C3_2\n", ["C2_1", "C3_1", "C1_2", "C2_2", "C3_2"]),   # the next joins C2_1
    ("ANIS_2 C2\n", ["C2_2"]),                # the residue of the instruction limits the search
    ("ANIS_2 C1 > C3\n", ["C1_2", "C2_2", "C3_2"]),
    ("ANIS_* C2\n", ["C2_1"]),
    ("ANIS C2 C2_2\n", ["C2_1", "C2_2"]),
    ("ANIS $C\n", ["C1_1", "C2_1", "C3_1", "C1_2", "C2_2", "C3_2"]),
])
def test_a_name_without_a_residue_stands_for_the_first_atom_of_that_name(before, expected):
    # the same cases as tests/shelxl/test_anis.py::test_anis_names_with_residues
    names, _ = anisotropic_atoms(before=before)
    assert names == expected


def test_hfix_range_with_residue_numbers():
    # HFIX takes the same range: C1, C2 and C3 of the residue 1 get their hydrogen atoms, those
    # of the residue 2 do not
    text = ANIS_HEAD.replace("UNIT 4 1 2", "UNIT 6 6 2") + "HFIX 23 C1_1 > C3_1\n" + RESIDUE_ATOMS \
        + "HKLF 4\nEND\n"
    ins = insfile.read(text)
    generated = [(a.name, a.residue_number) for a in ins.atoms if a.generated]
    assert generated == [("H1A", 1), ("H1B", 1), ("H2A", 1), ("H2B", 1), ("H3A", 1), ("H3B", 1)]


# ---------------------------------------------------------------- partly zero coordinates

import math                                     # noqa: E402

import torsion_synth as synth                   # noqa: E402


def explicit_methyl(res, zero, turn=50.0):
    """The .ins of the synthetic methyl group (tests/torsion_synth.py) with the AFIX 137 group
    that takanawa wrote in `res`, its atoms turned `turn` degrees about the C1-C2 bond, those of
    the list `zero` (0, 1, 2) put at 0 0 0."""
    cell = uctbx.unit_cell(synth.CELL + (90, 90, 90))
    sites = {k: v for k, v in sites_of(res, synth.CELL + (90, 90, 90)).items()}
    c1, c2 = sites["C1"], sites["C2"]
    axis = (c2 - c1).normalize()
    t = math.radians(turn)
    lines = []
    for line in res.split("\n"):
        words = line.split()
        if words and words[0] in ("H1A", "H1B", "H1C"):
            k = "ABC".index(words[0][-1])
            if k in zero:
                x = y = z = 0.0
            else:
                v = sites[words[0]] - c1
                v = (v * math.cos(t) + axis.cross(v) * math.sin(t)
                     + axis * axis.dot(v) * (1.0 - math.cos(t)))
                x, y, z = cell.fractionalize(tuple(c1 + v))
            line = "%s %s %.6f %.6f %.6f 11 -1.5" % (words[0], words[1], x, y, z)
        lines.append(line)
    return "\n".join(lines)


def methyl_run(tmp_path, ins, hkl):
    (tmp_path / "x.ins").write_text(ins)
    (tmp_path / "x.hkl").write_text(hkl)
    job.refine_files(tmp_path / "x.ins", tmp_path / "x.hkl", tmp_path / "x.res")
    return (tmp_path / "x.res").read_text()


@pytest.mark.parametrize("zero", [[0], [0, 1], [0, 2], [0, 1, 2]])
def test_a_methyl_group_whose_first_atom_has_no_coordinates_gets_its_torsion_angle_by_the_search(
        tmp_path, zero):
    # the review of 61c44e0: with H1A at 0 0 0 and H1B, H1C given, the group was not searched
    # and the origin was taken for the direction of the first atom.  shelxl searches (the given
    # H1B and H1C, turned 50 degrees from the data's torsion angle, are not kept)
    ins, hkl, expected = synth.case(30.0)
    (tmp_path / "a").mkdir()
    (tmp_path / "b").mkdir()
    first = methyl_run(tmp_path / "a", ins, hkl)          # HFIX 137: all three by the search
    explicit = explicit_methyl(first, zero)
    explicit = explicit.replace("HFIX 137 C1\n", "")
    # the AFIX line before the first hydrogen atom
    lines = explicit.split("\n")
    i = next(k for k, l in enumerate(lines) if l.startswith("H1A"))
    assert lines[i - 1].startswith("AFIX")
    got = sites_of(methyl_run(tmp_path / "b", explicit, hkl), synth.CELL + (90, 90, 90))
    for name, site in expected.items():
        assert (got[name] - site).length() < 0.03, name


@pytest.mark.parametrize("zero", [[1], [2], [1, 2]])
def test_a_methyl_group_whose_first_atom_has_coordinates_and_others_not_is_refused(zero):
    from takanawa.shelx import policy
    ins, hkl, _ = synth.case(30.0)
    # AFIX 137 written by hand, H1A given, others at the origin
    lines = [l for l in ins.split("\n") if not l.startswith("HFIX")]
    i = next(k for k, l in enumerate(lines) if l.startswith("C1 "))
    h = ["H1%s 2 %s 11 -1.5" % ("ABC"[k], "0 0 0" if k in zero else "0.45 0.5 0.5") for k in range(3)]
    lines[i + 1:i + 1] = ["AFIX 137"] + h + ["AFIX 0"]
    errors = policy.check(insfile.read("\n".join(lines))).errors
    assert any("only some have coordinates" in e for e in errors), errors


@pytest.mark.parametrize("mn,count", [(34, 3), (37, 3), (38, 3), (94, 2), (98, 2), (24, 2), (28, 2)])
@pytest.mark.parametrize("zero", [[0], [1]])
def test_a_group_that_refines_its_distance_or_torsion_angle_is_refused_where_only_some_atoms_have_coordinates(mn, count, zero):
    """The first atom of AFIX 34, 37, 38, 94, 98 (the second of AFIX 24, 28) sets the distance and the torsion angle the constraint starts
    from: at 0 0 0 it started the group at the origin (X-H 10.4 A for n = 4 and 8, the torsion angle 0.08 A off for n = 7), silently.  n = 3 is
    placed whatever the given atoms are (not refused), and a group with all its coordinates is not refused."""
    from takanawa.shelx import policy
    from test_orientation_rule import cis, model_text

    def refused(mn, zero):
        lines = ["AFIX %d" % mn] + ["H3%s 2 %s 11.0 -1.5" % ("ABC"[k], "0 0 0" if k in zero else "0.45 0.56 0.55") for k in range(count)] + ["AFIX 0"]
        text = model_text(lines, [("C", cis(1.50, "C", 40.0))])
        if mn // 10 == 2:           # a CH2 has two bonded atoms
            text = text.replace("HKLF 4", "C9   1 0.4572 0.6175 0.5000 11.0 0.05\nHKLF 4")
        errors = policy.check(insfile.read(text)).errors
        return any("only some have coordinates" in e for e in errors)
    assert refused(mn, zero)
    assert not refused(mn, [])
    assert not refused(mn - mn % 10 + 3, zero)           # the same group with n = 3

@pytest.mark.parametrize("before, after", [("", "ANIS $H\n"), ("ANIS $H\n", ""), ("", "ANIS $H C1\n")])
def test_anis_for_hydrogen_atoms_is_not_supported_before_or_after_the_atom(before, after):
    # the review of 61c44e0: after the hydrogen atom the instruction was dropped without a word
    from takanawa.shelx import policy
    names, ins = anisotropic(extra_before=before, extra_after=after)
    errors = policy.check(ins).errors
    assert any("ANIS" in e and "hydrogen" in e for e in errors), (errors, ins.unsupported)


# ---------------------------------------------------------------- residues of HFIX names

TWO_RESIDUES = """\
{first}
C1 1 0.10 0.20 0.30 11 0.03
C2 1 0.20 0.20 0.30 11 0.03
{second}
C1 1 0.40 0.20 0.30 11 0.03
C2 1 0.50 0.20 0.30 11 0.03
C3 1 0.60 0.20 0.30 11 0.03
"""


def hydrogen_parents(first, second, hfix):
    """(parent, residue) of the hydrogen atoms HFIX makes on atoms in the residues given."""
    text = (ANIS_HEAD.replace("UNIT 4 1 2", "UNIT 5 5 2") + hfix + "\n"
            + TWO_RESIDUES.format(first=first, second=second) + "HKLF 4\nEND\n")
    ins = insfile.read(text)
    atoms = ins.atoms
    return [(atoms[i - 1].name, atoms[i - 1].residue_number) for i, a in enumerate(atoms)
            if a.generated and not atoms[i - 1].generated]


@pytest.mark.parametrize("first, second, hfix, expected", [
    # a name with no residue is the atom of that name in every residue that has no class
    ("RESI 1", "RESI 2", "HFIX 13 C3", [("C3", 2)]),
    ("RESI 1", "RESI 2", "HFIX 13 C1", [("C1", 1), ("C1", 2)]),
    ("RESI 1 ABC", "RESI 2", "HFIX 13 C1", [("C1", 2)]),
    ("RESI 1", "RESI 2 ABC", "HFIX 13 C1", [("C1", 1)]),
    ("RESI 1 ABC", "RESI 2 ABC", "HFIX 13 C1", []),
    ("RESI 1 ABC", "RESI 2 ABC", "HFIX_ABC 13 C1", [("C1", 1), ("C1", 2)]),
    ("RESI 1 ABC", "RESI 2 ABC", "HFIX_2 13 C1", [("C1", 2)]),
    ("RESI 1", "RESI 2", "HFIX_2 13 C1", [("C1", 2)]),
    ("RESI 1", "RESI 2", "HFIX 13 C1_2", [("C1", 2)]),
    # in the residue 0 as well
    ("", "RESI 2", "HFIX 13 C1", [("C1", 0), ("C1", 2)]),
    # a start written with _* names its atoms in every residue and opens no range; from C1_1 the
    # range goes on to C2_2
    ("RESI 1", "RESI 2", "HFIX 13 C1_* > C2_2", [("C1", 1), ("C1", 2)]),
    ("RESI 1", "RESI 2", "HFIX 13 C1_1 > C2_2", [("C1", 1), ("C2", 1), ("C1", 2), ("C2", 2)]),
])
def test_the_atoms_an_hfix_names_with_and_without_residues(first, second, hfix, expected):
    # the review of 61c44e0 and tests/shelxl/test_hfix.py::test_the_atoms_an_hfix_names_in_residues
    assert hydrogen_parents(first, second, hfix) == expected


@pytest.mark.parametrize("residue, part, name", [
    ("", "", "C1"), ("RESI 2\n", "", "C1_2"), ("", "PART 1\n", "C1^a"), ("RESI 2\n", "PART 2\n", "C1_2^b"),
])
def test_the_name_in_a_message_has_its_residue_and_part(residue, part, name):
    ins = insfile.read(ANIS_HEAD + residue + part + "C1 1 0.1 0.2 0.3 11 0.03\nHKLF 4\nEND\n")
    atom = ins.atoms[0]
    assert insfile.display_name(atom) == name
    assert insfile.display_name(atom, with_part=False, with_residue=False) == "C1"


# ---------------------------------------------------------------- the AFIX line of an n = 0 group

def res_text(tmp_path, ins, hkl):
    (tmp_path / "x.ins").write_text(ins)
    (tmp_path / "x.hkl").write_text(hkl)
    job.refine_files(tmp_path / "x.ins", tmp_path / "x.hkl", tmp_path / "x.res")
    return (tmp_path / "x.res").read_text()


@pytest.mark.parametrize("mn, afix_lines", [(30, []), (33, ["AFIX  33", "AFIX   0"]),
                                            (31, ["AFIX  31", "AFIX   0"])])
def test_the_afix_line_of_a_group_with_n_0_is_left_out_of_the_res(tmp_path, mn, afix_lines):
    # the review of 61c44e0: shelxl writes the hydrogen atoms of HFIX 30 as plain atoms, with
    # no AFIX line and no AFIX 0 after them (tests/shelxl/test_hfix.py compares the lines)
    ins, hkl = with_hfix("C33", mn)
    res = res_text(tmp_path, ins, hkl)
    assert [l for l in res.split("\n") if l.startswith("AFIX")] == afix_lines
    assert [l.split()[0] for l in res.split("\n") if l.startswith("H1")] == ["H1A", "H1B", "H1C"]


def by_hand(group, mn, count):
    """The synthetic input of `group` with the hydrogen atoms (at 0 0 0) written as an AFIX
    group of the number mn, in place of the HFIX line."""
    ins, hkl = hinputs.synthetic([group])
    parent = next(l.split()[2] for l in ins.split("\n") if l.startswith("HFIX"))
    out = []
    for line in ins.split("\n"):
        if line.startswith("HFIX"):
            continue
        out.append(line)
        if line.split() and line.split()[0] == parent:
            out += ["AFIX %d" % mn] + ["H1%s 2 0 0 0 11 -1.2" % "ABC"[j] for j in range(count)] \
                + ["AFIX 0"]
    return "\n".join(out), hkl


@pytest.mark.parametrize("mn", [140, 141, 142])
def test_an_oh_group_written_by_hand_with_n_0_1_2_is_a_bad_afix_group_but_hfix_makes_one(mn):
    # shelxl: BAD AFIX 140 CONNECTIVITY OR PART NUMBERS: O1 BONDS TO Z001 (tests/shelxl/test_hfix.py)
    ins, _ = by_hand("O147", mn, 1)
    with pytest.raises(insfile.ShelxError) as e:
        model_of(ins)
    assert e.value.messages[0].startswith("BAD AFIX%4d  CONNECTIVITY OR PART NUMBERS: O1 BONDS TO Z001" % mn)
    ins, _ = with_hfix("O147", mn)
    model_of(ins)                               # HFIX 140: the hydrogen atom is put in place


@pytest.mark.parametrize("token,mn,group", [("3.3D1", 33, "C33"), ("1.37d2", 137, "C137")])
def test_hfix_number_rejects_fortran_d_exponents(token, mn, group):
    ins, _ = hinputs.synthetic([group])
    with pytest.raises(insfile.InsError, match="D/E exponent"):
        insfile.read(ins.replace("HFIX %d " % mn, "HFIX %s " % token))


@pytest.mark.parametrize("token", ["1D0", "1d0"])
def test_anis_count_rejects_fortran_d_exponents(token):
    ins, _ = hinputs.synthetic(["C13"])
    ins = "\n".join(line for line in ins.splitlines() if not line.startswith("HFIX"))
    with pytest.raises(insfile.InsError, match="D/E exponent"):
        insfile.read(hinputs.with_line(ins, "ANIS " + token))


@pytest.mark.parametrize("n", [0, 1, 2])
def test_placed_acetylenic_hydrogen_ignores_the_same_long_bond_as_riding(n):
    key = hinputs.with_extra_neighbour("C163", .4)
    ins, _ = hinputs.synthetic([key])
    model = model_of(ins.replace("HFIX 163 ", "HFIX %d " % (160 + n)))
    riding = model_of(ins)
    assert set(hydrogens(model)) == {"H1"}
    assert (hydrogens(model)["H1"] - hydrogens(riding)["H1"]).length() < 1e-10
    assert (hydrogens(model)["H1"] - site(model, "C1")).length() == pytest.approx(.93)


# ---------------------------------------------------------------- the digits of the parent's sof

@pytest.mark.parametrize("sof", ["10.123456", "21.123456"])
def test_a_hydrogen_atom_has_its_parents_sof_to_the_last_digit(tmp_path, sof):
    # the review of stage1/hfix: the sof went into the hydrogen lines with %.6g (10.123456 became
    # 10.1235), so the .res had 10.12350 for the hydrogen atom and 10.12346 for the parent
    ins, hkl = hinputs.synthetic(["C23"], fvar="0.9 0.4")
    ins = ins.replace("0.100000 11 ", "0.100000 %s " % sof)
    atoms = insfile.read(ins).atoms
    parent = [a for a in atoms if not a.generated and a.sof.written == float(sof)]
    hydrogens_made = [a for a in atoms if a.generated]
    assert len(parent) == 1 and len(hydrogens_made) == 2
    assert all(a.sof.written == float(sof) for a in hydrogens_made)
    printed = {r.keyword: r.words[4] for r in lexer.lex(res_text(tmp_path, ins, hkl))
               if r.kind == lexer.ATOM}
    assert {printed[a.name] for a in parent + hydrogens_made} == {"%.5f" % float(sof)}


# ---------------------------------------------------------------- the comparison of two .res files

from test_hfix import distances, same_atoms, same_groups       # noqa: E402

# a .res with an AFIX group (H1A, H1B on C1) and an atom after the group
COMPARED = """\
TITL cmp
CELL 0.71073 10 10 10 90 90 90
ZERR 1 0 0 0 0 0 0
SFAC C H
UNIT 2 2
L.S. 0
C1    1    0.200000    0.200000    0.200000    11.00000    0.03000
AFIX  23
H1A   2    0.300000    0.200000    0.200000    11.00000   -1.20000
H1B   2    0.300000    0.250000    0.200000    11.00000   -1.20000
AFIX   0
C2    1    0.320000    0.200000    0.200000    11.00000    0.03000
HKLF 4
END
"""


def test_the_same_text_compares_equal():
    same_groups(COMPARED, COMPARED)
    same_atoms(COMPARED, COMPARED)


@pytest.mark.parametrize("change", [
    # the parent of the group taken away: the group itself still matches (the review of stage1/hfix)
    lambda t: t.replace("C1    1    0.200000    0.200000    0.200000    11.00000    0.03000\n", ""),
    lambda t: t.replace("H1A   2 ", "H1A   1 "),              # an element (SFAC 1 is C)
    lambda t: t.replace("C2    1 ", "C3    1 "),              # a name
    lambda t: t.replace("C2    1 ", "RESI 2\nC2    1 "),      # a residue
    lambda t: t.replace("H1B   2 ", "PART 1\nH1B   2 "),      # a PART
    lambda t: t.replace("HKLF 4", "C3    1    0.5 0.5 0.5 11.00000 0.03000\nHKLF 4"),   # one atom more
], ids=["parent-missing", "element", "name", "residue", "part", "atom-more"])
def test_the_list_of_atoms_compares_every_atom(change):
    with pytest.raises(AssertionError):
        same_atoms(COMPARED, change(COMPARED))


def test_the_groups_compare_the_elements_of_their_atoms():
    # the review of stage1/hfix: H1A written with SFAC 1 has the same name, sof and U; only its element
    # is another, and same_groups looks at the elements too
    with pytest.raises(AssertionError):
        same_groups(COMPARED, COMPARED.replace("H1A   2 ", "H1A   1 "))


def test_sfac_lines_add_up():
    # the second review of stage1/hfix: SFAC C and SFAC H on two lines are SFAC C H, as takanawa reads them
    split = COMPARED.replace("SFAC C H\n", "SFAC C\nSFAC H\n")
    same_groups(COMPARED, split)
    same_atoms(COMPARED, split)


def test_frag_holds_no_atoms():
    # the second review of stage1/hfix: shelxl's .res leaves FRAG ... FEND out and takanawa's keeps it;
    # the atoms there are not atoms of the structure (spec §5)
    with_frag = COMPARED.replace("C1    1 ", "FRAG 17\nC9 1 0 0 0\nFEND\nC1    1 ")
    same_groups(COMPARED, with_frag)
    same_atoms(COMPARED, with_frag)


def test_an_sfac_inside_frag_is_not_read():
    # the third review of stage1/hfix: SFAC O inside FRAG ... FEND does not shift the elements after it
    in_frag = COMPARED.replace("SFAC C H\n", "SFAC C\nFRAG 17\nSFAC O\nFEND\nSFAC H\n")
    same_groups(COMPARED, in_frag)
    same_atoms(COMPARED, in_frag)
    res = "SFAC C\nFRAG 17\nSFAC O\nFEND\nSFAC H\nC1 1 0.1 0.1 0.1 11 0.05\nH1 2 0.13 0.1 0.1 11 -1.2\nEND\n"
    assert distances(res) == pytest.approx({"H1": 0.9})
