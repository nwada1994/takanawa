"""EADP and EXYZ (shelx/shared.py, docs/findings/eadp-exyz.md): the groups, the first atom of the
file as the owner of the parameters, the checks, the constraints and a few cycles."""

import pytest

from takanawa import reflections
from takanawa.refine import Refinement
from takanawa.shelx import build, insfile, policy

from test_job import write_hkl

HEAD = """TITL shared
CELL .71073 10 11 12 90 90 90
ZERR 2 .001 .001 .001 0 0 0
LATT 1
SFAC C H
DISP $C 0 0 0
DISP $H 0 0 0
UNIT 12 2
L.S. 3
WGHT .05 .5
FVAR 1.0 0.04 0.06
"""
ATOMS = """C1 1 .10 .20 .30 11 .025 .035 .045 .002 .003 -.001
C2 1 .22 .21 .31 11 .028 .037 .043 .003 .002 0
C3 1 .31 .31 .22 11 .031 .039 .041 .004 .001 .001
C4 1 .41 .12 .33 11 .034 .041 .039 .005 0 .002
C5 1 .12 .42 .13 11 .037 .043 .037 .006 -.001 .003
C6 1 .52 .33 .43 11 .040 .045 .035 .007 -.002 .004
"""
ISO = """C1 1 .10 .20 .30 11 .021
C2 1 .22 .21 .31 11 .027
C3 1 .31 .31 .22 11 .033
C4 1 .41 .12 .33 11 .039
C5 1 .12 .42 .13 11 .045
C6 1 .52 .33 .43 11 .051
"""


def text(instructions="", atoms=ATOMS, head=HEAD):
    return head + instructions + ("\n" if instructions else "") + atoms + "HKLF 4\nEND\n"


def groups(instructions, **kw):
    ins = insfile.read(text(instructions, **kw))
    return ins.shared_u, ins.shared_sites


# ---------------------------------------------------------------- the groups

@pytest.mark.parametrize("lines, u_groups", [
    ("EADP C1 C2", [(0, 1)]),
    ("EADP C2 C1", [(0, 1)]),                      # file order, not instruction order
    ("EADP C4 C2", [(1, 3)]),
    ("EADP C3 C2 C1", [(0, 1, 2)]),
    ("EADP C1 C2\nEADP C3 C4", [(0, 1), (2, 3)]),
    ("EADP C1 C2\nEADP C2 C3", [(0, 1, 2)]),       # chained lists make one group
    ("EADP C3 C4\nEADP C1 C3", [(0, 2, 3)]),
    ("EADP C1 C1 C2", [(0, 1)]),
    ("EADP C1 C2\nEADP C1 C2", [(0, 1)]),
    ("EADP C1 > C3", [(0, 1, 2)]),
    ("EADP C1 > C3 C5", [(0, 1, 2, 4)]),
    ("eadp c1 c2", [(0, 1)]),
    ("EADP C1", []),                                # a single atom, no atom, nothing
    ("EADP", []),
    ("EADP C1 C1", []),
])
def test_eadp_groups(lines, u_groups):
    assert groups(lines) == (u_groups, [])


def test_exyz_groups_are_apart_from_eadp():
    assert groups("EXYZ C1 C2\nEADP C2 C3") == ([(1, 2)], [(0, 1)])
    assert groups("EXYZ C3 C2 C1\nEXYZ C5 C4") == ([], [(0, 1, 2), (3, 4)])


def test_a_read_without_the_groups_keeps_each_atoms_own_values():
    """shared.apply gives the atoms after the first of a group the first atom's values; the
    comparison reads a .res that way without it, so that each atom's own line is compared."""
    instructions = "EADP C1 C2\nEXYZ C1 C2"
    shared = insfile.read(text(instructions))
    own = insfile.read(text(instructions), apply_shared=False)
    assert [c.written for c in shared.atoms[1].u] == [c.written for c in shared.atoms[0].u]
    assert [c.written for c in own.atoms[1].u] == [.028, .037, .043, .003, .002, 0]
    assert [c.written for c in own.atoms[1].site] == [.22, .21, .31]
    assert own.shared_u == [] and own.shared_sites == []


def test_the_first_atom_of_the_file_gives_the_parameters():
    ins = insfile.read(text("EADP C3 C1 C2\nEXYZ C2 C1"))
    c1, c2, c3 = ins.atoms[:3]
    assert [c.written for c in c2.u] == [c.written for c in c1.u] == [c.written for c in c3.u]
    assert [c.written for c in c1.u] == [.025, .035, .045, .002, .003, -.001]
    assert [c.written for c in c2.site] == [.10, .20, .30]
    assert [c.written for c in c3.site] == [.31, .31, .22]


@pytest.mark.parametrize("first, second, expected", [
    ("21.0", "0.030", [21.0]),          # a code of the first atom reaches the others
    ("0.030", "21.0", [0.030]),         # a code of a later atom is dropped
    ("10.030", "21.0", [10.030]),       # fixed
    ("21.0", "31.0", [21.0]),
])
def test_codes_of_the_first_atom_are_the_groups(first, second, expected):
    atoms = ISO.replace("C1 1 .10 .20 .30 11 .021", "C1 1 .10 .20 .30 11 " + first).replace(
        "C2 1 .22 .21 .31 11 .027", "C2 1 .22 .21 .31 11 " + second)
    ins = insfile.read(text("EADP C1 C2", atoms=atoms))
    assert [c.written for c in ins.atoms[0].u] == expected == [c.written for c in ins.atoms[1].u]


def test_a_free_variable_only_a_later_atom_used_is_no_longer_used():
    atoms = ATOMS.replace("C2 1 .22 .21 .31 11 .028", "C2 1 .22 .21 .31 11 31.0")
    ins = insfile.read(text("EADP C1 C2", atoms=atoms))
    assert {c.free_variable for a in ins.atoms for c in a.u} == {None}


def test_names_in_residues_and_parts():
    atoms = """RESI 1 LIG
C1 1 .10 .20 .30 11 .025 .035 .045 .002 .003 -.001
C2 1 .22 .21 .31 11 .028 .037 .043 .003 .002 0
RESI 2 LIG
C1 1 .41 .12 .33 11 .034 .041 .039 .005 0 .002
C2 1 .12 .42 .13 11 .037 .043 .037 .006 -.001 .003
"""
    assert groups("EADP_1 C1 C2", atoms=atoms)[0] == [(0, 1)]
    assert groups("EADP_LIG C1 C2", atoms=atoms)[0] == [(0, 1), (2, 3)]
    assert groups("EADP_* C1 C2", atoms=atoms)[0] == [(0, 1), (2, 3)]
    assert groups("EADP C1_1 C1_2", atoms=atoms)[0] == [(0, 2)]
    with pytest.raises(insfile.ShelxError, match="No match for C1"):
        groups("EADP C1 C2", atoms=atoms)             # residue 0 has no such atoms
    parts = """C1 1 .10 .20 .30 11 .025 .035 .045 .002 .003 -.001
PART 1
C2 1 .22 .21 .31 11 .028 .037 .043 .003 .002 0
PART 2
C2 1 .25 .20 .15 11 .021 .022 .023 .001 .0015 -.001
PART 0
C3 1 .31 .31 .22 11 .031 .039 .041 .004 .001 .001
"""
    assert groups("EADP C1 C2", atoms=parts)[0] == [(0, 1, 2)]       # a name stands for all its PARTs
    assert groups("EADP C1 C2^a", atoms=parts)[0] == [(0, 1)]
    assert groups("EADP C2", atoms=parts)[0] == [(1, 2)]


@pytest.mark.parametrize("line, message", [
    ("EADP C1 ZZ", "No match for ZZ in EADP"),
    ("EADP 0.1 C1 C2", "WRONG NUMBER OF NUMERICAL PARAMETERS"),
    ("EADP C2 < C1", "< NOT ALLOWED HERE"),
    ("EADP $C", r"\$C NOT ALLOWED HERE"),
    ("EXYZ $C", r"\$C NOT ALLOWED HERE"),
    ("EADP C1 > LAST", "LAST"),
    ("EQIV $1 -X,-Y,-Z\nEADP C1 C2_$1", "symmetry equivalent"),
    ("EQIV $1 -X,-Y,-Z\nEXYZ C1 C2_$1", "symmetry equivalent"),
])
def test_name_errors(line, message):
    with pytest.raises(insfile.ShelxError, match=message):
        insfile.read(text(line))


def test_isotropic_with_anisotropic_stops_with_the_atom_that_differs():
    atoms = ATOMS.replace("C2 1 .22 .21 .31 11 .028 .037 .043 .003 .002 0", "C2 1 .22 .21 .31 11 .03")
    for line in ("EADP C1 C2", "EADP C2 C1"):
        with pytest.raises(insfile.ShelxError, match="MIXED ISOTROPIC/ANISOTROPIC EADP INVOLVING C2"):
            insfile.read(text(line, atoms=atoms))
    insfile.read(text("EXYZ C1 C2", atoms=atoms))          # EXYZ does not mind


# ---------------------------------------------------------------- policy and the model

def verdict(instructions, **kw):
    return policy.check(insfile.read(text(instructions, **kw)))


def test_the_instructions_are_accepted():
    v = verdict("EADP C1 C2\nEADP C2 C3\nEXYZ C2 C3")          # C3 is tied to C2 by EADP
    assert v.errors == [] and v.warnings == []


def test_riding_u_and_afix_atoms_are_refused():
    riding_u = ISO + "H6 2 .5 .3 .4 11 -1.2\n"
    errors = verdict("EADP C6 H6", atoms=riding_u).errors
    assert len(errors) == 1 and "riding U" in errors[0]
    in_afix = ISO + "AFIX 43\nH6 2 .5 .3 .4 11 .05\nAFIX 0\n"
    errors = verdict("EADP H6 C5", atoms=in_afix).errors
    assert len(errors) == 1 and "AFIX group" in errors[0]
    errors = verdict("EXYZ H6 C5", atoms=in_afix).errors      # and H6 is not tied to C5 by EADP
    assert len(errors) == 2 and "AFIX group" in errors[0] and "not shared" in errors[1]


def test_a_negative_free_variable_u_in_a_group_is_refused():
    atoms = ATOMS.replace("C1 1 .10 .20 .30 11 .025", "C1 1 .10 .20 .30 11 -21.0")
    errors = verdict("EADP C1 C2", atoms=atoms).errors
    assert len(errors) == 1 and "negative free variable" in errors[0]
    assert verdict("", atoms=atoms).errors == []                # alone: a fixed value (step 20-1)


def test_a_negative_free_variable_u_of_a_later_atom_is_refused_too():
    """The codes of the atoms after the first are dropped by the group, so the check reads each
    atom's own U before that (shared.apply)."""
    atoms = ATOMS.replace("C2 1 .22 .21 .31 11 .028", "C2 1 .22 .21 .31 11 -31.0")
    errors = verdict("EADP C1 C2", atoms=atoms).errors
    assert len(errors) == 1 and "negative free variable" in errors[0] and "C2" in errors[0]
    assert verdict("", atoms=atoms).errors == []                # alone: a fixed value (20-1)


def test_a_riding_u_with_an_anisotropic_parent_stops_with_shelxls_message():
    atoms = ATOMS + "H6 2 .5 .3 .4 11 -1.2\n"          # C6 is anisotropic, H6 rides on it
    with pytest.raises(insfile.ShelxError, match="MIXED ISOTROPIC/ANISOTROPIC EADP INVOLVING H6"):
        insfile.read(text("EADP C6 H6", atoms=atoms))


def test_the_parent_of_an_afix_group_may_not_share_its_site():
    atoms = ISO.replace("C6 1 .52 .33 .43 11 .051", "C6 1 .52 .33 .43 11 .051\nAFIX 43\nH6 2 .5 .3 .4 11 .05\nAFIX 0")
    assert verdict("EADP C6 C5", atoms=atoms).errors == []
    errors = verdict("EXYZ C6 C5", atoms=atoms).errors        # and C6 is not tied to C5 by EADP
    assert len(errors) == 2 and "parent of an AFIX group" in errors[0] and "not shared" in errors[1]


def test_exyz_with_no_cycles_is_refused_because_shelxl_does_not_finish():
    errors = policy.check(insfile.read(text("EXYZ C1 C2").replace("L.S. 3", "L.S. 0"))).errors
    assert len(errors) == 2 and "EXYZ with L.S. 0" in errors[0] and "not shared" in errors[1]
    assert policy.check(insfile.read(text("EADP C1 C2").replace("L.S. 3", "L.S. 0"))).errors == []


def test_exyz_with_fixed_coordinates_is_refused():
    atoms = ATOMS.replace("C2 1 .22 .21 .31 11", "C2 1 10.22 10.21 10.31 11")
    errors = verdict("EXYZ C1 C2", atoms=atoms).errors
    assert len(errors) == 1 and "fixed or free-variable coordinates" in errors[0]


# EXYZ without EADP: SHELXL keeps the input U of each atom after the first of the group (in the
# order of the file) unless EADP ties it to the first atom (docs/findings/exyz-without-eadp.md)

@pytest.mark.parametrize("instructions, named", [
    ("EXYZ C1 C2", ["C2"]),                               # no EADP at all
    ("EXYZ C1 C2 C3", ["C2", "C3"]),                      # three atoms, none tied
    ("EXYZ C1 C2 C3\nEADP C1 C2", ["C3"]),                # the third is tied to no atom of the group
    ("EXYZ C1 C2\nEADP C2 C3", ["C2"]),                   # EADP ties C2 to another atom only
    ("EXYZ C1 C3\nEADP C1 C2", ["C3"]),                   # C1 is tied to C2, which is not in the group
    ("EXYZ C3 C2 C1\nEADP C1 C2", ["C3"]),                # the first atom is C1 (file order), not C3
])
def test_exyz_atoms_whose_u_is_not_tied_to_the_first_atom_by_eadp_are_refused(instructions, named):
    errors = verdict(instructions).errors
    assert len(errors) == len(named), errors
    for atom, error in zip(named, errors):
        assert "not shared with the first atom of the group by EADP" in error, error
        assert "(%s, line" % atom in error, (atom, error)


@pytest.mark.parametrize("instructions", [
    "EXYZ C1 C2\nEADP C1 C2",                             # the second atom is tied to the first
    "EXYZ C3 C2 C1\nEADP C1 C2 C3",                       # the order of the instruction does not matter
    "EXYZ C1 C2 C3\nEADP C1 C2\nEADP C2 C3",              # chained EADP lists tie all three
    "EXYZ C1 C2\nEADP C1 C2\nEADP C3 C4",                 # an EADP group elsewhere does not matter
])
def test_exyz_atoms_tied_to_the_first_atom_by_eadp_are_accepted(instructions):
    assert verdict(instructions).errors == []


def test_exyz_without_eadp_is_refused_for_isotropic_and_mixed_u_too():
    errors = verdict("EXYZ C1 C2", atoms=ISO).errors
    assert len(errors) == 1 and "(C2, line" in errors[0]
    assert verdict("EADP C1 C2\nEXYZ C1 C2", atoms=ISO).errors == []
    mixed = ATOMS.replace("C2 1 .22 .21 .31 11 .028 .037 .043 .003 .002 0", "C2 1 .22 .21 .31 11 .03")
    errors = verdict("EXYZ C1 C2", atoms=mixed).errors
    assert len(errors) == 1 and "(C2, line" in errors[0]


def test_an_eadp_group_refused_for_another_reason_still_ties_its_atoms():
    """The EADP of a riding U is refused by itself; the EXYZ on the same atoms is not a second
    refusal for the same U (the input does tie them)."""
    riding_u = ISO + "H6 2 .5 .3 .4 11 -1.2\n"
    errors = verdict("EADP C6 H6\nEXYZ C6 H6", atoms=riding_u).errors
    assert len(errors) == 1 and "riding U" in errors[0]


def test_a_distance_between_atoms_that_share_their_site_is_refused_by_the_model():
    model = build.build(text("EXYZ C1 C2\nDFIX 1.5 C1 C2"))
    assert any("distance restraint between atoms that share their coordinates" in e
               for e in model.unsupported)
    model = build.build(text("EXYZ C1 C2\nSADI C1 C2 C2 C3"))
    assert any("share their coordinates" in e for e in model.unsupported)
    model = build.build(text("EXYZ C1 C2\nDFIX 1.5 C1 C3"))
    assert not model.unsupported


def test_exyz_in_a_polar_space_group_is_refused_by_the_model():
    """The origin of P 1 21 1 floats along its polar axis: EXYZ there is not verified against shelxl
    (docs/findings/eadp-exyz.md).  EADP is not refused here: its U is not in the origin rows, and
    plain polar groups are accepted (docs/findings/shift-rule.md)."""
    polar = "LATT -1\nSYMM -X,Y+1/2,-Z"
    assert any("polar space group" in e for e in
               build.build(text("EXYZ C1 C2").replace("LATT 1", polar)).unsupported)
    assert not any("polar space group" in e for e in
                   build.build(text("EADP C1 C2").replace("LATT 1", polar)).unsupported)
    assert not any("polar space group" in e for e in build.build(text("EXYZ C1 C2")).unsupported)


def test_a_second_constraint_on_the_same_parameters_is_named_by_the_model():
    """smtbx drops a constraint that sets parameters another one has set, with a warning; the
    model names it instead, so that the run stops (build._conflicting_constraints)."""
    from smtbx.refinement.constraints.site import shared_site
    model = build.build(text("EXYZ C1 C2"))
    assert build._conflicting_constraints(model) == []
    model.constraints.append(shared_site(ind_sequence=(0, 1)))      # the sites of C1 and C2 again
    (message,) = build._conflicting_constraints(model)
    assert message == "takanawa does not support a shared_site that sets parameters another " \
                      "constraint already sets"


def test_a_special_position_is_refused_by_the_model():
    atoms = ATOMS.replace("C1 1 .10 .20 .30", "C1 1 0 0 0")
    model = build.build(text("EADP C1 C2", atoms=atoms).replace("LATT 1", "LATT 1\nSYMM -X,Y,-Z"))
    assert any("EADP for an atom on a special position" in e for e in model.unsupported)
    model = build.build(text("EXYZ C2 C1", atoms=atoms).replace("LATT 1", "LATT 1\nSYMM -X,Y,-Z"))
    assert any("EXYZ for an atom on a special position" in e for e in model.unsupported)


def n_independents(model):
    from smtbx.refinement import constraints
    xs = model.xray_structure
    rp = constraints.reparametrisation(xs, model.constraints, model.connectivity_table(),
                                       temperature=model.temperature)
    return rp.n_independents


def test_the_model_ties_u_and_sites_once():
    n = n_independents(build.build(text()))
    assert n_independents(build.build(text("EADP C1 C2"))) == n - 6
    assert n_independents(build.build(text("EADP C1 C2 C3"))) == n - 12
    assert n_independents(build.build(text("EXYZ C1 C2"))) == n - 3
    assert n_independents(build.build(text("EXYZ C1 C2\nEADP C1 C2"))) == n - 9
    assert n_independents(build.build(text("EADP C1 C2", atoms=ISO))) == n_independents(
        build.build(text(atoms=ISO))) - 1
    assert n_independents(build.build(text("EADP C1 C2", atoms=ISO.replace("C1 1 .10 .20 .30 11 .021",
                                                                          "C1 1 .10 .20 .30 11 10.021")))) == \
        n_independents(build.build(text(atoms=ISO))) - 2     # the group's U is fixed: no parameter


# ---------------------------------------------------------------- a few cycles

def refinement(tmp_path, instructions, atoms=ATOMS, truth=None, cycles=None, **kw):
    """A refinement of the made-up structure with data of the constrained model itself
    (`truth` has the instructions of the data; default: the same)."""
    ins = text(instructions, atoms=atoms)
    write_hkl(build.build(text(truth if truth is not None else instructions, atoms=atoms)),
              tmp_path / "data.hkl", d_min=1.0)
    model = build.build(ins)
    raw = reflections.read_hklf4((tmp_path / "data.hkl").read_text(),
                                 model.xray_structure.crystal_symmetry())
    fo, _ = reflections.prepare(raw, model.wavelength)
    r = Refinement(model, fo, may_parallelise=False, **kw)
    r.evaluate()
    return r


def u_cif(r, i):
    from cctbx import adptbx
    s = r.stored_structure()
    sc = s.scatterers()[i]
    return adptbx.u_star_as_u_cif(s.unit_cell(), sc.u_star) if sc.flags.use_u_aniso() else sc.u_iso


def test_shared_u_and_sites_stay_shared_through_the_cycles(tmp_path):
    r = refinement(tmp_path, "EADP C1 C2 C3\nEXYZ C4 C5")
    for _ in range(3):
        r.cycle()
    assert u_cif(r, 1) == pytest.approx(u_cif(r, 0), abs=1e-12)
    assert u_cif(r, 2) == pytest.approx(u_cif(r, 0), abs=1e-12)
    sc = r.model.xray_structure.scatterers()
    assert tuple(sc[3].site) == pytest.approx(tuple(sc[4].site), abs=1e-12)


def test_the_parameters_are_counted_once(tmp_path):
    plain = refinement(tmp_path, "")
    shared = refinement(tmp_path, "EADP C1 C2 C3\nEXYZ C4 C5")
    assert shared.n_parameters == plain.n_parameters - 12 - 3


def test_the_shift_names_the_first_atom_of_the_file(tmp_path):
    r = refinement(tmp_path, "EADP C3 C1")
    names = r._parameter_names()
    assert ("U11", "C1") in names and ("U11", "C3") not in names


def test_a_broken_relation_stops_the_run(tmp_path):
    r = refinement(tmp_path, "EADP C1 C2\nEXYZ C4 C5")
    r.cycle()
    sc = r.model.xray_structure.scatterers()
    sc[1].u_star = tuple(v * 1.1 for v in sc[1].u_star)
    with pytest.raises(ValueError, match="EADP group: C1 and C2 have different U after cycle 7"):
        r._verify_parameter_relations(7)
    sc[1].u_star = sc[0].u_star
    sc[4].site = tuple(v + .01 for v in sc[4].site)
    with pytest.raises(ValueError, match="EXYZ group: C4 and C5 have different coordinates"):
        r._verify_parameter_relations(7)


def test_a_coded_field_that_moved_stops_the_run(tmp_path):
    atoms = ATOMS.replace("C1 1 .10 .20 .30 11 .025", "C1 1 .10 .20 .30 11 21.0")
    r = refinement(tmp_path, "EADP C1 C2", atoms=atoms)
    r.cycle()
    r._verify_parameter_relations(1)
    sc = r.model.xray_structure.scatterers()
    from cctbx import adptbx
    uc = r.model.xray_structure.unit_cell()
    cif = list(adptbx.u_star_as_u_cif(uc, sc[0].u_star))
    cif[0] += .001
    sc[0].u_star = sc[1].u_star = adptbx.u_cif_as_u_star(uc, tuple(cif))
    with pytest.raises(ValueError, match="U11 is .* as its fv code gives"):
        r._verify_parameter_relations(1)


def test_a_coded_leader_carries_the_group_through_the_linear_transform(tmp_path):
    atoms = ATOMS.replace("C1 1 .10 .20 .30 11 .025", "C1 1 .10 .20 .30 11 21.0").replace(
        "C2 1 .22 .21 .31 11 .028", "C2 1 .22 .21 .31 11 31.0")
    r = refinement(tmp_path, "EADP C1 C2", atoms=atoms)
    for _ in range(3):
        r.cycle()
    fv = r.free_variables()
    assert u_cif(r, 0)[0] == pytest.approx(fv[2]) == pytest.approx(u_cif(r, 1)[0])
    assert 3 not in r.carried_free_variables              # the second atom's code is dropped
    assert r.n_unused_free_variables == 1


# ---------------------------------------------------------------- the .res

def written(tmp_path, instructions, atoms=ATOMS, cycles=1):
    from takanawa import job
    ins = text(instructions, atoms=atoms).replace("L.S. 3", "L.S. %d" % cycles)
    write_hkl(build.build(text(instructions, atoms=atoms)), tmp_path / "x.hkl", d_min=1.0)
    (tmp_path / "x.ins").write_text(ins)
    job.refine_files(tmp_path / "x.ins")
    return (tmp_path / "x.res").read_text()


def test_the_res_keeps_the_instructions_and_gives_the_group_its_values(tmp_path):
    res = written(tmp_path, "EADP C1 C2\nEXYZ C1 C2")
    lines = res.splitlines()
    assert "EADP C1 C2" in lines and "EXYZ C1 C2" in lines
    c1 = next(i for i, l in enumerate(lines) if l.startswith("C1 "))
    c2 = next(i for i, l in enumerate(lines) if l.startswith("C2 "))
    assert lines[c1].split()[2:5] == lines[c2].split()[2:5]
    assert lines[c1 + 1] == lines[c2 + 1]
    assert lines[c1].split()[6:8] == lines[c2].split()[6:8]


def test_the_res_writes_the_first_atoms_code_for_every_atom_and_fvar_before_the_atoms(tmp_path):
    atoms = ATOMS.replace("C1 1 .10 .20 .30 11 .025", "C1 1 .10 .20 .30 11 21.0").replace(
        "C2 1 .22 .21 .31 11 .028", "C2 1 .22 .21 .31 11 31.0")
    res = written(tmp_path, "EADP C1 C2", atoms=atoms)
    lines = res.splitlines()
    assert lines.index("EADP C1 C2") < next(i for i, l in enumerate(lines) if l.startswith("WGHT"))
    assert next(i for i, l in enumerate(lines) if l.startswith("FVAR")) < \
        next(i for i, l in enumerate(lines) if l.startswith("C1 "))
    assert [l.split()[6] for l in lines if l.startswith(("C1 ", "C2 "))] == ["21.00000", "21.00000"]


@pytest.mark.parametrize("between", ["REM note", "SIZE .1 .2 .3", "DFIX 1.5 C1 C2", "EADP C1 C2"])
def test_fvar_goes_to_the_first_atom_whatever_stands_between(tmp_path, between):
    res = written(tmp_path, between)
    lines = res.splitlines()
    first_atom = next(i for i, l in enumerate(lines) if l.startswith("C1 "))
    assert lines[first_atom - 1].startswith("FVAR") and lines[first_atom - 2].startswith("WGHT")
    assert lines[first_atom - 3].split()[0] == between.split()[0]
