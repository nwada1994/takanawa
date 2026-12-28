"""EADP and EXYZ for atoms on special positions (docs/findings/eadp-special.md): the first atom of a group
gives the others its U with the constraints of its own site; the sites of the others are not applied."""

import io
import sys
from pathlib import Path

import numpy as np
import pytest
from cctbx import adptbx
from cctbx.array_family import flex

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts" / "dev"))

import eadp_special_synth as S                                      # noqa: E402
from takanawa import fcf, job, native_rows, reflections, torsion     # noqa: E402
from takanawa.refine import Refinement                              # noqa: E402
from takanawa.shelx import build                                    # noqa: E402

A = S.Atom
# P m m m: C1 on the mirror normal to a (U12 = U13 = 0), C2 on the one normal to b (U12 = U23 = 0), C3 general
MX = A("C1", "C", (0.0, 0.21, 0.33))
MY = A("C2", "C", (0.27, 0.0, 0.41))
GEN = A("C3", "C", (0.31, 0.19, 0.13))
# P -3 m 1: a three-fold axis (U22 = U11, U12 = U11 / 2) and a mirror
T3 = A("C1", "C", (1.0 / 3, 2.0 / 3, 0.23))
HM = A("C2", "C", (0.17, 0.34, 0.31))
HGEN = A("C3", "C", (0.11, 0.37, 0.14))
# P m -3 m: 3m on the body diagonal (U11 = U22 = U33, U12 = U13 = U23) and 4mm on an axis
X3M = A("C1", "C", (0.21, 0.21, 0.21))
X4M = A("C2", "C", (0.31, 0.0, 0.0))
CGEN = A("C4", "C", (0.41, 0.23, 0.11))


def build_model(cell, atoms, instructions, **kw):
    return build.build(S.ins(cell, atoms, instructions=instructions, ls=3, **kw))


def u_cif(structure, i):
    sc = structure.scatterers()[i]
    if sc.flags.use_u_iso():
        return (sc.u_iso,)
    u11, u22, u33, u12, u13, u23 = adptbx.u_star_as_u_cif(structure.unit_cell(), sc.u_star)
    return (u11, u22, u33, u23, u13, u12)


def refinement(tmp_path, cell, atoms, instructions, **kw):
    ins = S.ins(cell, atoms, instructions=instructions, ls=3, **kw)
    hkl = S.data(cell, atoms, fvar_values=[float(v) for v in kw.get("fvar", "1.0").split()])
    model = build.build(ins)
    assert not model.unsupported
    raw = reflections.read_hklf4(hkl, model.xray_structure.crystal_symmetry())
    fo, _ = reflections.prepare(raw, model.wavelength)
    r = Refinement(model, fo, may_parallelise=False)
    r.evaluate()
    return r


@pytest.mark.parametrize("cell, atoms, instructions, group", [
    ("pmmm", [MX, MY, GEN], ["EADP C1 C2"], (0, 1)),       # special first, special second
    ("pmmm", [MY, MX, GEN], ["EADP C1 C2"], (0, 1)),       # the order of the file
    ("pmmm", [GEN, MX, MY], ["EADP C3 C1"], (0, 1)),       # general first
    ("p-3m1", [T3, HM, HGEN], ["EADP C1 C2"], (0, 1)),     # the three-fold axis first
    ("pm-3m", [CGEN, X3M, X4M], ["EADP C4 C1"], (0, 1)),
])
def test_the_followers_have_the_first_atoms_u_whatever_their_sites_allow(cell, atoms, instructions, group):
    model = build_model(cell, atoms, instructions)
    assert not model.unsupported
    xs = model.xray_structure
    first, other = group
    assert u_cif(xs, other) == u_cif(xs, first)                 # not averaged over its own site


def test_a_mirror_follower_keeps_a_component_that_its_own_mirror_forbids():
    model = build_model("pmmm", [MX, MY, GEN], ["EADP C1 C2"])
    u = u_cif(model.xray_structure, 1)
    assert abs(u[3]) > 1e-5                                      # U23, zero on the mirror normal to b


@pytest.mark.parametrize("cell, atoms, instructions, parameters", [
    # the numbers of SHELXL 2025/1 for these cases, less the scale factor (the tables of the parameters of the last cycle)
    ("pmmm", [MX, MY, GEN], ["EADP C1 C2"], 17),
    ("pmmm", [MY, MX, GEN], ["EADP C1 C2"], 17),
    ("pmmm", [GEN, MX, MY], ["EADP C3 C1"], 17),
    ("pmmm", [MX, GEN, MY], ["EADP C1 C3"], 15),
    ("p-3m1", [T3, HM, HGEN], ["EADP C1 C2"], 14),
    ("p-3m1", [HM, T3, HGEN], ["EADP C2 C1"], 16),
    ("pm-3m", [X3M, X4M, CGEN], ["EADP C1 C2"], 13),
    ("pm-3m", [X4M, X3M, CGEN], ["EADP C2 C1"], 13),
])
def test_the_number_of_parameters(tmp_path, cell, atoms, instructions, parameters):
    r = refinement(tmp_path, cell, atoms, instructions)
    assert r.reparametrisation.n_independents == parameters


CHAIN_RULE = [
    ("pmmm", [MX, MY, GEN], ["EADP C1 C2"], {}),
    ("pmmm", [GEN, MX, MY], ["EADP C3 C1 C2"], {}),
    ("p-3m1", [T3, HM, HGEN], ["EADP C1 C2"], {}),
    ("p-3m1", [HGEN, T3, HM], ["EADP C3 C1"], {}),
    ("pm-3m", [X3M, X4M, CGEN], ["EADP C1 C2 C4"], {}),
    ("pmmm", [A("C1", "C", MX.xyz, sof="20.5"), A("N9", "N", MX.xyz, sof="-20.5"), GEN],
     ["EXYZ C1 N9", "EADP C1 N9"], {"fvar": "1.0 0.6"}),
]


@pytest.mark.parametrize("cell, atoms, instructions, kw", CHAIN_RULE)
def test_the_derivatives_of_the_shared_parameters_match_finite_differences(tmp_path, cell, atoms,
                                                                           instructions, kw):
    r = refinement(tmp_path, cell, atoms, instructions, **kw)
    r._setup()
    r.reparametrisation.linearise()
    r.reparametrisation.store()
    kernel = native_rows._kernel(r.ls, True)
    n = r.ls.observations.fo_sq.size()
    design = np.zeros((n, kernel.n_rows))
    kernel.rows(0, n, design=design)
    step = 1e-7
    for k in range(r.reparametrisation.n_independents):
        shift = np.zeros(r.reparametrisation.n_independents)
        values = []
        for sign in (1, -2, 1):
            shift[k] = sign * step
            r.reparametrisation.apply_shifts(flex.double(shift))
            r.reparametrisation.linearise()
            r.reparametrisation.store()
            values.append(native_rows._kernel(r.ls, False).rows(0, n)[1].copy())
        numerical = (values[0] - values[1]) / (2 * step)
        assert design[:, k] == pytest.approx(numerical, abs=1e-5 * max(1.0, np.abs(numerical).max()))
    # and the calculated intensities are those of cctbx's direct summation
    calculated = native_rows._kernel(r.ls, False).rows(0, n)[1]
    direct = r.ls.observations.fo_sq.structure_factors_from_scatterers(
        xray_structure=r.model.xray_structure, algorithm="direct").f_calc()
    assert calculated == pytest.approx(np.abs(direct.data().as_numpy_array()) ** 2, rel=1e-5, abs=1e-5)


@pytest.mark.parametrize("cell, atoms, instructions", [
    ("pmmm", [MX, MY, GEN], ["EADP C1 C2"]),
    ("p-3m1", [HGEN, T3, HM], ["EADP C3 C1"]),
    ("pm-3m", [X3M, X4M, CGEN], ["EADP C1 C2 C4"]),
])
def test_the_group_stays_shared_through_the_cycles(tmp_path, cell, atoms, instructions):
    r = refinement(tmp_path, cell, atoms, instructions)
    for _ in range(3):
        r.cycle()                                                # _verify_parameter_relations would stop
    xs = r.stored_structure()
    assert u_cif(xs, 1) == pytest.approx(u_cif(xs, 0), abs=1e-12)


@pytest.mark.parametrize("first, second, u11", [
    # the first atom is on a mirror: its negative principal value is kept, also for the general follower
    (MY, GEN, -0.02),
    # the first atom is general: its U is raised to zero, and the special follower gets that one
    (GEN, MY, -0.00084),
])
def test_the_bounds_of_the_u_are_those_of_the_first_atoms_site(tmp_path, first, second, u11):
    # one cycle whose shifts are scaled to nothing; the numbers are those SHELXL 2025/1 writes (findings)
    negative = (-0.02, 0.03, 0.035, 0.0, 0.002, 0.0) if first is MY else (-0.02, 0.03, 0.035, 0.001, 0.002, 0.003)
    atoms = [A(first.name, "C", first.xyz, u=negative), second, A("C9", "C", (0.12, 0.41, 0.36))]
    (tmp_path / "x.ins").write_text(S.ins("pmmm", atoms, instructions=["EADP %s %s" % (first.name, second.name)],
                                          ls=1, damp="0.7 0.000000001"))
    (tmp_path / "x.hkl").write_text(S.data("pmmm", atoms))
    job.refine_files(tmp_path / "x.ins")
    lines = [line.split() for line in (tmp_path / "x.res").read_text().splitlines()]
    one, two = (next(k for k, w in enumerate(lines) if w and w[0] == name) for name in (first.name, second.name))
    assert lines[one][6:] == lines[two][6:] and lines[one + 1] == lines[two + 1]
    assert float(lines[one][6]) == pytest.approx(u11, abs=1e-5)


def test_an_exyz_group_of_one_site_is_accepted():
    mixed = [A("C1", "C", MX.xyz, sof="10.25"), A("N9", "N", MX.xyz, sof="10.25"), GEN]
    assert not build_model("pmmm", mixed, ["EXYZ C1 N9", "EADP C1 N9"]).unsupported


# EXYZ with atoms written at different positions: the first atom gives the coordinates, and SHELXL works out the sof
# 11 of an atom from where it is written; the occupancy of the model is that sof divided by the share of the site the
# atom is moved to (the sof values are those of SHELXL 2025/1, docs/findings/eadp-special.md)
MM = A("C7", "C", (0.5, 0.5, 0.29))             # P m m m: mm2
INV = A("C8", "C", (0.5, 0.0, 0.0))             # mmm
GEN9 = A("C9", "C", (0.12, 0.41, 0.36))


@pytest.mark.parametrize("cell, first, written, sof, occupancy", [
    ("pmmm", MX.xyz, GEN.xyz, 11.0, 2.0),           # a general atom moved onto a mirror
    ("pmmm", GEN.xyz, MX.xyz, 10.5, 0.5),           # a mirror atom moved to a general position
    ("pmmm", MX.xyz, MY.xyz, 10.5, 1.0),            # one mirror to another
    ("pmmm", MX.xyz, MM.xyz, 10.25, 0.5),
    ("pmmm", MM.xyz, MX.xyz, 10.5, 2.0),
    ("pmmm", MX.xyz, INV.xyz, 10.125, 0.25),
    ("pmmm", MX.xyz, (0.0, 1.21, 0.33), 10.5, 1.0),            # the same position, a lattice translation away
    ("pmmm", MX.xyz, (0.0, 0.2102, 0.3301), 10.5, 1.0),        # the same mirror, a little apart
    ("p-3m1", (1.0 / 3, 2.0 / 3, 0.23), (0.11, 0.37, 0.14), 11.0, 6.0),
])
def test_the_sof_11_of_an_exyz_atom_is_that_of_where_it_is_written(cell, first, written, sof, occupancy):
    other = GEN9 if cell == "pmmm" else HM
    atoms = [A("C1", "C", first, sof="11"), A("N9", "N", written, sof="11"), other]
    model = build_model(cell, atoms, ["EXYZ C1 N9", "EADP C1 N9"])
    assert not model.unsupported
    xs = model.xray_structure
    assert model.ins.atoms[1].sof.written == pytest.approx(sof, abs=1e-6)
    assert xs.scatterers()[1].occupancy == pytest.approx(occupancy, abs=1e-6)
    assert tuple(xs.scatterers()[1].site) == pytest.approx(tuple(xs.scatterers()[0].site))
    # the atoms of this element in the cell: those of where it is written
    z = xs.space_group().order_z()
    assert fcf.atom_contents(model.ins, xs)[model.ins.atoms[1].sfac - 1] == pytest.approx((sof - 10.0) * z)


@pytest.mark.parametrize("written, sof", [(GEN.xyz, 11.0), (MM.xyz, 10.25)])
def test_a_sof_left_out_by_an_exyz_atom_is_the_same_11(tmp_path, written, sof):
    atoms = [A("C1", "C", MX.xyz, sof="11", u=0.03), A("N9", "N", written, sof="", u=0.03), GEN9]
    model = build_model("pmmm", atoms, ["EXYZ C1 N9", "EADP C1 N9"])
    assert not model.unsupported
    assert model.ins.atoms[1].sof.written == pytest.approx(sof, abs=1e-6)
    assert model.xray_structure.scatterers()[1].occupancy == pytest.approx((sof - 10.0) / 0.5, abs=1e-6)


@pytest.mark.parametrize("first, written, flags", [
    (MX.xyz, GEN.xyz, "S . ."),         # no T: the site where the atom is written has no constraint on U
    (MX.xyz, MM.xyz, "S T P"),
])
def test_the_cif_flags_of_an_exyz_atom(tmp_path, first, written, flags):
    atoms = [A("C1", "C", first, sof="11"), A("N9", "N", written, sof="11"), GEN9]
    (tmp_path / "x.ins").write_text(S.ins("pmmm", atoms, instructions=["EXYZ C1 N9", "EADP C1 N9"], ls=1,
                                          extra=("ACTA",)))
    (tmp_path / "x.hkl").write_text(S.data("pmmm", atoms))
    assert job.run(str(tmp_path / "x"), threads=1, stream=io.StringIO()) == 0
    row = next(line.split() for line in (tmp_path / "x.cif").read_text().splitlines() if line.startswith("N9 "))
    assert " ".join(row[10:13]) == flags


def test_coded_u_on_a_special_first_atom_is_still_refused_but_not_on_a_follower():
    coded = A("C1", "C", MX.xyz, codes={"u11": "10.03"})
    model = build_model("pmmm", [coded, GEN], ["EADP C1 C3"])
    assert any("coded anisotropic U on special positions" in e for e in model.unsupported)
    fixed_general = A("C3", "C", GEN.xyz, codes={"u11": "10.03"})
    model = build_model("pmmm", [fixed_general, MX], ["EADP C3 C1"])
    assert not model.unsupported
    assert u_cif(model.xray_structure, 1)[0] == pytest.approx(0.03)


def test_the_res_writes_the_first_atoms_u_for_the_special_follower(tmp_path):
    text = S.ins("pmmm", [MX, MY, GEN], instructions=["EADP C1 C2"], ls=3)
    (tmp_path / "x.ins").write_text(text)
    (tmp_path / "x.hkl").write_text(S.data("pmmm", [MX, MY, GEN]))
    job.refine_files(tmp_path / "x.ins")
    lines = (tmp_path / "x.res").read_text().splitlines()
    first = next(i for i, line in enumerate(lines) if line.startswith("C1 "))
    second = next(i for i, line in enumerate(lines) if line.startswith("C2 "))
    assert lines[first].split()[6:] == lines[second].split()[6:]
    assert lines[first + 1] == lines[second + 1]
    assert lines[second + 1].split()[1] != "0.00000"        # U23 on a mirror that forbids it


# a U with every value fixed on the first atom (general): the special follower keeps it, also where nothing is refined
FIXED_U = (0.03, 0.035, 0.04, 0.004, 0.005, 0.006)          # U11 U22 U33 U23 U13 U12
FIXED_CODES = {k: "%g" % (10 + v) for k, v in zip(("u11", "u22", "u33", "u23", "u13", "u12"), FIXED_U)}


@pytest.mark.parametrize("cycles", [0, 3])
def test_a_special_follower_keeps_a_fixed_u_of_a_general_first_atom(tmp_path, cycles):
    atoms = [A("C3", "C", GEN.xyz, u=FIXED_U, codes=FIXED_CODES), MX, MY]
    r = refinement(tmp_path, "pmmm", atoms, ["EADP C3 C1"])
    r.reparametrisation.linearise()
    r.reparametrisation.store()                 # what a run with L.S. 0 has
    for _ in range(cycles):
        r.cycle()
    assert u_cif(r.model.xray_structure, 1) == pytest.approx(FIXED_U, abs=1e-12)
    assert u_cif(r.stored_structure(), 1) == pytest.approx(FIXED_U, abs=1e-12)


@pytest.mark.parametrize("code, fvar", [("10.05", "1.0"), ("21.0", "1.0 0.04")])
def test_a_coded_isotropic_u_on_a_special_position_is_refined_as_written(tmp_path, code, fvar):
    # alone, and as the first atom of an EADP group (no site has a constraint on an isotropic U)
    atoms = [A("C1", "C", MX.xyz, u=0.04, codes={"u": code}), A("C3", "C", GEN.xyz, u=0.035), MY]
    for instructions in ([], ["EADP C1 C3"]):
        r = refinement(tmp_path, "pmmm", atoms, instructions, fvar=fvar)
        for _ in range(3):
            r.cycle()
        us = [s.u_iso for s in r.stored_structure().scatterers()]
        expected = 0.05 if code == "10.05" else r.free_variables()[2]
        assert us[0] == pytest.approx(expected, abs=1e-12)
        if instructions:
            assert us[1] == pytest.approx(us[0], abs=1e-12)


def test_the_difference_synthesis_of_a_torsion_search_keeps_the_u_of_an_eadp_group():
    model = build_model("pmmm", [GEN, MX, MY], ["EADP C3 C1"])
    xs = model.xray_structure
    kept = torsion._kept(xs, flex.bool([True, True, False]))
    assert len(kept.scatterers()) == 2
    assert u_cif(kept, 1) == u_cif(xs, 0)           # select alone would average C1's U over its mirror
