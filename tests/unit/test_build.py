import io
from pathlib import Path

import iotbx.shelx
import pytest
import smtbx.refinement.constraints as constraints
import smtbx.utils

from takanawa.shelx import build as shelx_build
from takanawa.shelx import build_iotbx, insfile
from takanawa.shelx.constraints import rigid_pivoted_rotatable_group_with_symmetry

# A made-up P2(1) structure: Co-O(water) with AFIX 7 hydrogens, a free water
# as an AFIX 6 rigid group, and four O atoms alternating on fv2 / 1-fv2.
RES = """\
TITL test in P2(1)
CELL 0.75 10.0 11.0 12.0 90 100 90
ZERR 2 0.001 0.001 0.001 0 0.01 0
LATT -1
SYMM -X,0.5+Y,-Z
SFAC C H Co O
DISP $Co 0.35 1.08 0
DISP $O 0.013 0.007 0
DISP C 0.004 0.002 0
DISP H -0 0 0
UNIT 2 4 2 8
TEMP -173
WGHT 0.05 1.2
FVAR 1.0 0.7
CO1 3 0.2 0.3 0.4 11.0 0.02
O1 4 0.2 0.3 0.575 11.0 0.03
AFIX 7
H1A 2 0.25 0.35 0.62 11.0 -1.5
H1B 2 0.15 0.25 0.62 11.0 -1.5
AFIX 6
O2 4 0.6 0.6 0.6 11.0 0.04
H2A 2 0.66 0.62 0.64 11.0 -1.5
H2B 2 0.55 0.65 0.64 11.0 -1.5
AFIX 0
RESI DOD 3
O3 4 0.8 0.1 0.1 21.0 0.05
O4 4 0.8 0.3 0.1 -21.0 0.05
O5 4 0.8 0.5 0.1 21.0 0.05
O6 4 0.8 0.7 0.1 -21.0 0.05
HKLF 4
END
"""


def occupancies_after_store(xs, constraint_list):
    connectivity = smtbx.utils.connectivity_table(xs)
    reparametrisation = constraints.reparametrisation(
        xs, constraint_list, connectivity, temperature=20)
    reparametrisation.linearise()
    reparametrisation.store()
    return {sc.label: round(sc.occupancy, 6) for sc in xs.scatterers()
            if sc.label.startswith("O") and sc.label not in ("O1", "O2")}


def test_iotbx_occupancy_chain_swaps_occupancies():
    """Documents the iotbx/smtbx bug (docs/findings/occupancy-chain.md)."""
    builder = iotbx.shelx.parse_smtbx_refinement_model(
        file=io.StringIO(RES))
    occ = occupancies_after_store(builder.structure, builder.constraints)
    assert occ["O3"] == 0.7 and occ["O4"] == 0.3
    assert occ["O5"] == 0.3  # should be fv2 = 0.7: comes out as 1 - fv2


def test_free_variable_occupancies():
    model = shelx_build.build(RES)
    occ = occupancies_after_store(model.xray_structure, model.constraints)
    assert occ == {"O3": 0.7, "O4": 0.3, "O5": 0.7, "O6": 0.3}
    link = model.free_variable_links[2]
    assert model.xray_structure.scatterers()[link.scatterer].label == "O3"
    assert link.value_from(0.7) == pytest.approx(0.7)


def test_afix_groups():
    model = shelx_build.build(RES)
    labels = [sc.label for sc in model.xray_structure.scatterers()]
    kinds = {g.mn: (g.kind, labels[g.pivot], [labels[i] for i in g.atoms])
             for g in model.afix_groups}
    assert kinds[7] == ("rotating", "O1", ["H1A", "H1B"])
    assert kinds[6] == ("rigid", "O2", ["O2", "H2A", "H2B"])
    rotating = [c for c in model.constraints
                if isinstance(c, rigid_pivoted_rotatable_group_with_symmetry)]
    assert len(rotating) == 1
    assert labels[rotating[0].pivot_neighbour] == "CO1"


def test_disp_resi_temperature_weighting():
    model = shelx_build.build(RES)
    assert model.disp["Co"] == (0.35, 1.08)
    assert model.disp["C"] == (0.004, 0.002)
    assert model.temperature == -173
    assert (model.weighting["a"], model.weighting["b"]) == (0.05, 1.2)
    assert model.cif_labels[-1] == "O6_3"
    assert model.xray_structure.scattering_type_registry().last_table() == "it1992"


def ideal_sites(model):
    xs = model.xray_structure.deep_copy_scatterers()
    connectivity = smtbx.utils.connectivity_table(
        xs, conformer_indices=model.conformer_indices)
    r = constraints.reparametrisation(xs, model.constraints, connectivity,
                                      temperature=model.temperature)
    r.linearise()
    r.store()
    return {sc.label: sc.site for sc in xs.scatterers()}


# P1, 10 A cube: C1-C2-C3 bent in the xy plane, CH2 on C2 (H above and below)
CHAIN = """\
TITL chain
CELL 0.71073 10 10 10 90 90 90
ZERR 1 0.001 0.001 0.001 0 0 0
LATT -1
SFAC C H
UNIT 3 2
TEMP 20
FVAR 1.0
C1 1 0.300 0.300 0.300 11 0.02
C2 1 0.454 0.300 0.300 11 0.02
AFIX 23
H2A 2 0.49 0.33 HZA 11 -1.2
H2B 2 0.49 0.33 HZB 11 -1.2
AFIX 0
C3 1 0.505 0.445 0.300 11 0.02
HKLF 4
END
"""


@pytest.mark.parametrize("above", ["H2A", "H2B"])
def test_the_order_of_a_ch2_does_not_depend_on_the_input(above):
    # SHELXL gives the two hydrogen atoms of an AFIX 23 group its own order whatever order
    # the input has them in (docs/findings/hfix.md): H2A is on the side of
    # (X - C) x (Y - C), X the nearer and Y the farther of the two bonded atoms
    text = CHAIN.replace("HZA", "0.39" if above == "H2A" else "0.21")
    text = text.replace("HZB", "0.21" if above == "H2A" else "0.39")
    sites = ideal_sites(shelx_build.build(text))
    reference = ideal_sites(shelx_build.build(
        CHAIN.replace("HZA", "0.39").replace("HZB", "0.21")))
    for label in ("H2A", "H2B"):
        assert sites[label] == pytest.approx(reference[label], abs=1e-9)
    # C3 (1.5371 A from C2) is nearer than C1 (1.54): H2A is on the side of
    # (C3 - C2) x (C1 - C2), which points to +z
    assert sites["H2B"][2] < 0.3 < sites["H2A"][2]


def test_default_sof_on_a_special_position():
    text = ("TITL p-1\nCELL 0.71073 10 10 10 90 90 90\nZERR 1 0 0 0 0 0 0\n"
            "LATT 1\nSFAC C\nUNIT 3\nFVAR 1.0\nC1 1 0 0 0\n"
            "C2 1 0.3 0.3 0.3 11 0.02\nHKLF 4\nEND\n")
    model = shelx_build.build(text)
    c1 = model.xray_structure.scatterers()[0]
    assert c1.occupancy == 1.0 and c1.weight_without_occupancy() == 0.5


def test_disp_label_case_and_afix_d_zero():
    text = RES.replace("DISP $Co 0.35 1.08 0", "DISP $CO 0.35 1.08 0")
    assert shelx_build.build(text).disp["Co"] == (0.35, 1.08)
    text = CHAIN.replace("AFIX 23", "AFIX 43 0").replace("HZA", "0.39").replace(
        "H2B 2 0.49 0.33 HZB 11 -1.2\n", "")
    sites = ideal_sites(shelx_build.build(text))
    uc = shelx_build.build(text).xray_structure.unit_cell()
    assert uc.distance(sites["H2A"], sites["C2"]) == pytest.approx(0.93, abs=1e-6)


def test_riding_atom_on_rigid_group_atom():
    text = CHAIN.replace("C1 1 0.300", "AFIX 6\nC1 1 0.300").replace(
        "AFIX 23", "AFIX 3").replace("H2A 2 0.49 0.33 HZA 11 -1.2\n", "").replace(
        "H2B 2 0.49 0.33 HZB 11 -1.2\n", "H2 2 0.49 0.33 0.39 11 -1.2\n")
    model = shelx_build.build(text)
    labels = [sc.label for sc in model.xray_structure.scatterers()]
    rigid, riding = model.afix_groups
    assert [labels[i] for i in rigid.atoms] == ["C1", "C2"]
    assert labels[riding.pivot] == "C2"


def test_restraint_uses_explicit_residue_suffix():
    text = RES.replace("O3 4 0.8 0.1 0.1 21.0 0.05",
                       "O3 4 0.8 0.1 0.1 21.0 0.05\nDFIX_3 1.9 O3 O4")
    model = shelx_build.build(text)
    labels = [sc.label for sc in model.xray_structure.scatterers()]
    native = model.distance_restraints
    assert [tuple(labels[ref.index] for ref in p.atoms) for p in native] == [("O3", "O4")]
    assert not any("not found" in n for n in model.notes)


def test_same_model_as_iotbx_path():
    old, new = build_iotbx.build(RES), shelx_build.build(RES)
    rows = lambda m: [(sc.label, tuple(sc.site), sc.occupancy, sc.u_iso,
                       tuple(sc.u_star), sc.flags.bits) for sc in m.xray_structure.scatterers()]
    assert rows(new) == rows(old)
    assert describe_constraints(new) == describe_constraints(old)


def describe_constraints(model):
    def plain(v):
        if isinstance(v, (tuple, list)):
            return tuple(plain(x) for x in v)
        if isinstance(v, (int, float, str, bool)) or v is None:
            return v
        return str(v)
    def attributes(c):
        if hasattr(c, "__dict__"):
            return vars(c)
        return {k: getattr(c, k) for k in type(c).__slots__}
    return [(type(c).__name__, tuple(sorted((k, plain(v))
                                            for k, v in attributes(c).items())))
            for c in model.constraints]


def test_negative_part_near_special_position_stays_general():
    # P2(1): no special positions; P2 (0, y, 0) is on the 2-fold axis
    text = RES.replace("SYMM -X,0.5+Y,-Z", "SYMM -X,Y,-Z").replace(
        "O3 4 0.8 0.1 0.1 21.0 0.05", "PART -1\nO3 4 0.004 0.25 0.002 11.0 0.05\nPART 0")
    model = shelx_build.build(text)
    atom = next(a for a in model.ins.atoms if a.name == "O3")
    xs = model.xray_structure
    assert not xs.site_symmetry_table().is_special_position(atom.index)
    assert xs.scatterers()[atom.index].site == pytest.approx((0.004, 0.25, 0.002))
    assert not any("negative PART" in u for u in model.unsupported)


def test_partly_fixed_coordinates_of_a_negative_part_atom_near_special_position_are_unsupported():
    # step 22b (a general position near the 2-fold axis) and step 22c (some coordinates fixed)
    # were each compared with shelxl alone, not together (D-13).  P 2/m: not a polar group
    text = _near_negative_case().replace('LATT -1', 'LATT 1').replace(
        'C1 1 .009 .2 0 11 .03', 'C1 1 10.009 .2 0 11 .03')
    unsupported = shelx_build.build(text).unsupported
    assert any('partly fixed coordinates x' in u and 'negative PART' in u and 'C1' in u
               for u in unsupported), unsupported
    # each of the two alone, and the negative PART atom far from the axis, are not refused by it
    only_negative = text.replace('10.009', '.009')
    assert not any('partly fixed' in u for u in shelx_build.build(only_negative).unsupported)
    far = text.replace('C1 1 10.009 .2 0', 'C1 1 10.1 .2 .1')
    assert not any('partly fixed' in u for u in shelx_build.build(far).unsupported)
    positive = text.replace('PART -1', 'PART 1')
    assert not any('negative PART' in u for u in shelx_build.build(positive).unsupported)


_MIRROR = ('TITL mirror\nCELL .71073 14 15 16 90 90 90\nZERR 4 .001 .001 .001 0 0 0\n'
           'LATT 1\nSYMM X,-Y,Z\nSFAC C\nUNIT 2\nFVAR 1 .7\n'
           'C1 1 .14 %s .125 %s .03\nHKLF 4\nEND\n')


def _fixed_mirror_y(value, sof='10.5'):
    return shelx_build.build(_MIRROR % (value, sof))


@pytest.mark.parametrize('value,accepted', [
    ('10.000000', True), ('10.000001', True), ('9.999999', True), ('10.0000024', True),
    ('10.0000026', False), ('10.000003', False), ('9.999997', False), ('10.005', False),
])
def test_fixed_coordinate_on_special_position_is_accepted_near_the_site_symmetry_value(
        value, accepted):
    """A fixed coordinate (10 + p) that SHELXL wrote back 1e-6 away is accepted if it is within
    2.5e-6 of the cell edge of the value the site symmetry gives; the refinement holds the
    symmetry value.  Further away is an error (it is not the site symmetry's)."""
    model = _fixed_mirror_y(value)
    conflicts = [u for u in model.unsupported if 'conflicts with site symmetry' in u]
    assert bool(conflicts) != accepted, model.unsupported
    if accepted:
        assert model.xray_structure.scatterers()[0].site[1] == 0.0
        assert not model.unsupported


def test_fixed_coordinate_tolerance_is_the_one_of_the_comparison():
    """The comparison with SHELXL (scripts/dev/probe_partly_fixed_compare.py) allows the same
    2.5e-6 in the fixed coordinates of a result (spec §2): the constant is shared."""
    assert insfile.FIXED_COORDINATE_TOLERANCE == 2.5e-6
    source = (Path(__file__).resolve().parents[2]
              / 'scripts/dev/probe_partly_fixed_compare.py').read_text()
    assert 'FIXED_COORDINATE_TOLERANCE' in source and '2.5e-6' not in source


@pytest.mark.parametrize('sof,rejected', [
    ('10.5', False), ('11', False), ('20.5', True), ('0.5', True), ('-20.5', True),
])
def test_partly_fixed_special_position_atom_with_a_refined_occupancy_is_unsupported(
        sof, rejected):
    """On a special position only a fixed occupancy was compared (10.5), not a free variable
    without a PART (20.5) or a refined one."""
    messages = _fixed_mirror_y('10.0', sof).unsupported
    assert any('other constraints' in m and 'C1' in m for m in messages) == rejected, messages


def test_negative_part_exactly_on_special_position_is_unsupported():
    text = RES.replace("SYMM -X,0.5+Y,-Z", "SYMM -X,Y,-Z").replace(
        "O3 4 0.8 0.1 0.1 21.0 0.05", "PART -1\nO3 4 0 0.25 0 21.0 0.05\nPART 0")
    model = shelx_build.build(text)
    assert any("negative PART" in u and "O3" in u for u in model.unsupported)


def test_restraint_on_a_missing_atom_is_an_input_error():
    text = RES.replace("FVAR 1.0 0.7\n", "FVAR 1.0 0.7\nDFIX 1.5 O1 XX9\n")
    with pytest.raises(insfile.ShelxError, match="No match for XX9 in DFIX"):
        shelx_build.build(text)


def test_a_symm_line_may_end_with_a_comma():
    # some programs write SYMM -X,0.5+Y,-Z, and shelxl reads it
    plain = shelx_build.build(RES)
    text = RES.replace("SYMM -X,0.5+Y,-Z", "SYMM -X, 0.5+Y, -Z,")
    model = shelx_build.build(text)
    assert (model.xray_structure.space_group().order_p()
            == plain.xray_structure.space_group().order_p() == 2)


def test_anisotropic_negative_part_near_special_position_is_unsupported():
    text = RES.replace("SYMM -X,0.5+Y,-Z", "SYMM -X,Y,-Z").replace(
        "O3 4 0.8 0.1 0.1 21.0 0.05",
        "PART -1\nO3 4 0.004 0.25 0.002 21.0 0.05 0.04 =\n 0.03 0.001 0.002 0.003\nPART 0")
    model = shelx_build.build(text)
    assert any("anisotropic negative PART" in u and "O3" in u for u in model.unsupported)


@pytest.mark.parametrize('symm,cell,site,element', [
    ('-Y,X,Z', '10 10 10 90 90 90', '.005 .003 .25', '4'),
    ('-Y,X-Y,Z', '10 10 10 90 90 120', '.005 .003 .25', '3'),
])
def test_negative_part_near_unverified_rotation_is_unsupported(symm, cell, site, element):
    text = (f'TITL rotation\nCELL .71073 {cell}\nZERR 1 0 0 0 0 0 0\n'
            f'LATT -1\nSYMM {symm}\nSFAC C\nUNIT 1\nFVAR 1\n'
            f'PART -1\nC1 1 {site} 11 .03\nHKLF 4\nEND\n')
    model = shelx_build.build(text)
    assert any('C1' in message and f'symmetry {element}' in message
               for message in model.unsupported)


def test_negative_part_near_twofold_unverified_riding_is_unsupported():
    import sys
    from pathlib import Path
    sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'scripts' / 'dev'))
    import probe_negative_part_riding
    text, _ = probe_negative_part_riding.case()
    text = text.replace('HFIX 23', 'HFIX 43')
    model = shelx_build.build(text)
    assert any('AFIX 43' in message and 'C2' in message for message in model.unsupported)


def test_negative_part_near_twofold_shared_occupancy_is_unsupported():
    text = RES.replace('SYMM -X,0.5+Y,-Z', 'SYMM -X,Y,-Z').replace(
        'O3 4 0.8 0.1 0.1 21.0 0.05',
        'PART -1\nO3 4 0.004 0.25 0.002 21.0 0.05\nPART 0')
    model = shelx_build.build(text)
    assert any('refined occupancy' in message and 'O3' in message
               for message in model.unsupported)


def test_multiple_negative_part_atoms_near_special_are_unsupported():
    text = ('TITL p-1\nCELL .71073 10 10 10 90 90 90\n'
            'ZERR 1 0 0 0 0 0 0\nLATT 1\nSFAC C\nUNIT 2\nFVAR 1\n'
            'PART -1\nC1 1 .009 0 0 11 .03\n'
            'C2 1 .491 .5 .5 11 .03\nHKLF 4\nEND\n')
    model = shelx_build.build(text)
    assert any('multiple negative PART' in message and 'C1' in message
               for message in model.unsupported)


def test_negative_part_near_special_default_sof_and_roundtrip():
    from takanawa.shelx import write_res
    text = ("TITL p-1\nCELL 0.71073 10 10 10 90 90 90\n"
            "ZERR 1 0 0 0 0 0 0\nLATT 1\nSFAC C\nUNIT 3\nFVAR 1.0\n"
            "PART -1\nC1 1 .009 0 0\nPART 0\n"
            "C2 1 .3 .3 .3 11 .02\nHKLF 4\nEND\n")
    model = shelx_build.build(text)
    scatterer = model.xray_structure.scatterers()[0]
    assert scatterer.occupancy == 1.0
    assert scatterer.weight_without_occupancy() == 1.0
    assert not model.xray_structure.site_symmetry_table().is_special_position(0)
    written = write_res.write(model.ins, model.xray_structure, model.free_variables)
    new = shelx_build.build(written)
    assert new.xray_structure.scatterers()[0].site == pytest.approx((.009, 0, 0))
    assert new.xray_structure.scatterers()[0].occupancy == 1.0


def _near_negative_case():
    return ("TITL near\nCELL .71073 10 10 10 90 90 90\n"
            "ZERR 1 0 0 0 0 0 0\nLATT -1\nSYMM -X,Y,-Z\n"
            "SFAC C\nUNIT 4\nFVAR 1 .5 .5\n"
            "PART -1\nC1 1 .009 .2 0 11 .03\nPART 0\n"
            "C2 1 .2 .2 .2 11 .03\nC3 1 .3 .2 .2 11 .03\n"
            "C4 1 .3 .3 .2 11 .03\nHKLF 4\nEND\n")


@pytest.mark.parametrize('sof,extra,rejected', [
    # refined: a free occupancy, a free variable, a free variable with SUMP
    ('21', '', True), ('0.5', '', True), ('21', 'SUMP 1 .01 1 2 1 3\n', True),
    # fixed 0 < sof <= 1 (step R-1: 0.1 to 1 compared with SHELXL, findings/negative-part.md)
    ('10.5', '', False), ('10.4', '', False), ('11', '', False), ('10.2', '', False),
    ('10.1', '', False), ('10.75', '', False), ('10.999', '', False),
    # fixed outside it: above 1, zero (also as -11 and -10.5, which SHELXL has no meaning for)
    ('11.5', '', True), ('10', '', True), ('-11', '', True), ('-10.5', '', True),
])
def test_negative_near_occupancy(sof, extra, rejected):
    text = _near_negative_case().replace('C1 1 .009 .2 0 11 .03',
                                         f'C1 1 .009 .2 0 {sof} .03')
    text = text.replace('PART -1', extra + 'PART -1')
    messages = shelx_build.build(text).unsupported
    assert any('occupancy' in m and 'C1' in m for m in messages) == rejected


def test_negative_near_occupancy_error_names_the_atom_the_value_and_the_range():
    text = _near_negative_case().replace('C1 1 .009 .2 0 11 .03', 'C1 1 .009 .2 0 11.5 .03')
    messages = [m for m in shelx_build.build(text).unsupported if 'occupancy' in m]
    assert len(messages) == 1
    assert 'C1' in messages[0] and '1.5' in messages[0] and '0 < sof <= 1' in messages[0]
    assert 'symmetry 2' in messages[0]


@pytest.mark.parametrize('instruction,marker,rejected', [
    ('SADI C1 C2 C3 C4', 'sadi_restraints', True),
    ('DANG 1.5 C1 C2', 'distance_restraints', True),
    ('SIMU C1 C2', 'similar_adp_restraints', True),
    ('EQIV $1 -X,Y,-Z\nDFIX 1.5 C1 C2_$1', 'distance_restraints', True),
    ('DFIX 1.5 C1 C2', 'distance_restraints', False),
    ('DFIX 21.5 C1 C2', 'distance_restraints', True),
    ('DFIX -1.5 C1 C2', 'distance_restraints', True),
    ('EADP C1 C2', 'EADP/EXYZ', True),
    ('EXYZ C1 C2', 'EADP/EXYZ', True),
])
def test_negative_near_restraints_and_constraints(instruction, marker, rejected):
    text = _near_negative_case().replace('PART -1', instruction + '\nPART -1')
    if instruction.startswith('SIMU'):
        text = text.replace('C2 1 .2 .2 .2', 'C2 1 .1 .2 .02')
    messages = shelx_build.build(text).unsupported
    assert any(marker in m and 'C1' in m for m in messages) == rejected


def _near_case(element):
    """The near-negative-PART input with the atom C1 0.09 A from a two-fold axis, a mirror plane
    or an inversion centre (the near symmetry 2, m, -1), and C2 1.1 A from it."""
    text = _near_negative_case()
    if element == '2':
        text = text.replace('C2 1 .2 .2 .2 11 .03', 'C2 1 .1 .2 .02 11 .03')
    elif element == 'm':
        text = text.replace('SYMM -X,Y,-Z', 'SYMM X,-Y,Z').replace(
            'C1 1 .009 .2 0 11 .03', 'C1 1 .2 .009 .2 11 .03').replace(
            'C2 1 .2 .2 .2 11 .03', 'C2 1 .2 .12 .2 11 .03')
    elif element == '-1':
        text = text.replace('LATT -1\nSYMM -X,Y,-Z\n', 'LATT 1\n').replace(
            'C1 1 .009 .2 0 11 .03', 'C1 1 .009 .003 .002 11 .03').replace(
            'C2 1 .2 .2 .2 11 .03', 'C2 1 .1 .003 .002 11 .03')
    return text


@pytest.mark.parametrize('element', ['2', 'm', '-1'])
@pytest.mark.parametrize('instruction,marker,rejected', [
    ('DFIX 1.5 C1 C2', 'distance_restraints', False),
    ('DFIX 1.5 .02 C2 C1', 'distance_restraints', False),
    ('DFIX 21.5 C1 C2', 'distance_restraints', True),
    ('DFIX -1.5 C1 C2', 'distance_restraints', True),
    ('DANG 1.5 C1 C2', 'distance_restraints', True),
    ('SADI C1 C2 C3 C4', 'sadi_restraints', True),
    ('SIMU C1 C2', 'similar_adp_restraints', True),
    ('EQIV $1 {op}\nDFIX 1.5 C1 C2_$1', 'distance_restraints', True),
    ('EADP C1 C2', 'EADP/EXYZ', True),
    ('EXYZ C1 C2', 'EADP/EXYZ', True),
])
def test_negative_part_atom_near_a_two_fold_mirror_or_inversion_centre_takes_only_the_fixed_dfix(
        element, instruction, marker, rejected):
    """Only a DFIX with a fixed positive target that names no image is accepted, and it is accepted
    near a two-fold axis, a mirror and an inversion centre alike (compared with SHELXL near all
    three, docs/findings/differential-stage34-fixes.md); every other restraint stays an error."""
    operation = {'2': '-X,Y,-Z', 'm': 'X,-Y,Z', '-1': '-X,-Y,-Z'}[element]
    text = _near_case(element).replace('PART -1', instruction.format(op=operation) + '\nPART -1')
    messages = shelx_build.build(text).unsupported
    assert any(marker in m and 'C1' in m and 'symmetry %s' % element in m
               for m in messages) == rejected, messages


def test_near_case_atoms_are_near_the_named_symmetry():
    for element in ('2', 'm', '-1'):
        model = shelx_build.build(_near_case(element).replace('PART -1', 'DFIX 1.5 C1 C2\nPART -1'))
        assert model.unsupported == [], (element, model.unsupported)


@pytest.mark.parametrize('replacement,marker', [
    ('C1 1 20.018 .2 0 11 .03', 'coded coordinates or U'),
    ('C1 1 .009 .2 0 11 21', 'coded coordinates or U'),
    ('C1 1 .009 .2 0 11 -1.2', 'riding U'),
])
def test_negative_near_coded_and_riding_u(replacement, marker):
    text = _near_negative_case().replace('C1 1 .009 .2 0 11 .03', replacement)
    # A riding U needs a previous pivot.
    if '-1.2' in replacement:
        text = text.replace('PART -1\nC1', 'C5 1 .2 .4 .4 11 .03\nPART -1\nC1')
    assert any(marker in m and 'C1' in m for m in shelx_build.build(text).unsupported)


def test_negative_near_composite_symmetry():
    text = _near_negative_case().replace('LATT -1', 'LATT 1').replace(
        'C1 1 .009 .2 0', 'C1 1 .009 .001 0')
    assert any('C1' in m and 'symmetry 2/m' in m for m in shelx_build.build(text).unsupported)


def test_negative_near_unrelated_afix66_pivot():
    text = _near_negative_case().replace('C2 1 .2 .2 .2 11 .03',
        'AFIX 66\nC2 1 .2 .2 .2 11 .03').replace(
        'C4 1 .3 .3 .2 11 .03',
        'C4 1 .3 .3 .2 11 .03\nC5 1 .2 .4 .2 11 .03\n'
        'C6 1 .1 .3 .2 11 .03\nC7 1 .1 .2 .2 11 .03\nAFIX 0')
    assert not any('AFIX 66' in m and 'C1' in m for m in shelx_build.build(text).unsupported)


@pytest.mark.parametrize('kind', ['mirror', 'centre'])
def test_negative_near_mirror_or_centre_afix23(kind, monkeypatch):
    import sys
    from pathlib import Path
    sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'scripts' / 'dev'))
    import probe_negative_part_riding
    text, _ = probe_negative_part_riding.case()
    if kind == 'mirror':
        text = text.replace('LATT 1', 'LATT -1').replace('SYMM -X,Y,-Z', 'SYMM X,-Y,Z')
    else:
        text = text.replace('SYMM -X,Y,-Z\n', '')
    lines = text.splitlines()
    for i, line in enumerate(lines):
        fields = line.split()
        if len(fields) == 7 and fields[0] in {f'C{n}' for n in range(1, 8)}:
            fields[3] = str(float(fields[3]) + .1113264)
            lines[i] = ' '.join(fields)
    text = '\n'.join(lines) + '\n'
    monkeypatch.setattr(shelx_build, '_conflicting_constraints', lambda model: [])
    monkeypatch.setattr(shelx_build.hydrogens, 'check_riding_groups', lambda model: None)
    monkeypatch.setattr(shelx_build.hydrogens, 'idealise_riding_hydrogens', lambda model, heavy: None)
    assert any('AFIX 23' in m and 'C2' in m for m in shelx_build.build(text).unsupported)


def test_anisotropic_negative_part_image_distance_above_point_four():
    text = _near_negative_case().replace('C1 1 .009 .2 0 11 .03',
        'C1 1 .021 .2 0 11 .03 .03 .03 0 0 0')
    assert any('anisotropic negative PART' in m and 'C1' in m
               for m in shelx_build.build(text).unsupported)


@pytest.mark.parametrize('sof', ['10.5', '21'])
def test_negative_far_occupancy_is_supported(sof):
    text = _near_negative_case().replace('C1 1 .009 .2 0 11 .03',
                                         f'C1 1 .1 .2 .1 {sof} .03')
    assert not any('occupancy' in m and 'C1' in m
                   for m in shelx_build.build(text).unsupported)


def test_negative_far_anisotropic_is_supported():
    text = _near_negative_case().replace('C1 1 .009 .2 0 11 .03',
        'C1 1 .03 .2 0 11 .03 .03 .03 0 0 0')
    assert not any('anisotropic negative PART' in m and 'C1' in m
                   for m in shelx_build.build(text).unsupported)


@pytest.mark.parametrize('part_sof,value,rejected', [
    ('10.5', .5, False), ('10.2', .2, False), ('10.75', .75, False), ('11.5', 1.5, True),
])
def test_negative_near_part_occupancy(part_sof, value, rejected):
    text = _near_negative_case().replace('PART -1\nC1 1 .009 .2 0 11 .03',
                                         'PART -1 %s\nC1 1 .009 .2 0 11 .03' % part_sof)
    model = shelx_build.build(text)
    assert model.xray_structure.scatterers()[0].occupancy == pytest.approx(value)
    assert any('occupancy' in m and 'C1' in m for m in model.unsupported) == rejected


@pytest.mark.parametrize('hydrogen_near', [False, True], ids=['parent', 'hydrogen'])
@pytest.mark.parametrize('sof', ['10.2', '10.75'])
def test_negative_near_twofold_riding_takes_a_fixed_occupancy(hydrogen_near, sof):
    """AFIX 23 with the parent or its hydrogen atom near the axis and a fixed occupancy other than 0.5
    on the PART line (the parent and the hydrogen atoms have it): accepted (compared with SHELXL in
    tests/shelxl/test_negative_part.py).  With the parent near the axis another AFIX stays an error."""
    import sys
    from pathlib import Path
    sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'scripts' / 'dev'))
    import probe_negative_part_riding
    text, _ = probe_negative_part_riding.case(hydrogen_near=hydrogen_near)
    text = text.replace('PART -1\n', 'PART -1 %s\n' % sof)
    assert shelx_build.build(text).unsupported == []
    if not hydrogen_near:
        # (with the hydrogen atom near the axis another AFIX puts the hydrogen atoms elsewhere)
        other = shelx_build.build(text.replace('HFIX 23', 'HFIX 43')).unsupported
        assert any('AFIX 43' in m and 'C2' in m for m in other), other
