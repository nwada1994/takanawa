"""The torsion angle of CH3 and OH groups that HFIX makes (HFIX 137, 147; takanawa.torsion,
docs/findings/hfix.md section 6): found from noise-free data, and the H1, H2, H3 labels."""

import math

import pytest
from cctbx import uctbx
from scitbx.matrix import col

import torsion_synth as synth
from takanawa import job
from takanawa.shelx import hgeom, lexer


def run(tmp_path, degrees, parent="C"):
    ins, hkl, expected = synth.case(degrees, parent)
    (tmp_path / "x.ins").write_text(ins)
    (tmp_path / "x.hkl").write_text(hkl)
    job.refine_files(tmp_path / "x.ins", tmp_path / "x.hkl", tmp_path / "x.res")
    cell = uctbx.unit_cell(synth.CELL + (90, 90, 90))
    got = {}
    for r in lexer.lex((tmp_path / "x.res").read_text()):
        if r.kind == lexer.INSTRUCTION and r.keyword == "END":
            break
        if r.kind == lexer.ATOM and r.keyword.startswith("H"):
            got[r.keyword] = col(cell.orthogonalize([float(w) for w in r.words[1:4]]))
    return got, expected


@pytest.mark.parametrize("degrees", [-170.0, -100.0, -45.0, 0.0, 6.0, 9.0, 60.0, 130.0])
def test_a_methyl_group_is_found_at_the_torsion_angle_of_the_data(tmp_path, degrees):
    got, expected = run(tmp_path, degrees)
    assert sorted(got) == sorted(expected) == ["H1A", "H1B", "H1C"]
    for name, site in expected.items():
        # 0.03 A is 1.8 degrees of the torsion angle at 0.96 A from the C-C axis
        assert (got[name] - site).length() < 0.03, (name, degrees)


@pytest.mark.parametrize("degrees", [-170.0, -60.0, 0.0, 100.0])
def test_a_hydroxyl_group_is_found_at_the_torsion_angle_of_the_data(tmp_path, degrees):
    got, expected = run(tmp_path, degrees, "O")
    assert list(got) == ["H1"]
    assert (got["H1"] - expected["H1"]).length() < 0.03


def test_h1_is_the_hydrogen_atom_of_the_window():
    # H1 has a torsion angle in [-112.5, 7.5) degrees of the nearest substituent, H2 is 120
    # degrees before it, H3 120 degrees after it (noise-free data every 15 degrees and
    # 14 methyl groups of deposited structures, docs/findings/hfix.md)
    carbon, bonded, reference = col((0.0, 0.0, 0.0)), col((0.0, 0.0, 1.5)), col((1.4, 0.0, 2.0))

    def hydrogen(degrees):
        t = math.radians(degrees)
        for sign in (1.0, -1.0):
            site = col((math.cos(t), sign * math.sin(t), -0.3))
            if abs(hgeom.wrap(hgeom.dihedral(site, carbon, bonded, reference) - degrees)) < 1e-6:
                return site
        raise AssertionError(degrees)

    for start in range(-180, 180, 5):
        sites = [hydrogen(start + 120 * k) for k in range(3)]
        first, second, third = hgeom.order_rotating_ch3(carbon, bonded, reference, sites)
        angle = hgeom.dihedral(sites[first], carbon, bonded, reference)
        assert -112.5 <= angle < 7.5, (start, angle)
        after = hgeom.dihedral(sites[second], carbon, bonded, reference)
        assert abs(hgeom.wrap(after - angle + 120.0)) < 1e-6
        assert {first, second, third} == {0, 1, 2}


@pytest.mark.parametrize("scale", [1e-100, 1., 1e100])
def test_initial_map_relative_sigma_weights_are_invariant_to_intensity_units(scale):
    import numpy as np
    from takanawa import torsion

    # The two positive cases reproduce the independent SHELXL sigma controls.
    values = np.array([-4., 0., 4., 25845.14]) * scale
    sigmas = np.array([2., 2., 2., 1857.]) * scale
    assert torsion.relative_sigma_weights(values, sigmas) == pytest.approx(
        [0., 0., .5, 1 / (1 + (2 * 1857 / 25845.14) ** 2)])


@pytest.mark.parametrize("group", ["P 1 2/m 1", "C 1 2/m 1"])
def test_initial_map_counts_rotational_stabilizers_once_without_centring(group):
    import numpy as np
    from types import SimpleNamespace
    from cctbx import crystal, miller, xray
    from cctbx.array_family import flex
    from takanawa import torsion

    symmetry = crystal.symmetry((10, 11, 12, 90, 100, 90), group)
    xs = xray.structure(crystal_symmetry=symmetry, scatterers=flex.xray_scatterer([
        xray.scatterer(label="C1", scattering_type="C", site=(.13, .21, .37), u=.03)]))
    xs.scattering_type_registry(table="it1992")
    indices = flex.miller_index([(1, 1, 2), (0, 0, 2), (0, 2, 0)])
    ms = miller.set(symmetry, indices, anomalous_flag=False)
    fc = np.array(ms.structure_factors_from_scatterers(xs, algorithm="direct").f_calc().data())
    intensity = (np.abs(fc) + 1.) ** 2
    obs = miller.array(ms, data=flex.double(intensity), sigmas=flex.double(intensity / 2))
    obs.set_observation_type_xray_intensity()
    h, coefficient = torsion.difference_coefficients(
        SimpleNamespace(xray_structure=xs, free_variables=[1.]), obs, set())
    by_index = {tuple(map(int, index)): value for index, value in zip(h, coefficient)}
    # Count distinct rotations independently; all_ops also includes lattice
    # translations, which must not supply an extra factor for C2/m.
    rotations = {tuple(op.r().as_double()): np.array(op.r().as_double()).reshape(3, 3)
                 for op in symmetry.space_group().all_ops()}
    for index in indices:
        stabilizer = sum(np.array_equal(np.array(index) @ rotation, index)
                         for rotation in rotations.values())
        assert abs(by_index[tuple(index)]) == pytest.approx(.5 * stabilizer)
    assert [abs(by_index[tuple(index)]) for index in indices] == pytest.approx([.5, 1., 1.])


def test_initial_map_omits_hydrogens_outside_the_searched_groups(monkeypatch):
    import numpy as np
    from takanawa import torsion
    from takanawa.shelx import build

    text, _, _ = synth.case(30)
    text = text.replace("SFAC C H", "SFAC C H D").replace("UNIT 4 3", "UNIT 4 4 1").replace(
        "HKLF 4", "H8 2 .1 .1 .1 11 .05\nD9 3 .8 .8 .8 11 .05\nHKLF 4")
    model = build.build(text)
    omitted = []

    def coefficients(model, observations, atoms_out):
        omitted.extend(model.xray_structure.scatterers()[i].label for i in atoms_out)
        return np.empty((0, 3)), np.empty(0, dtype=complex)

    monkeypatch.setattr(torsion, "difference_coefficients", coefficients)
    torsion.place(model, None)
    assert set(omitted) == {"H1A", "H1B", "H1C", "H8", "D9"}


@pytest.mark.parametrize("part", [1, 2])
def test_a_methyl_group_in_part_n_is_named_from_the_substituent_of_its_part(tmp_path, part):
    """AFIX 137 (no coordinates) in PART n on C1 bonded to C2, whose nearest substituent C3 is in the other PART: H1 is the hydrogen
    atom of the window about the torsion angle from C4, the nearest substituent of PART 0 and of the PART of the group (C4 and C3 are
    120 degrees apart: the names are shifted by one place when the nearest of every PART is taken).  docs/findings/cif-inputs.md, 2.1.4."""
    ins, hkl, expected = synth.case(-45.0)
    other = 3 - part
    lines = []
    for line in ins.split("\n"):
        if line.startswith("HFIX"):
            continue
        if line.startswith("C3 "):
            line = "PART %d\n%s\nPART 0" % (other, line.replace("11.0 0.04", "%s 0.04" % ("21.0" if other == 1 else "-21.0")))
        elif line.startswith("C4 "):
            line = "PART %d\n%s\nPART 0" % (part, line.replace("11.0 0.04", "%s 0.04" % ("21.0" if part == 1 else "-21.0")))
        elif line.startswith("C1 "):
            line = "%s\nPART %d\nAFIX 137\n%s\nAFIX 0\nPART 0" % (line, part, "\n".join(
                "H1%s 2 0 0 0 %s -1.5" % (c, "21.0" if part == 1 else "-21.0") for c in "ABC"))
        elif line.startswith("FVAR"):
            line = "FVAR 1.0 0.5"
        lines.append(line)
    (tmp_path / "x.ins").write_text("\n".join(lines))
    (tmp_path / "x.hkl").write_text(hkl)
    job.refine_files(tmp_path / "x.ins", tmp_path / "x.hkl", tmp_path / "x.res")
    cell = uctbx.unit_cell(synth.CELL + (90, 90, 90))
    got = {}
    for r in lexer.lex((tmp_path / "x.res").read_text()):
        if r.kind == lexer.INSTRUCTION and r.keyword == "END":
            break
        if r.kind == lexer.ATOM and r.keyword[:2] in ("C1", "C2", "C4", "H1"):
            got[r.keyword] = col(cell.orthogonalize([float(w) for w in r.words[1:4]]))
    angles = {name: hgeom.dihedral(got[name], got["C1"], got["C2"], got["C4"]) for name in ("H1A", "H1B", "H1C")}
    assert hgeom.H1_FROM <= angles["H1A"] < hgeom.H1_FROM + 120.0, angles
    assert abs(hgeom.wrap(angles["H1B"] - angles["H1A"] + 120.0)) < 3.0 and abs(hgeom.wrap(angles["H1C"] - angles["H1A"] - 120.0)) < 3.0, angles
