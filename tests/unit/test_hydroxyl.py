"""The torsion angle of an OH group that HFIX 83 makes: where the best hydrogen bond is
(docs/findings/hfix.md section 7).  The environments are made up (tests/oh_synth.py); the same
ones are compared with shelxl in tests/shelxl/test_hydroxyl_compare.py."""

import pytest

import oh_synth
from takanawa import job


def torsion(tmp_path, environment, **kwargs):
    (tmp_path / "x.ins").write_text(environment.ins(**kwargs))
    (tmp_path / "x.hkl").write_text(oh_synth.random_hkl())
    job.refine_files(tmp_path / "x.ins", tmp_path / "x.hkl", tmp_path / "x.res")
    return environment.torsion_of((tmp_path / "x.res").read_text())


def same(a, b):
    return abs((a - b + 180.0) % 360.0 - 180.0) < 0.5


@pytest.mark.parametrize("wanted", [60.0, 180.0, -60.0])
def test_the_hydrogen_atom_goes_to_the_staggered_position_with_the_acceptor(tmp_path, wanted):
    environment = oh_synth.tetrahedral()
    environment.add("O", environment.acceptor_on_bond(wanted, 1.9))
    assert same(torsion(tmp_path, environment), wanted)


@pytest.mark.parametrize("wanted", [0.0, 180.0])
def test_an_atom_with_two_other_bonds_has_the_hydrogen_atom_in_its_plane(tmp_path, wanted):
    environment = oh_synth.planar()
    environment.add("N", environment.acceptor_on_bond(wanted, 2.0))
    assert same(torsion(tmp_path, environment), wanted)


def test_the_planar_hydrogen_atom_is_in_the_plane_of_the_nearest_carbon_atom(tmp_path):
    # C2 is pyramidal by 10 degrees: the torsion angle is 0 or 180 to the carbon atom, 10
    # degrees off to the carbonyl oxygen atom, which is nearer
    environment = oh_synth.carbonyl()
    environment.add("O", environment.acceptor_on_bond(180.0, 2.0))
    assert abs(abs(torsion(tmp_path, environment)) - 180.0) < 1e-3


def test_the_nearer_acceptor_wins(tmp_path):
    environment = oh_synth.tetrahedral()
    environment.add("O", environment.acceptor_on_bond(60.0, 2.1))
    environment.add("O", environment.acceptor_on_bond(180.0, 1.9))
    assert same(torsion(tmp_path, environment), 180.0)


def test_a_bent_bond_loses_to_a_straight_one_that_is_a_little_longer(tmp_path):
    # 2.0 A at 150 degrees against 2.3 A at 180 degrees
    environment = oh_synth.tetrahedral()
    environment.add("O", environment.acceptor_bent(60.0, 2.0, 30.0))
    environment.add("O", environment.acceptor_on_bond(180.0, 2.3))
    assert same(torsion(tmp_path, environment), 180.0)


@pytest.mark.parametrize("element,attracts", [("N", True), ("O", True), ("F", True), ("Cl", True),
                                              ("S", False), ("C", False), ("Br", False)])
def test_only_nitrogen_oxygen_fluorine_and_chlorine_atoms_accept(tmp_path, element, attracts):
    environment = oh_synth.tetrahedral()
    environment.add(element, environment.acceptor_on_bond(180.0, 2.0))
    assert same(torsion(tmp_path, environment), 180.0) == attracts


@pytest.mark.parametrize("distance,attracts", [(4.0, True), (4.3, False)])
def test_the_reach_of_a_straight_bond(tmp_path, distance, attracts):
    environment = oh_synth.tetrahedral()
    environment.add("O", environment.acceptor_on_bond(60.0, distance))
    assert same(torsion(tmp_path, environment), 60.0) == attracts


@pytest.mark.parametrize("given", [100.0, -60.0, 180.0])
def test_a_given_torsion_angle_is_kept(tmp_path, given):
    # AFIX 83 with the hydrogen atom at coordinates: shelxl idealises the O-H bond and keeps
    # the torsion angle, even one that is not staggered
    environment = oh_synth.tetrahedral()
    environment.add("O", environment.acceptor_on_bond(60.0, 1.9))
    assert same(torsion(tmp_path, environment, afix=(83, given)), given)
