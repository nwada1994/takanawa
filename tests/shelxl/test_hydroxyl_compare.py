"""The torsion angle of the hydrogen atom of HFIX 83 (OH, SH) against shelxl: made-up
environments (tests/oh_synth.py) and the OH groups of the deposited structures of tests/data/cod
(docs/findings/hfix.md section 7).  The hydrogen atoms agree to 0.002 A.  Not covered: the
choice when no acceptor is near enough, which shelxl makes by a rule that takanawa does not
reproduce (in some environments it is the same, in others not).

The place of the hydrogen atom of an AFIX 83 with no coordinates is not an acceptance criterion
(spec §2, D-46: it is not compared with shelxl and the rule for the acceptors is not developed
further).  These tests keep takanawa's rule from changing by accident; a failure here is a
changed rule, not a departure from the spec.  A hydrogen atom with coordinates that keeps its
torsion angle is a riding position like any other (spec §2) and is a criterion.
"""

import pytest

import hinputs
import oh_synth
import test_torsion_compare as t
from takanawa.dev import shelxl
from test_hfix import groups
from test_stop_read import run_both

pytestmark = [
    pytest.mark.shelxl,
    pytest.mark.skipif(shelxl.find() is None, reason="shelxl not installed"),
]

TOLERANCE = 0.002
ENVIRONMENTS = {"tetrahedral": oh_synth.tetrahedral, "planar": oh_synth.planar,
                "carbonyl": oh_synth.carbonyl, "one": oh_synth.one_substituent}


def distance_between_hydrogen_atoms(tmp_path, environment, **kwargs):
    r = run_both(tmp_path, environment.ins(**kwargs), oh_synth.random_hkl())
    assert r["shelxl"]["res"], r["shelxl"]["stars"]
    return (environment.hydrogen_of(r["shelxl"]["res"])
            - environment.hydrogen_of(r["takanawa"]["res"])).length()


@pytest.mark.parametrize("name,wanted", [("tetrahedral", 60.0), ("tetrahedral", 180.0),
                                         ("tetrahedral", -60.0), ("planar", 0.0),
                                         ("planar", 180.0), ("carbonyl", 180.0),
                                         ("one", 60.0), ("one", -60.0)])
def test_one_acceptor_on_a_staggered_or_planar_position(tmp_path, name, wanted):
    environment = ENVIRONMENTS[name]()
    environment.add("O", environment.acceptor_on_bond(wanted, 1.9))
    assert distance_between_hydrogen_atoms(tmp_path, environment) < TOLERANCE


@pytest.mark.parametrize("first,second", [(2.1, 1.9), (1.9, 2.1), (3.0, 2.6), (2.6, 3.0)])
def test_two_acceptors(tmp_path, first, second):
    environment = oh_synth.tetrahedral()
    environment.add("O", environment.acceptor_on_bond(60.0, first))
    environment.add("N", environment.acceptor_on_bond(180.0, second))
    assert distance_between_hydrogen_atoms(tmp_path, environment) < TOLERANCE


@pytest.mark.parametrize("bend", [0.0, 10.0, 20.0, 30.0])
def test_a_bent_bond_against_a_straight_one(tmp_path, bend):
    # the straight bond is 2.3 A, the bent one 2.0 A: they change places at about 17 degrees
    environment = oh_synth.tetrahedral()
    environment.add("O", environment.acceptor_bent(60.0, 2.0, bend))
    environment.add("O", environment.acceptor_on_bond(180.0, 2.3))
    assert distance_between_hydrogen_atoms(tmp_path, environment) < TOLERANCE


@pytest.mark.parametrize("element", ["N", "O", "F", "Cl", "S", "C", "Br", "P"])
def test_the_elements_that_accept(tmp_path, element):
    environment = oh_synth.tetrahedral()
    environment.add(element, environment.acceptor_on_bond(180.0, 2.0))
    assert distance_between_hydrogen_atoms(tmp_path, environment) < TOLERANCE


@pytest.mark.parametrize("distance", [3.8, 4.0, 4.05, 4.2, 4.6])
def test_the_reach_of_a_straight_bond(tmp_path, distance):
    environment = oh_synth.tetrahedral()
    environment.add("O", environment.acceptor_on_bond(60.0, distance))
    assert distance_between_hydrogen_atoms(tmp_path, environment) < TOLERANCE


@pytest.mark.parametrize("given", [100.0, -60.0, 180.0, 20.0])
def test_a_hydrogen_atom_with_coordinates_keeps_its_torsion_angle(tmp_path, given):
    environment = oh_synth.tetrahedral()
    environment.add("O", environment.acceptor_on_bond(60.0, 1.9))
    assert distance_between_hydrogen_atoms(tmp_path, environment, afix=(83, given)) < TOLERANCE


@pytest.mark.parametrize("name", sorted(ENVIRONMENTS))
@pytest.mark.parametrize("seed", range(12))
def test_random_acceptors(tmp_path, name, seed):
    environment = ENVIRONMENTS[name]()
    for k, site in enumerate(oh_synth.random_acceptors(environment, 1000 * seed + 7, 1 + seed % 4)):
        environment.add(("O", "N", "O", "F")[k % 4], site)
    assert distance_between_hydrogen_atoms(tmp_path, environment) < TOLERANCE


@pytest.mark.parametrize("cod", ["2244034", "2243994"])
def test_the_oh_groups_of_a_cod_structure(tmp_path, cod):
    ins, hkl, _ = hinputs.stripped(cod)
    ins = ins.replace("HFIX 147 ", "HFIX 83 ")
    r = run_both(tmp_path, ins, hkl)
    cell = hinputs.cell_of(ins)
    a, b = t.sites(r["shelxl"]["res"], cell), t.sites(r["takanawa"]["res"], cell)
    assert sorted(a) == sorted(b)
    oh = [atom[0] for line, atoms in groups(r["shelxl"]["res"]) if line.split()[1] == "83"
          for atom in atoms]
    assert oh
    for name in oh:
        assert (a[name] - b[name]).length() < TOLERANCE, name
