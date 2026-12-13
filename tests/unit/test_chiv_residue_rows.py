"""CHIV with a class or `*` over residues, and with PART: the volumes that are made, independent of SHELXL
(tests/shelxl/test_chiv_residues.py compares them with SHELXL)."""
import sys
from pathlib import Path

import pytest

from takanawa.shelx import insfile
from test_distance_restraints import refinement

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'shelxl'))
from residue_synth import Builder, chiral_centre, placed, rotation


def volumes(r):
    ins = r.model.ins
    return [[ins.atoms[ref.index].label for ref in c.atoms] for c in r.model.chiv_restraints]


def residue_input(restraints, six=False):
    b = Builder('chiv', shake=.05)
    for number, angle, site in ((30, .7, (3, 3, 3)), (10, 1.9, (9, 3, 4)), (40, 2.8, (3, 9, 5)), (20, 4.0, (9, 9, 6))):
        b.raw('RESI %d CHI' % number).atoms(placed(chiral_centre(six=six), rotation((1, 2, 3), angle), site))
    return b.text(restraints)


def test_class_makes_the_volumes_in_the_order_of_the_file():
    r = refinement(text=residue_input(['CHIV_CHI 2.5 C1']))
    assert [v[0] for v in volumes(r)] == ['C1_30', 'C1_10', 'C1_40', 'C1_20']
    assert volumes(r)[1] == ['C1_10', 'C2_10', 'C3_10', 'C4_10']


def test_the_names_are_taken_in_turn_for_every_residue():
    r = refinement(text=residue_input(['CHIV_* 2.5 C1 C2'], six=True))
    assert [v[0] for v in volumes(r)] == ['C1_30', 'C1_10', 'C1_40', 'C1_20', 'C2_30', 'C2_10', 'C2_40', 'C2_20']


def test_a_centre_in_part_0_with_a_partner_in_each_of_two_parts_has_two_volumes():
    a = placed(chiral_centre(), rotation((1, 2, 3), .7), (6, 6, 6))
    b = placed(chiral_centre(('X', 'Y', 'Z', 'C4')), rotation((1, 2, 3), .7), (6.1, 6.1, 6.2))
    text = Builder('chiv', shake=.05).atoms(a[:3]).raw('PART 1').atoms(a[3:]).raw('PART 2').atoms(b[3:]).raw('PART 0').text(['CHIV 2.5 C1'])
    r = refinement(text=text)
    assert len(volumes(r)) == 2
    assert sorted(ref.part for c in r.model.chiv_restraints for ref in c.atoms[1:] if ref.part) == [1, 2]


def test_a_part_elsewhere_does_not_stop_a_centre_in_part_0():
    a = placed(chiral_centre(), rotation((1, 2, 3), .7), (3, 3, 3))
    b = placed(chiral_centre(('C11', 'C12', 'C13', 'C14')), rotation((1, 2, 3), 1.1), (9, 9, 9))
    text = Builder('chiv', shake=.05).atoms(a).raw('PART 1').atoms(b).raw('PART 0').text(['CHIV 2.5 C1'])
    assert len(volumes(refinement(text=text))) == 1


def test_negative_part_in_a_general_position_is_the_same():
    a = placed(chiral_centre(), rotation((1, 2, 3), .7), (6, 6, 6))
    plus = Builder('chiv', shake=.05).raw('PART 1').atoms(a).raw('PART 0').text(['CHIV 2.5 C1'])
    minus = Builder('chiv', shake=.05).raw('PART -1').atoms(a).raw('PART 0').text(['CHIV 2.5 C1'])
    assert volumes(refinement(text=plus)) == volumes(refinement(text=minus))
