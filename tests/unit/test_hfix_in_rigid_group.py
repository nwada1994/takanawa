"""HFIX on atoms in the middle of a rigid ring: the ring goes on after the hydrogen atoms (shelxl: the same number of parameters as the
ring without them; tests/shelxl/test_afix_rings_owner.py, afix_9_hfix_in_the_middle and afix_6_hfix_in_the_middle)."""
import math

import pytest

from takanawa.shelx import insfile

HEADER = 'TITL ring\nCELL 0.71073 15 15 15 90 90 90\nZERR 2 0 0 0 0 0 0\nLATT 1\nSFAC C H\nUNIT 12 6\nFVAR 1\n'


def read(afix, names='C3 C5', tail=''):
    atoms = ['C%d 1 %.6f %.6f 0.4 11 0.05' % (i + 1, .4 + .0602 * math.cos(2 * math.pi * i / 6), .4 + .0602 * math.sin(2 * math.pi * i / 6))
             for i in range(6)]
    return insfile.read(HEADER + 'HFIX 43 ' + names + '\nAFIX ' + afix + '\n' + '\n'.join(atoms) + '\nAFIX 0\n' + tail + 'HKLF 4\nEND\n')


@pytest.mark.parametrize('afix', ['9 1.41', '6', '66', '69 1.41'])
def test_the_ring_atoms_after_a_hydrogen_atom_stay_in_the_group(afix):
    ins = read(afix)
    (group,) = [g for g in ins.afix_groups if g.n in (6, 9)]
    assert [ins.atoms[i].name for i in group.atoms] == ['C1', 'C2', 'C3', 'C4', 'C5', 'C6']
    # the hydrogen atoms are in groups of their own (AFIX 43), after C3 and C5
    assert [ins.atoms[i].name for g in ins.afix_groups if g.mn == 43 for i in g.atoms] == ['H3', 'H5']


def test_the_last_atom_of_the_ring_with_hfix_ends_the_group_at_afix_0():
    ins = read('9 1.41', names='C6', tail='C7 1 .5 .5 .4 11 .05\n')
    assert [a.afix for a in ins.atoms if a.name == 'C7'] == [0]


def test_hfix_on_the_last_ring_atom_does_not_hide_a_missing_afix_0():
    """shelxl stops on C7 (MISSING AFIX 0 ... BEFORE ATOM C7) with or without HFIX on C6; the AFIX 0 that HFIX writes after its hydrogen
    atoms is not a line of the input."""
    atoms = ['C%d 1 %.6f %.6f 0.4 11 0.05' % (i + 1, .4 + .0602 * math.cos(2 * math.pi * i / 6), .4 + .0602 * math.sin(2 * math.pi * i / 6))
             for i in range(6)]
    tail = '\nC7 1 .5 .5 .4 11 .05\nHKLF 4\nEND\n'
    with pytest.raises(insfile.ShelxError, match='MISSING AFIX 0 .OR OTHER AFIX. BEFORE ATOM C7'):
        insfile.read(HEADER + 'HFIX 43 C2 C3 C4 C5 C6\nAFIX 66\n' + '\n'.join(atoms) + tail)
    assert insfile.read(HEADER + 'HFIX 43 C2 C3 C4 C5 C6\nAFIX 66\n' + '\n'.join(atoms) + '\nAFIX 0' + tail)
    # a ring that is not complete, or with the AFIX 0 written, is read as before
    assert insfile.read(HEADER + 'HFIX 43 C2 C3\nAFIX 66\n' + '\n'.join(atoms) + '\nAFIX 0' + tail)
