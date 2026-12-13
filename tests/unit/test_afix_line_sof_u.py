"""The sof and U on an AFIX 66 line (`AFIX 66 0 21 0.07`) and the atoms of the ring written with sof 11 and U 0.06.

shelxl (tests/shelxl/test_afix_rings_owner.py, the .res of L.S. 0): with AFIX 43 and AFIX 65 lines in the input, the AFIX 66 line
holds for the atoms up to the first AFIX line, as for any AFIX; with HFIX, whose AFIX 65 is not a line of the input, it holds for
the whole ring.  Without hydrogen atoms it holds for the whole ring.  With both in one ring, the last AFIX line of the input holds on
after the hydrogen atoms of HFIX (the same file).
"""
import math

import pytest

from takanawa.shelx import insfile

HEADER = 'TITL ring\nCELL 0.71073 15 15 15 90 90 90\nZERR 2 0 0 0 0 0 0\nLATT 1\nSFAC C H\nUNIT 12 6\nFVAR 1 0.6\n'


def ring_atoms(explicit_hydrogen):
    lines = []
    for i in range(6):
        t = 2 * math.pi * i / 6
        lines.append('C%d 1 %.6f %.6f 0.4 11 0.06' % (i + 1, .4 + .0602 * math.cos(t), .4 + .0602 * math.sin(t)))
        if explicit_hydrogen and 0 < i:
            lines += ['AFIX 43', 'H%d 2 0 0 0 11 -1.2' % (i + 1), 'AFIX 65' if i < 5 else 'AFIX 0']
    return lines


def read(explicit_hydrogen=False, hfix=False, line='AFIX 66 0 21 0.07'):
    text = HEADER + ('HFIX 43 C2 C3 C4 C5 C6\n' if hfix else '') + line + '\n' + '\n'.join(ring_atoms(explicit_hydrogen))
    return insfile.read(text + '\nAFIX 0\nHKLF 4\nEND\n')


def sof_and_u(ins):
    return {a.name: (a.sof.written, a.u[0].written) for a in ins.atoms if a.element == 'C'}


def test_the_ring_without_hydrogen_atoms_has_the_sof_and_u_of_the_line():
    assert set(sof_and_u(read()).values()) == {(21.0, 0.07)}


def test_the_atoms_after_an_afix_line_of_the_input_have_their_own():
    values = sof_and_u(read(explicit_hydrogen=True))
    assert values['C1'] == values['C2'] == (21.0, 0.07)
    assert {values[n] for n in ('C3', 'C4', 'C5', 'C6')} == {(11.0, 0.06)}


def test_the_atoms_after_the_afix_line_that_hfix_makes_have_those_of_the_ring():
    ins = read(hfix=True)
    assert set(sof_and_u(ins).values()) == {(21.0, 0.07)}
    # the hydrogen atoms of HFIX take the sof of their atom
    assert {a.sof.written for a in ins.atoms if a.element == 'H'} == {21.0}


@pytest.mark.parametrize('line,expected', [('AFIX 66 0 21', (21.0, 0.06)), ('AFIX 66 0 11 0.07', (11.0, 0.07)),
                                           ('AFIX 66', (11.0, 0.06))])
def test_only_what_the_line_has_is_taken(line, expected):
    assert set(sof_and_u(read(hfix=True, line=line)).values()) == {expected}


@pytest.mark.parametrize('line,after', [('AFIX 65', (11.0, 0.06)), ('AFIX 65 0 11 0.04', (11.0, 0.04)), ('AFIX 65 0 10.5', (10.5, 0.06))])
def test_an_afix_65_line_of_the_input_holds_after_the_hydrogen_atoms_of_hfix(line, after):
    atoms = ring_atoms(False)
    atoms[2:2] = ['AFIX 43', 'H2 2 0 0 0 11 -1.2', line]
    ins = insfile.read(HEADER + 'HFIX 43 C4\nAFIX 66 0 21 0.07\n' + '\n'.join(atoms) + '\nAFIX 0\nHKLF 4\nEND\n')
    values = sof_and_u(ins)
    assert values['C1'] == values['C2'] == (21.0, 0.07)
    assert {values[n] for n in ('C3', 'C4', 'C5', 'C6')} == {after}
