"""The restraint lines that shelxl takes without a word, and the ones it stops at, on small synthetic inputs
(docs/findings/restraint-names.md): the same number of restraints and the same parameters, or both stop."""
import re
import sys
from pathlib import Path

import pytest

from takanawa.dev import listing_format_check as lfc, shelxl

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT/'scripts/dev'))
import probe_dfix_weights as probe

pytestmark = [pytest.mark.shelxl,
              pytest.mark.skipif(shelxl.find() is None, reason='shelxl not installed')]

# six carbon atoms: C1-C2-C3-C4 a chain with C5 on C3, C6 alone
PLAIN = probe.micro()


def residues():
    """C1 C2 C3 in residue 1 and again (the other atoms, under the same names) in residue 2, class LIG."""
    text = PLAIN.replace('C1 1 ', 'RESI 1 LIG\nC1 1 ', 1).replace('C4 1 ', 'RESI 2 LIG\nC1 1 ', 1)
    return text.replace('C5 1 ', 'C2 1 ', 1).replace('C6 1 ', 'C3 1 ', 1).replace('HKLF 4', 'RESI 0\nHKLF 4')


def centre():
    """C2 C3 C4 C5 in residue 1 of the class LIG: C3 has three neighbours."""
    return PLAIN.replace('C2 1 ', 'RESI 1 LIG\nC2 1 ', 1).replace('C6 1 ', 'RESI 0\nC6 1 ', 1)


def heads():
    """C1 C2 C3 in residue 0, C4 C5 C6 in residue 1 and a residue 2 of one H atom; O is in SFAC with no atom."""
    text = PLAIN.replace('SFAC C\nDISP C 0 0 0\nUNIT 12',
                         'SFAC C H O\nDISP C 0 0 0\nDISP H 0 0 0\nDISP O 0 0 0\nUNIT 12 2 2')
    text = text.replace('C4 1 ', 'RESI 1 LIG\nC4 1 ', 1)
    return text.replace('HKLF 4', 'RESI 2 WAT\nH1 2 .6 .6 .6 11 .05\nRESI 0\nHKLF 4')


def hydrogens():
    """PLAIN with an H atom after C4 and one after C5."""
    text = PLAIN.replace('SFAC C\nDISP C 0 0 0\nUNIT 12', 'SFAC C H\nDISP C 0 0 0\nDISP H 0 0 0\nUNIT 12 4')
    text = text.replace('C5 1 ', 'H1 2 .400 .275 .140 11 .05\nC5 1 ', 1)
    return text.replace('C6 1 ', 'H2 2 .304 .367 .156 11 .06\nC6 1 ', 1)


def special():
    """C7 on a centre of symmetry, with two C atoms and two H atoms near it."""
    text = PLAIN.replace('SFAC C\nDISP C 0 0 0\nUNIT 12', 'SFAC C H\nDISP C 0 0 0\nDISP H 0 0 0\nUNIT 12 4')
    atoms = ('C7 1 .5 .5 .5 10.5 .025 .035 =\n .045 .002 .003 -.001\n'
             'C8 1 .607142857 .5 .5 11 .028 .037 =\n .043 .003 .002 0\n'
             'C9 1 .66 .58 .51 11 .031 .039 =\n .041 .004 .001 .001\n'
             'H1 2 .65 .44 .5 11 .05\nH2 2 .44 .54 .5 11 .06\n')
    return text[:text.index('C1 1 ')] + atoms + 'HKLF 4\nEND\n'


TEXTS = {'plain': PLAIN, 'residues': residues(), 'centre': centre(), 'heads': heads(), 'hydrogens': hydrogens(),
         'special': special()}

SAME_RESULT = [
    ('residues', ['SADI_LIG C1 C2 C2 C9']), ('residues', ['SADI_LIG C9 C2 C2 C3']),
    ('residues', ['DFIX_LIG 1.5 C1 C2 C2 C9']), ('residues', ['DFIX_0 1.5 C1_1 C2_1']),
    ('centre', ['CHIV_LIG C9 C3']),
    ('plain', ['CHIV']), ('plain', ['SADI C1 C2 C2 C3 C2 C1']), ('plain', ['DFIX 1.5 C1 C2 C2 C1']),
    ('plain', ['DELU .01 .02 C1 C2 C3', 'DELU .005 .02 C2 C3 C4']),
    ('plain', ['DELU .005 .02 C2 C3 C4', 'DELU .01 .02 C1 C2 C3']),
    ('plain', ['SADI .02 C1 C2 C2 C3', 'SADI .04 C1 C2 C2 C3']),         # (two sigmas: counted twice)
    # SIMU restrains the H atoms that it names, but not one at the end of a range
    ('hydrogens', ['SIMU C4 H1']), ('hydrogens', ['SIMU $C $H']), ('hydrogens', ['SIMU C1 > H2']),
    ('hydrogens', ['SIMU H1 > C5']), ('hydrogens', ['SIMU C4 > H1']),
    ('special', ['SIMU C7 C8 C9 H1 H2']), ('special', ['SIMU $H $C']),
    ('plain', ['FLAT C1 C2 C3']), ('plain', ['SIMU C1']),
    ('heads', ['ISOR_9']), ('heads', ['ISOR_2']), ('heads', ['ISOR_0']), ('heads', ['ISOR_1']),
    ('heads', ['ISOR_1 $C']), ('heads', ['ISOR_1 $O']), ('heads', ['ISOR $C_1']), ('heads', ['ISOR $O C2']),
    ('heads', ['ISOR_LIG $C C4']), ('heads', ['SIMU_0']),
    # a residue number on a name of a line with a class or * is not used (there is no residue 5, 7 or 9)
    ('residues', ['DFIX_LIG 1.5 C1_1 C2']), ('residues', ['DFIX_LIG 1.5 C1_1 C2_1']), ('residues', ['ISOR_LIG C1_1']),
    ('residues', ['SADI_LIG C1_5 C2']), ('residues', ['DANG_LIG 2.4 C1_2 C3_0']),
    ('residues', ['DELU_LIG C1_1 C2 C3_2']), ('residues', ['RIGU_LIG C1_0 C2 C3']),
    ('residues', ['SIMU_LIG C1_2 C2 C3_0']), ('residues', ['ISOR_* C1_0 > C3_9']),
    ('centre', ['CHIV_LIG C3_7']), ('centre', ['FLAT_LIG C2_7 C3 C4_0 C5']),
    ('residues', ['EADP_LIG C1_2 C2']), ('residues', ['BIND_LIG C1_7 C3_0', 'DELU_LIG']),
    ('residues', ['EADP_LIG C1_1 C1_2']),                   # (no residue has two of the atoms: nothing is constrained)
    ('residues', ['FREE_LIG C1_2 C2', 'DELU_LIG']),
    # it is used on a line with a number suffix or none, and by SAME
    ('residues', ['DFIX 1.5 C1_1 C2_2']), ('residues', ['DFIX_1 1.5 C1_2 C2']), ('residues', ['SAME_LIG C1_2 C2 C3']),
]

BOTH_STOP = [
    ('plain', 'DFIX 1.5', 'WRONG NUMBER OF ATOM NAMES'),
    ('plain', 'SADI C1 C1', 'DUPLICATE ATOMS C1 IN SADI INSTRUCTION'),
    ('plain', 'DANG 2.4 C2 C2', 'DUPLICATE ATOMS C2 IN DFIX INSTRUCTION'),
    ('plain', 'DFIX_0 1.5 C1 C2', 'No match for'),
    ('plain', 'SIMU C1 XX', 'No match for'), ('plain', 'SADI C1 C2 XX C3', 'No match for'),
    ('plain', 'DFIX 1.5 C1 C2 XX', 'WRONG NUMBER OF ATOM NAMES'),
    ('residues', 'SADI_LIG C1 C1', 'DUPLICATE ATOMS C1_1 IN SADI INSTRUCTION'),
    ('residues', 'DFIX_LIG 1.5 C1_1 C1_2', 'DUPLICATE ATOMS C1_1 IN DFIX INSTRUCTION'),   # (the numbers are not used)
    ('residues', 'SADI_LIG C1 C2 C9', 'BAD SADI_LIG'),
    ('residues', 'DFIX_LIG 1.5 C1 C2 C9', 'WRONG NUMBER OF ATOM NAMES'),
    ('plain', 'CHIV $C', '$C NOT ALLOWED HERE'), ('centre', 'CHIV_LIG $C', '$C NOT ALLOWED HERE'),
    ('plain', 'CHIV $N', 'UNKNOWN ELEMENT N IN CHIV INSTRUCTION'),
    ('residues', 'DFIX_1 1.5 C1_5 C2', 'No match for C1_5'), ('residues', 'SAME_LIG C1_7 C2 C3', 'No match for C1_7'),
]


@pytest.fixture(scope='module')
def hkl():
    return {name: probe.data(text, dmin=1.) for name, text in TEXTS.items()}


def number_of_restraints(listing):
    found = re.findall(r'Restrained GooF =\s*\S+ for\s+(\d+) restraints', listing)
    return int(found[0]) if found else None


def parameters(res):
    """The free variables and the numbers of the atom lines of a .res."""
    body = res[res.index('\nFVAR'):res.index('\nHKLF')]
    return [float(word) for word in body.split() if re.fullmatch(r'-?\d+(\.\d+)?', word)]


@pytest.mark.parametrize('name, lines', SAME_RESULT, ids=[' | '.join(lines) for _, lines in SAME_RESULT])
def test_the_result_is_that_of_shelxl(name, lines, hkl, tmp_path):
    text = shelxl.edited(TEXTS[name], ls_cycles=10, add=['MORE 3'] + lines)
    out = lfc.run_both(text, hkl[name], tmp_path, 't')
    assert number_of_restraints(out['takanawa'][1]) == number_of_restraints(out['shelxl'][1]) is not None
    theirs, ours = (parameters((tmp_path/program/'t.res').read_text(encoding='latin-1'))
                    for program in ('shelxl', 'takanawa'))
    assert ours == pytest.approx(theirs, abs=5e-5)


@pytest.mark.parametrize('name, line, message', BOTH_STOP, ids=[line for _, line, _ in BOTH_STOP])
def test_both_stop(name, line, message, hkl, tmp_path):
    text = shelxl.edited(TEXTS[name], add=[line])
    out = lfc.run_both(text, hkl[name], tmp_path, 't', shelxl_may_stop=True)
    for program in ('shelxl', 'takanawa'):
        stops = [row for row in out[program][0].splitlines() if row.startswith(' **') and message in row]
        assert stops, (program, out[program][0][-800:])


def test_rtab_of_a_class_takes_no_written_number(hkl, tmp_path):
    text = shelxl.edited(TEXTS['residues'], ls_cycles=10, add=['RTAB_LIG DIST C1_2 C2_9'])
    out = lfc.run_both(text, hkl['residues'], tmp_path, 't')
    theirs, ours = (re.findall(r'(?m)^\s+(\d+\.\d+) \(\s*[\d.]+\)\s+(C1\S*) - (C2\S*)', out[program][1])
                    for program in ('shelxl', 'takanawa'))
    assert [row[1:] for row in theirs] == [row[1:] for row in ours] == [('C1_1', 'C2_1'), ('C1_2', 'C2_2')]
    assert [float(row[0]) for row in ours] == pytest.approx([float(row[0]) for row in theirs], abs=2e-4)
