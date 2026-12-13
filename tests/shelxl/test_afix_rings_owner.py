"""AFIX 66, 69, 56 and 59 rings in the forms of a crystalline-sponge refinement, refined with shelxl and with takanawa.

The guests are those of test_residue_restraints.py (toluene or a cyclopentadienyl ring with a substituent, ring hydrogen atoms
as AFIX 43 groups between the ring atoms, AFIX 65 or 55 after each, two components in PART 1 and 2 with sof 21 and -21), with the
ring as a rigid group.  The converged parameters agree, up to differences that only a rigid ring has (docs/findings/owner-reports.md):
a ring alone up to 0.0003 A in the coordinates; two rings 2 A apart up to 0.0008 A; two rings that overlap (less than 1 A apart)
up to 0.0012 A (TOLERANCES below, with the sizes of the others).

Slow (a few minutes) and only where shelxl is installed:  env/bin/python -m pytest -m slow tests/shelxl/test_afix_rings_owner.py
"""
import sys
from pathlib import Path

import pytest
from takanawa.dev import compare, shelxl

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[1] / 'scripts/dev'))
import probe_restraints_survey as survey
import residue_synth
from residue_synth import CELL, disordered_guests

pytestmark = [pytest.mark.shelxl, pytest.mark.slow,
              pytest.mark.skipif(shelxl.find() is None, reason='shelxl not installed')]

ADP = ['SIMU_TOL', 'RIGU_TOL', 'DELU_TOL', 'ISOR_TOL']
RESTRAINTS = ['SAME_TOL .02 C1 > C6', 'SADI_TOL 0.02 C1 C2 C2 C3', 'DFIX_TOL 1.41 0.02 C1 C2 C3 C4', 'DANG_TOL 2.42 0.04 C1 C3',
              'FLAT_TOL C1 C2 C3 C4 C5 C6', *ADP]
CASES = {
    # name: (layout, separation, restraints, keywords of disordered_guests)
    'ring_alone': ('single', 2.0, [], dict(rigid=66)),
    'ring_alone_with_methyl': ('single', 2.0, [], dict(rigid=66, methyl=True)),
    'ring_alone_starts_in_the_middle': ('single', 2.0, [], dict(rigid=66, ring_start=3)),
    'ring_alone_n9_with_d': ('single', 2.0, [], dict(rigid=69, ring_line='1.41')),
    'cyclopentadienyl_56': ('single', 2.0, [], dict(rigid=56, five=True)),
    'cyclopentadienyl_59': ('single', 2.0, [], dict(rigid=59, five=True)),
    # d, sof and U on the AFIX 66 line, the ring atoms written with sof 11 and U 0.06 (the line is what counts): with AFIX 43 and
    # AFIX 65 lines in the input it holds up to the first of them, with HFIX (whose AFIX 65 is not a line of the input) and
    # without hydrogen atoms for the whole ring
    'sof_and_u_on_the_afix_line': ('single', 2.0, [], dict(rigid=66, ring_line='0 21 0.07', anisotropic=False, ring_sof='11')),
    'sof_and_u_on_the_afix_line_with_hfix': ('single', 2.0, ['HFIX 43 C2 C3 C4 C5 C6'],
                                             dict(rigid=66, ring_line='0 21 0.07', anisotropic=False, ring_sof='11', hydrogen=False)),
    'sof_and_u_on_the_afix_line_without_hydrogen': ('single', 2.0, [], dict(rigid=66, ring_line='0 21 0.07', anisotropic=False,
                                                                           ring_sof='11', hydrogen=False)),
    'sof_on_the_afix_line': ('single', 2.0, ['HFIX 43 C2 C3 C4 C5 C6'], dict(rigid=66, ring_line='0 21', anisotropic=False,
                                                                           ring_sof='11', hydrogen=False)),
    'u_on_the_afix_line': ('single', 2.0, ['HFIX 43 C2 C3 C4 C5 C6'], dict(rigid=66, ring_line='0 11 0.07', anisotropic=False,
                                                                         ring_sof='11', hydrogen=False)),
    'hfix_43_in_the_ring': ('single', 2.0, ['HFIX 43 C2 C3 C4 C5 C6'], dict(rigid=66, hydrogen=False)),
    # the rigid groups AFIX 9 and 6 (m = 0: no fitting) that takanawa writes into a .res for AFIX 69, 59 and 66 of the input
    'afix_9_ring_alone': ('single', 2.0, [], dict(rigid=9, ring_line='1.41')),
    'afix_6_ring_alone_hfix': ('single', 2.0, ['HFIX 43 C3 C5'], dict(rigid=6, hydrogen=False)),
    'afix_9_with_eadp': ('two_residues', 2.0, ['EADP_TOL C2 C3 C4 C5 C6'] + ADP, dict(rigid=9, ring_line='1.41')),
    'afix_6_with_eadp': ('two_residues', 2.0, ['EADP_TOL C2 C3 C4 C5 C6'] + ADP, dict(rigid=6)),
    'afix_9_hfix_in_the_middle': ('two_residues', 2.0, ['HFIX_TOL 43 C3 C5'] + ADP, dict(rigid=9, ring_line='1.41', hydrogen=False)),
    'afix_6_hfix_in_the_middle': ('two_residues', 2.0, ['HFIX_TOL 43 C3 C5'] + ADP, dict(rigid=6, hydrogen=False)),
    'afix_9_hfix_on_every_atom': ('two_residues', 2.0, ['HFIX_TOL 43 C2 C3 C4 C5 C6'] + ADP, dict(rigid=9, ring_line='1.41', hydrogen=False)),
    # CONN with a limit below the number of the neighbours of a methyl carbon atom (its hydrogen atoms are not counted: shelxl
    # places them all the same), and FREE of a bond to a riding hydrogen atom
    'conn_and_free_on_the_methyl_group': ('single', 2.0, ['CONN 1 C7', 'FREE C7 H7A', 'CONN 1 H7B', 'FREE C2 H2'], dict(rigid=66, methyl=True)),
    'two_residues': ('two_residues', 2.0, ['SAME_TOL .02 C1 > C7'] + ADP, dict(rigid=66, methyl=True)),
    'two_residues_all_restraints': ('two_residues', 2.0, RESTRAINTS + ['EADP C7_1 C7_2'], dict(rigid=66, methyl=True)),
    'two_residues_eadp_in_the_ring': ('two_residues', 2.0, ['EADP_TOL C2 C3 C4 C5 C6'], dict(rigid=66)),
    # the ring is written from C3 round to C2: a range C1 > C6 would run backwards (shelxl stops on it)
    'two_residues_ring_start_in_the_middle': ('two_residues', 2.0, ['SAME_TOL .02 C3 > C2'], dict(rigid=66, ring_start=2)),
    'two_residues_hfix_43': ('two_residues', 2.0, ['HFIX_TOL 43 C2 C3 C4 C5 C6'] + ADP, dict(rigid=66, hydrogen=False)),
    'negative_parts': ('numbered_negative', 2.0, ['SAME_TOL .02 C1 > C7'] + ADP, dict(rigid=66, methyl=True)),
    'one_residue_two_parts': ('one_residue', 2.0, ['SIMU_TOL', 'DELU_TOL', 'FLAT_TOL C1 C2 C3 C4 C5 C6'], dict(rigid=66)),
    'two_parts_without_residues': ('no_residues', 2.0, ['SIMU', 'DELU', 'FLAT C1 C2 C3 C4 C5 C6'], dict(rigid=66)),
    'overlapping_parts': ('two_residues', 1.0, ADP, dict(rigid=66)),
    'cyclopentadienyl_two_residues': ('two_residues', 2.0, ADP, dict(rigid=56, five=True)),
    # FREE of the bond of the methyl group to the ring would leave CH3 without its parent's neighbour (shelxl stops on it,
    # TERMINATING BECAUSE OF BAD HFIX OR AFIX INSTRUCTIONS; takanawa also, test_stops_on_a_freed_bond_of_the_methyl_group)
    'controls_with_the_riding_hydrogen_atoms': ('two_residues', 2.0, ['BIND C7_1 C7_2', 'BIND C7_2 C1_1', 'SIMU_TOL', 'RIGU_TOL'],
                                                dict(rigid=66, methyl=True)),
}
AXIS = dict(zip('xyz', CELL[:3]))
# What a rigid ring has that shelxl does not show in the same size, by the layout of the input: the largest differences measured in
# these cases (A for the coordinates, their su and the hydrogen atoms; U and su of U without a unit), and the limit set above them.
#   ring alone            0.00014  su 0.00011  H 0.00024  U 0.00003  su U 0.00001
#   two rings 2 A apart   0.00073  su 0.00019  H 0.00121  U 0.00039  su U 0.00003
#   two rings overlapping 0.00088  su 0.00023  H 0.00181  U 0.00033  su U 0.00003
#   AFIX 6 and 9 (m = 0, a rigid ring that is not fitted; with EADP and HFIX in the ring too: they are the same without EADP)
#     ring alone          0.00044  su 0.00011  H 0.00075  U 0.00006  su U 0.00001
#     two rings 2 A apart 0.00113  su 0.00019  H 0.00216  U 0.00088  su U 0.00004
# The origin of the difference is not found (five hypotheses, docs/findings/owner-reports.md); it grows with the condition of the
# normal matrix, and two components of a guest less than 1 A apart, whose atoms overlap, are the worst conditioned: they keep the width of
# 0.0012 A that was set for all of them first.
TOLERANCES = {
    # name of the tier: (coordinate, su of a coordinate, hydrogen position, U, su of U)
    'ring alone': (0.0003, 0.0002, 0.0005, 0.0001, 0.0001),
    'two rings 2 A apart': (0.0008, 0.0003, 0.0015, 0.0005, 0.0001),
    'two rings overlapping': (0.0012, 0.0004, 0.003, 0.0006, 0.0004),
    'rigid ring alone': (0.0005, 0.0002, 0.001, 0.0001, 0.0001),
    'rigid rings 2 A apart': (0.0012, 0.0003, 0.0025, 0.001, 0.0001),
}


def tier(layout, separation, keywords=None):
    rigid = (keywords or {}).get('rigid') in (6, 9)
    if layout in ('single', 'single_partial'):
        return 'rigid ring alone' if rigid else 'ring alone'
    if rigid:
        return 'rigid rings 2 A apart'
    return 'two rings overlapping' if separation < 1.5 else 'two rings 2 A apart'


def known(row, tolerances):
    """A difference that only a rigid ring has (the sizes above), or the last digit of an overall figure."""
    item, s, t = row.item, row.shelxl, row.takanawa
    if not isinstance(s, (int, float)) or not isinstance(t, (int, float)):
        return False
    coordinate, coordinate_su, hydrogen, u, u_su = tolerances
    d = abs(s - t)
    if item.startswith(('R1', 'wR2')):
        return d <= 1.0001e-4
    if item in ('GooF', 'Restrained GooF'):
        return d <= 1.0001e-3
    parts = item.split()
    if len(parts) == 2 and parts[1] in AXIS:
        return d * AXIS[parts[1]] <= coordinate
    if len(parts) == 3 and parts[2] == 'su' and parts[1] in AXIS:
        return d * AXIS[parts[1]] <= coordinate_su
    if len(parts) == 2 and parts[1].startswith('U'):
        return d <= u
    if len(parts) == 3 and parts[2] == 'su' and parts[1].startswith('U'):
        return d <= u_su
    if 'position' in item:
        return d <= hydrogen
    return False


@pytest.mark.parametrize('line', ['AFIX 65', 'AFIX 65 0 11 0.04', 'AFIX 65 0 10.5'])
@pytest.mark.parametrize('hfix,written', [('C4', 2), ('C2', 4), ('C2 C5', 4)])
def test_the_last_afix_line_of_the_input_holds_after_the_hydrogen_atoms_of_hfix(hfix, written, line, tmp_path):
    """`AFIX 66 0 21 0.07` with a written hydrogen atom (AFIX 43, AFIX 65) after one ring atom and HFIX 43 on others: sof and U of the
    ring atoms in the .res of L.S. 0."""
    from takanawa import job
    from takanawa.shelx import insfile
    keywords = dict(rigid=66, ring_line='0 21 0.07', anisotropic=False, ring_sof='11')
    hkl = survey.probe.hkl_text(disordered_guests('single', shake=0.0, latt=1, **keywords).text(), d_min=1.2, seed=11)
    text = disordered_guests('single', shake=0.04, latt=1, hydrogen=False, **keywords).text(['HFIX 43 ' + hfix]).replace('UNIT 7 0', 'UNIT 7 5')
    lines = text.splitlines()
    at = next(i for i, l in enumerate(lines) if l.startswith('C%d ' % written))
    lines[at + 1:at + 1] = ['AFIX 43', 'H%d 2 0.4 0.55 0.42 11 -1.2' % written, line]
    values = []
    for program in ('shelxl', 'takanawa'):
        folder = tmp_path / program
        folder.mkdir()
        (folder / 't.ins').write_text('\n'.join(lines) + '\n')
        (folder / 't.hkl').write_text(hkl)
        if program == 'shelxl':
            shelxl.run(folder, 't', mem='2g')
        else:
            assert job.run(str(folder / 't')) == 0
        ring = [a for a in insfile.read((folder / 't.res').read_text()).atoms if a.name in ('C1', 'C2', 'C3', 'C4', 'C5', 'C6')]
        values.append([(a.name, a.sof.written, a.u[0].written) for a in ring])
    assert len(values[0]) == 6 and values[0] == values[1]


@pytest.mark.parametrize('name', sorted(CASES))
def test_ring_agrees_with_shelxl(name, tmp_path, monkeypatch):
    layout, separation, restraints, keywords = CASES[name]
    monkeypatch.setattr(residue_synth, 'SEPARATION', separation)
    # the reflections come from the model with its hydrogen atoms, written out
    truth = disordered_guests(layout, shake=0.0, latt=1, **dict(keywords, hydrogen=True)).text()
    hkl = survey.probe.hkl_text(truth, d_min=0.85, seed=11)
    text = disordered_guests(layout, shake=0.04, cycles=40, latt=1, **keywords).text(restraints)
    c = compare.compare(text, hkl, tmp_path, name='t', mem='2g')
    structural = [r for r in c.rows if r.item in ('parameters', 'restraints', 'reflections') and not r.ok]
    assert not structural, compare.format_comparison(c)
    unexpected = [r for r in c.failures if not known(r, TOLERANCES[tier(layout, separation, keywords)])]
    assert not unexpected, compare.format_comparison(c)
