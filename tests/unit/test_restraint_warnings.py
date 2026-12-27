"""Restraint lines that shelxl takes without a word: the same result, and a warning (spec §5, D-163).

What shelxl does with these lines is in docs/findings/restraint-names.md and is compared with it in
tests/shelxl/test_restraint_lines.py; SHELXL is not needed here."""
import re
import sys
from pathlib import Path

import pytest

from takanawa import restraint_warnings
from takanawa.shelx import build, insfile, restraints

sys.path.insert(0, str(Path(__file__).resolve().parents[2]/'scripts/dev'))
import probe_dfix_weights as probe

# six carbon atoms: C1-C2-C3-C4 a chain with C5 on C3, C6 alone
PLAIN = probe.micro()


def with_lines(lines, text=PLAIN):
    return text.replace('FVAR .8\n', 'FVAR .8\n' + ''.join(line + '\n' for line in lines), 1)


def residues():
    """C1 C2 C3 in residue 1 and again (the other three atoms, under the same names) in residue 2, class LIG."""
    text = PLAIN.replace('C1 1 ', 'RESI 1 LIG\nC1 1 ', 1).replace('C4 1 ', 'RESI 2 LIG\nC1 1 ', 1)
    return text.replace('C5 1 ', 'C2 1 ', 1).replace('C6 1 ', 'C3 1 ', 1).replace('HKLF 4', 'RESI 0\nHKLF 4')


def heads():
    """Three hydrogen-free residue-0 atoms, then C4 C5 C6 in residue 1 and a residue 2 of a hydrogen atom."""
    text = PLAIN.replace('SFAC C\nDISP C 0 0 0\nUNIT 12', 'SFAC C H O\nDISP C 0 0 0\nDISP H 0 0 0\nDISP O 0 0 0\nUNIT 12 2 2')
    text = text.replace('C4 1 ', 'RESI 1 LIG\nC4 1 ', 1)
    return text.replace('HKLF 4', 'RESI 2 WAT\nH1 2 .6 .6 .6 11 .05\nRESI 0\nHKLF 4')


def resolved(line, text=PLAIN):
    ins = insfile.read(with_lines([line], text))
    return ins, restraints.resolve_instructions(ins)


def names(ins, refs):
    return [ins.atoms[r.index].name + ('_%d' % ins.atoms[r.index].residue_number
                                       if ins.atoms[r.index].residue_number else '') for r in refs]


def selected(line, text=PLAIN):
    ins, items = resolved(line, text)
    return [name for item in items for name in names(ins, item.atoms)]


def pairs(line, text=PLAIN):
    ins, items = resolved(line, text)
    return [tuple(names(ins, pair)) for item in items for pair in item.pairs]


def warnings(lines, text=PLAIN):
    model = build.build(with_lines(lines, text))
    return restraint_warnings.messages(model.ins, model)


@pytest.mark.parametrize('line', ['DFIX 1.5 C1 XX', 'DFIX 1.5 C1 C2 XX C3', 'SADI C1 C2 XX C3', 'SIMU C1 XX',
                                  'ISOR XX', 'DELU C1 > XX', 'RIGU XX C1', 'FLAT C1 C2 C3 XX', 'CHIV XX',
                                  'DFIX 1.5 C1_1 C2_1'])
def test_a_missing_name_stops_a_line_without_a_class(line):
    with pytest.raises(insfile.ShelxError, match='No match for'):
        resolved(line)


@pytest.mark.parametrize('line, expected', [
    # SADI loses only the pair with the missing name
    ('SADI_LIG C1 C2 C2 C9', [('C1_1', 'C2_1'), ('C1_2', 'C2_2')]),
    ('SADI_LIG C9 C2 C2 C3', [('C2_1', 'C3_1'), ('C2_2', 'C3_2')]),
    ('SADI_* C9 C8 C2 C3', [('C2_1', 'C3_1'), ('C2_2', 'C3_2')]),
    # DFIX and DANG lose the residue
    ('DFIX_LIG 1.5 C1 C2 C2 C9', []),
    ('DANG_LIG 2.4 C9 C2 C1 C3', [])])
def test_a_missing_name_on_a_class_line_with_pairs(line, expected):
    assert pairs(line, residues()) == expected


def test_a_class_chiv_leaves_out_only_the_missing_name():
    assert selected('CHIV_LIG C9 C2', residues()) == ['C2_1', 'C2_2']
    assert selected('CHIV_* C3 C9 C1', residues()) == ['C3_1', 'C1_1', 'C3_2', 'C1_2']


@pytest.mark.parametrize('line', ['FLAT_LIG C1 C2 C3 C9', 'SIMU_LIG C1 C9', 'ISOR_LIG C1 C9', 'DELU_LIG C9 C1',
                                  'RIGU_* C1 C2 C9'])
def test_a_missing_name_leaves_out_the_residue_of_the_other_commands(line):
    assert selected(line, residues()) == []


@pytest.mark.parametrize('line, message', [
    ('DFIX_0 1.5 C1 C2', 'No match for C1 in DFIX_0'), ('SADI_0 C1 C2 C2 C3', 'No match for C1 in SADI_0'),
    ('SIMU_0 C1', 'No match for C1 in SIMU_0'), ('ISOR_0 C1', 'No match for C1 in ISOR_0'),
    ('CHIV_0 C2', 'No match for C2 in CHIV_0'), ('FLAT_0 C1 C2 C3 C4', 'No match for C1 in FLAT_0'),
    ('SAME_0 C1 C2', 'CANNOT RESOLVE SAME_0'), ('DFIX_0 1.5 C1_0', 'WRONG NUMBER OF ATOM NAMES'),
    ('DFIX_0 1.5 C1_0 C1_1', 'Unverified _0'), ('DFIX 1.5', 'WRONG NUMBER OF ATOM NAMES'),
    ('DANG 2.4', 'WRONG NUMBER OF ATOM NAMES'), ('DFIX_1 1.5', 'WRONG NUMBER OF ATOM NAMES'),
    ('ISOR $N', 'UNKNOWN ELEMENT N IN ISOR INSTRUCTION')])
def test_the_lines_that_stop_as_in_shelxl(line, message):
    with pytest.raises(insfile.ShelxError, match=re.escape(message)):
        resolved(line)


def test_explicit_residue_numbers_still_work_under_a_zero_suffix():
    assert pairs('DFIX_0 1.5 C1_1 C2_1', residues()) == [('C1_1', 'C2_1')]
    assert pairs('DFIX_0 1.5 C1_0 C2_0 C3_0 C4_0') == []


@pytest.mark.parametrize('line, name', [
    ('SADI C1 C1', 'C1 IN SADI'), ('DFIX 1.5 C1 C2 C3 C3', 'C3 IN DFIX'), ('DANG 2.4 C2 C2', 'C2 IN DFIX'),
    ('EQIV $1 -x, -y, -z\nDFIX 1.5 C1_$1 C1_$1', 'C1_$1 IN DFIX')])
def test_an_atom_paired_with_itself_stops(line, name):
    with pytest.raises(insfile.ShelxError, match=re.escape('DUPLICATE ATOMS %s INSTRUCTION' % name)):
        resolved(line)


@pytest.mark.parametrize('line, why', [
    ('DFIX_LIG 1.5 C1_1 C1_2', 'DFIX_LIG: the residue numbers written on the names (C1_1, C1_2) are not used'),
    ('DANG_* 2.4 C2 C2_3', 'DANG_*: the residue numbers written on the names (C2_3) are not used'),
    ('DFIX_LIG 1.5 C1 C1', None), ('DFIX 1.5 C1_1 C1_1', None)])
def test_the_stop_at_one_atom_twice_says_that_the_numbers_are_not_used(line, why):
    with pytest.raises(insfile.ShelxError, match='DUPLICATE ATOMS') as stopped:
        resolved(line, residues())
    if why is None:
        assert len(stopped.value.messages) == 1
    else:
        first, second = stopped.value.messages
        assert first == str(stopped.value) and first.startswith('DUPLICATE ATOMS C')
        assert second.startswith('Warning: ' + why) and '(line ' in second


def test_an_atom_paired_with_its_own_image_is_no_duplicate():
    assert pairs('EQIV $1 -x, -y, -z\nDFIX 1.5 C1 C1_$1') == [('C1', 'C1')]


ALL = ['C1', 'C2', 'C3', 'C4_1', 'C5_1', 'C6_1']


@pytest.mark.parametrize('line, expected', [
    ('ISOR', ALL), ('ISOR_0', ALL), ('ISOR_9', ALL), ('ISOR_2', ALL),       # (residue 2 has only H)
    ('ISOR_1', ALL[3:]), ('SIMU_LIG', ALL[3:]), ('RIGU_*', ALL[3:]),
    ('ISOR $C', ALL), ('ISOR_1 $C', ALL[:3]), ('ISOR_0 $C', ALL[:3]),       # (a number suffix: residue 0)
    ('ISOR_1 $C C5', ALL[:3] + ['C5_1']), ('ISOR $C_1', ALL[3:]),
    ('ISOR_LIG $C', []), ('ISOR_LIG $C C4', []), ('ISOR_* $C', []),
    ('ISOR $O', ALL), ('ISOR_1 $O', ALL), ('ISOR $C_2', ALL),               # (no such atom: as without names)
    ('ISOR $O C2', ['C2']), ('ISOR $H', ['H1_2'])])
def test_the_atoms_of_delu_simu_rigu_and_isor(line, expected):
    assert selected(line, heads()) == expected


def test_chiv_without_names_restrains_nothing():
    for line in ('CHIV', 'CHIV 2.5 0.05', 'CHIV_1', 'CHIV_*'):
        model = build.build(with_lines([line]))
        assert model.chiv_restraints == () and not model.unsupported


@pytest.mark.parametrize('line, warning', [
    ('SADI', 'SADI: restrains nothing, as it does not have two different distances'),
    ('SADI C1 C2', 'SADI: restrains nothing, as it does not have two different distances'),
    ('SADI C1 C2 C2 C1', 'SADI: restrains nothing, as it does not have two different distances'),
    ('SADI C1 C2 C2 C3 C2 C1', 'SADI: the pair C1-C2 is named more than once, and it counts once, as by SHELXL'),
    ('DFIX 1.5 C1 C2 C2 C1', 'DFIX: names C2-C1 more than once, and each time counts, as by SHELXL'),
    ('FLAT C1 C2 C3', 'FLAT: restrains nothing, as a plane needs four atoms or more'),
    ('FLAT C1 C2 C3 C4 C1', 'FLAT: names C1 more than once'),
    ('CHIV', 'CHIV: has no atom names and restrains nothing'),
    ('CHIV C3 C3', 'CHIV: names C3 more than once, and each time counts, as by SHELXL'),
    ('DELU C1', 'DELU: restrains nothing'), ('RIGU C1 C6', 'RIGU: restrains nothing'),
    ('SIMU C1', 'SIMU: restrains nothing'), ('SIMU C1 C6', 'SIMU: restrains nothing')])
def test_one_line_and_its_warning(line, warning):
    number = with_lines([line]).split('\n').index(line) + 1
    assert warnings([line]) == (['Warning: %s (line %d)' % (warning, number)], [])


def first_line(lines, text=PLAIN):
    return with_lines(lines, text).split('\n').index(lines[0]) + 1


@pytest.mark.parametrize('lines, warning, at', [
    (['DFIX 1.5 C1 C2', 'DFIX 1.5 C1 C2'], 'DFIX: repeats line {0}, and is counted again, as by SHELXL', 1),
    (['SADI C1 C2 C2 C3', 'SADI C1 C2 C2 C3'], 'SADI: repeats line {0}, and is counted once, as by SHELXL', 1),
    (['SIMU C1 C2', 'SIMU C1 C2'], 'SIMU: repeats line {0}, and is counted once, as by SHELXL', 1),
    (['FLAT C1 C2 C3 C4', 'FLAT C1 C2 C3 C4'], 'FLAT: repeats line {0}, and is counted again, as by SHELXL', 1),
    (['DFIX 1.5 C1 C2', 'DANG 1.5 C2 C1'],
     'DANG: C2-C1 is restrained by line {0} as well, and each restraint counts, as by SHELXL', 1),
    (['CHIV C3', 'CHIV 1 C3'], 'CHIV: C3 is restrained by line {0} as well, and each restraint counts, as by SHELXL', 1),
    (['FLAT C1 C2 C3 C4', 'FLAT C4 C3 C2 C1'],
     'FLAT: the plane of C4 C3 C2 C1 is restrained by line {0} as well, and each restraint counts, as by SHELXL', 1)])
def test_a_restraint_written_twice(lines, warning, at):
    first = first_line(lines)
    assert warnings(lines)[0] == ['Warning: %s (line %d)' % (warning.format(first), first + at)]


@pytest.mark.parametrize('lines', [
    ['SADI C1 C2 C2 C3', 'SADI C2 C3 C3 C4'],        # (pairs shared between lines join their groups)
    ['SIMU C1 C2 C3', 'SIMU .02 .04 C1 C2'],
    ['DELU C1 C2 C3', 'DELU .02 C1 C2'],
    ['DFIX 1.5 C1 C2', 'DANG 2.4 C1 C3', 'FLAT C1 C2 C3 C4', 'CHIV C3', 'ISOR C6', 'RIGU C1 C2']])
def test_lines_that_say_what_they_do_have_no_warning(lines):
    assert warnings(lines) == ([], [])


def test_equal_warnings_of_several_lines_are_one():
    lines = ['DELU C1', 'RIGU C1', 'DELU C6']
    first = first_line(lines)
    assert warnings(lines)[0] == ['Warning: DELU: restrains nothing (lines %d, %d)' % (first, first + 2),
                                  'Warning: RIGU: restrains nothing (line %d)' % (first + 1)]


@pytest.mark.parametrize('line, warning', [
    ('DFIX_LIG 1.5 C1 C9', 'DFIX_LIG: there are no atoms C9_1, C9_2, and residues 1, 2 are left out; it restrains nothing'),
    ('SADI_LIG C1 C2 C2 C9', 'SADI_LIG: there are no atoms C9_1, C9_2, and the pairs with them are left out'),
    ('CHIV_LIG C9 C2', 'CHIV_LIG: there are no atoms C9_1, C9_2, and they are left out'),
    ('DFIX_XYZ 1.5 C1 C2', 'DFIX_XYZ: there is no residue of class XYZ, and the line restrains nothing'),
    ('ISOR_LIG $C', 'ISOR_LIG: $C selects no atom on a line with a class or *, and the line restrains nothing')])
def test_a_class_line_that_cannot_do_what_it_says(line, warning):
    number = with_lines([line], residues()).split('\n').index(line) + 1
    assert warnings([line], residues())[0] == ['Warning: %s (line %d)' % (warning, number)]


def test_a_line_that_applies_to_all_atoms_although_it_names_fewer():
    text = heads()
    number = with_lines(['ISOR_9'], text).split('\n').index('ISOR_9') + 1
    assert warnings(['ISOR_9'], text)[0] == [
        'Warning: ISOR_9: has no atom names and residue 9 has no atom other than H: it applies to all atoms, '
        'as by SHELXL (line %d)' % number]
    assert warnings(['ISOR $O'], text)[0] == [
        'Warning: ISOR: $O selects no atom, and the line applies to all atoms, as by SHELXL (line %d)' % number]
    assert warnings(['ISOR $O C2'], text)[0] == ['Warning: ISOR: $O selects no atom (line %d)' % number]
    warned, notes = warnings(['SIMU_9'], text)
    assert not notes and re.search(r'it applies to all atoms, as by SHELXL \(\d+ pairs of \d+ atoms\)', warned[0])


def test_a_simu_without_atom_names_gets_a_note_of_what_it_restrains():
    number = first_line(['SIMU'])
    warned, notes = warnings(['SIMU'])
    assert warned == []
    assert notes == ['SIMU without atom names (line %d): 4 pairs of 5 atoms restrained' % number]
    assert warnings(['SIMU .04 .08 0.5'])[0] == ['Warning: SIMU: restrains nothing (line %d)' % number]


def parts():
    """PLAIN with C1 in PART 1 and C2 in PART 2."""
    text = PLAIN.replace('C1 1 ', 'PART 1\nC1 1 ', 1).replace('C2 1 ', 'PART 2\nC2 1 ', 1)
    return text.replace('C3 1 ', 'PART 0\nC3 1 ', 1)


def isotropic():
    """PLAIN with C1 and C2 isotropic."""
    return re.sub(r'(?m)^(C[12] 1 \S+ \S+ \S+ 11) .*\n.*$', r'\1 0.03', PLAIN)


def only(line, text=PLAIN):
    """The warnings of `line` alone, without the name of the line and its number."""
    found, notes = warnings([line], text)
    assert not notes
    return [re.sub(r'^Warning: \S+: | \(line \d+\)$', '', w) for w in found]


NUMBERS = 'the residue number%s of %s %s not used on a line with a class or *, as by SHELXL'
ONE, MORE = ('', 'C1_5', 'is'), ('s', 'C1_1, C2_1', 'are')


@pytest.mark.parametrize('text, line, said', [
    # (the line is not resolved again for the warnings: names that `resolve` does not look at stop nothing)
    (residues, 'DFIX_LIG 1.5 C1 C2_+', ['restrains nothing']),
    (residues, 'SIMU_LIG C9 C1_5', ['there are no atoms C9_1, C9_2, and residues 1, 2 are left out; '
                                    + NUMBERS % ONE + '; it restrains nothing']),
    (residues, 'ISOR_LIG $C C1_7', ['$C selects no atom on a line with a class or *, and the line restrains nothing; '
                                    + NUMBERS % ('', 'C1_7', 'is')]),
    (residues, 'DELU_XYZ .01 .01 .01 C1', ['there is no residue of class XYZ, and the line restrains nothing']),
    # names with a PART are given as written
    (residues, 'SADI_LIG C9^b C2 C2 C3', ['there are no atoms C9_1^b, C9_2^b, and the pairs with them are left out']),
    (residues, 'SIMU_LIG C9^a C1', ['there are no atoms C9_1^a, C9_2^a, and residues 1, 2 are left out; '
                                    'it restrains nothing']),
    # what the expansion over the residues makes twice is not said to be named twice
    (residues, 'SADI_LIG C1_1 C2_1 C1 C2', [NUMBERS % MORE, 'the pairs C1_1-C2_1, C1_2-C2_2 are named more than once, '
                                            'and each counts once, as by SHELXL']),
    (residues, 'SADI_LIG C1 C2 C2 C1', ['the pairs C1_1-C2_1, C1_2-C2_2 are named more than once, and each counts once, '
                                        'as by SHELXL']),
    (residues, 'DFIX_LIG 1.5 C1_1 C2_1', [NUMBERS % MORE]),
    (residues, 'DFIX_LIG 1.5 C1 C2 C1_1 C2_1', [NUMBERS % MORE, 'it names C1_1-C2_1, C1_2-C2_2 more than once, '
                                                'and each time counts, as by SHELXL']),
    (residues, 'DFIX_LIG 1.5 C1 C2 C1 C2', ['names C1_1-C2_1, C1_2-C2_2 more than once, and each time counts, '
                                            'as by SHELXL']),
    # pairs of atoms in different PARTs
    (parts, 'DFIX 1.5 C1 C2', ['C1^a-C2^b is not restrained, as its two atoms are in different PARTs; '
                               'it restrains nothing']),
    (parts, 'DFIX 1.5 C1 C2 C3 C4', ['C1^a-C2^b is not restrained, as its two atoms are in different PARTs']),
    (parts, 'DANG 2.4 C1^a C2^b C1 C3', ['C1^a-C2^b is not restrained, as its two atoms are in different PARTs']),
    (parts, 'SADI C1 C2 C3 C4 C4 C5', ['C1^a-C2^b is not restrained, as its two atoms are in different PARTs']),
    (parts, 'SADI C1 C2 C1 C2 C3 C4 C4 C5', ['C1^a-C2^b is not restrained, as its two atoms are in different PARTs']),
    (parts, 'SADI C1 C2 C3 C4', ['C1^a-C2^b is not restrained, as its two atoms are in different PARTs; '
                                 'it restrains nothing, as it does not have two different distances']),
    # isotropic atoms
    (isotropic, 'DELU C1 C2 C3', ['restrains nothing, as the atoms that it would restrain are isotropic']),
    (isotropic, 'RIGU C1 C2 C3', ['restrains nothing, as the atoms that it would restrain are isotropic']),
    (isotropic, 'ISOR C1 C2', ['restrains nothing, as the atoms that it would restrain are isotropic']),
    (isotropic, 'DELU C1 C6', ['restrains nothing']),        # (no bond: not for the isotropic atom)
    (isotropic, 'SIMU C1 C2', []),
    (isotropic, 'ISOR C1 C3', [])])
def test_what_is_said_of_a_line(text, line, said):
    assert only(line, text()) == (['; '.join(said)] if said else [])


@pytest.mark.parametrize('text', [residues, heads, parts, isotropic], ids=lambda f: f.__name__)
def test_the_warnings_stop_no_input_that_the_model_takes(text):
    """Every line that `build` takes, `messages` takes too: names, ranges, residues and elements of all sorts."""
    words = ['C1', 'C2', 'C3', 'C9', 'C1_1', 'C1_5', 'C1_0', 'C2^a', 'C9^b', '$C', '$C_1', '$O', 'C2_+', 'C1_*',
             'C1 > C3', 'C9 > C3', 'C1 > C9', 'H1']
    lists = [''] + words + [a + ' ' + b for a in ('C1', 'C9') for b in words]
    taken = 0
    for suffix in ('', '_9', '_LIG', '_*'):
        for keyword in ('DFIX 1.5', 'SADI', 'FLAT', 'CHIV', 'DELU', 'SIMU', 'RIGU', 'ISOR', 'DELU .01 .01 .01'):
            name, *numbers = keyword.split()
            for atoms in lists:
                line = ' '.join([name + suffix, *numbers, atoms]).strip()
                ins = insfile.read(with_lines([line], text()))
                try:
                    resolver = restraints.Resolver(ins)
                    for instruction in restraints.read_instructions(ins):
                        resolver.resolve(instruction)
                except insfile.ShelxError:
                    continue
                try:
                    model = build.build(with_lines([line], text()))
                except insfile.ShelxError:
                    continue
                restraint_warnings.messages(model.ins, model)
                taken += 1
    assert taken > 100


def test_the_warnings_and_the_note_of_a_run_are_on_the_terminal_and_in_name_lst(tmp_path):
    from test_listing_warnings_l6r import probe as inputs, run
    base = inputs.ins_text(ls_cycles=2)
    lst, terminal = run(tmp_path, base.replace('WGHT', 'SIMU\nDELU C3\nWGHT', 1), base)
    note = [line for line in lst if line.startswith(' SIMU without atom names (line ')]
    warning = [line for line in lst if line.startswith(' ** Warning: DELU: restrains nothing (line ')]
    assert len(note) == 1 and len(warning) == 1
    k = terminal.index(' Read instructions and data')
    data = next(i for i, line in enumerate(terminal) if line.startswith(' Data: '))
    assert note[0] in terminal[k:data] and warning[0] in terminal[k:data]
