"""A residue number written on an atom name of a line with a class or `*` is not used: the name is the atom of the
residue that the line is at.  A line with a number suffix or with none follows the numbers.

What shelxl does is in docs/findings/restraint-names.md and is compared with it in
tests/shelxl/test_restraint_lines.py; SHELXL is not needed here."""
import re
import sys
from pathlib import Path
from types import SimpleNamespace

import pytest

from takanawa import geometry_listing, restraint_warnings
from takanawa.shelx import build, connectivity, insfile, restraints

sys.path.insert(0, str(Path(__file__).resolve().parents[2]/'scripts/dev'))
import probe_dfix_weights as probe

PLAIN = probe.micro()


def three():
    """C1 C2 in each of the residues 1, 2 and 3 of the class LIG."""
    text = PLAIN.replace('C1 1 ', 'RESI 1 LIG\nC1 1 ', 1).replace('C3 1 ', 'RESI 2 LIG\nC1 1 ', 1)
    text = text.replace('C4 1 ', 'C2 1 ', 1).replace('C5 1 ', 'RESI 3 LIG\nC1 1 ', 1).replace('C6 1 ', 'C2 1 ', 1)
    return text.replace('HKLF 4', 'RESI 0\nHKLF 4')


def chains():
    """C1 C2 C3 C4 in residue 1 and again (moved along c) in residue 2, class LIG."""
    head, atoms = PLAIN.split('FVAR .8\n')
    four = atoms[:atoms.index('C5 1 ')]
    second = re.sub(r'(?m)^(C\d 1 \S+ \S+ )(\S+)', lambda m: m[1] + '%.6f' % (float(m[2]) + .5), four)
    return head + 'FVAR .8\nRESI 1 LIG\n' + four + 'RESI 2 LIG\n' + second + 'RESI 0\nHKLF 4\nEND\n'


def with_lines(lines, text):
    return text.replace('FVAR .8\n', 'FVAR .8\n' + ''.join(line + '\n' for line in lines), 1)


def name(ins, ref):
    atom = ins.atoms[ref.index]
    return '%s_%d' % (atom.name, atom.residue_number) if atom.residue_number else atom.name


def resolved(line, text=None):
    """[(residue, the names that the line selects there)] of `line`."""
    ins = insfile.read(with_lines([line], text or three()))
    return [(item.residue, [name(ins, ref) for ref in item.atoms])
            for item in restraints.resolve_instructions(ins)]


def pairs(line, text=None):
    ins = insfile.read(with_lines([line], text or three()))
    return [tuple(name(ins, ref) for ref in pair)
            for item in restraints.resolve_instructions(ins) for pair in item.pairs]


EACH = [('C1_1', 'C2_1'), ('C1_2', 'C2_2'), ('C1_3', 'C2_3')]


@pytest.mark.parametrize('line', ['DFIX_LIG 1.5 C1_1 C2', 'DFIX_LIG 1.5 C1_1 C2_1', 'DFIX_* 1.5 C1_1 C2_1',
                                  'DFIX_LIG 1.5 C1_7 C2_9', 'DFIX_LIG 1.5 C1_0 C2_0', 'DANG_LIG 2.4 C1_2 C2_3',
                                  'SADI_LIG C1_5 C2', 'SADI_* C1_0 C2_2'])
def test_the_pairs_of_a_class_line_are_those_of_each_residue(line):
    assert pairs(line) == EACH


@pytest.mark.parametrize('line', ['ISOR_LIG C1_1', 'ISOR_* C1_7', 'SIMU_LIG C1_2', 'DELU_* C1_0', 'RIGU_LIG C1_3',
                                  'CHIV_LIG C1_2'])
def test_the_names_of_a_class_line_are_those_of_each_residue(line):
    assert resolved(line) == [(n, ['C1_%d' % n]) for n in (1, 2, 3)]


@pytest.mark.parametrize('numbered, plain', [
    ('FLAT_LIG C1_1 C2_2 C3 C4_9', 'FLAT_LIG C1 C2 C3 C4'), ('FLAT_* C1_2 > C4_1', 'FLAT_* C1 > C4'),
    ('ISOR_LIG C2_2 > C3_7', 'ISOR_LIG C2 > C3'), ('SADI_LIG C1_1 C2 C3_2 C4', 'SADI_LIG C1 C2 C3 C4'),
    ('CHIV_LIG C3_2 C1_9', 'CHIV_LIG C3 C1'), ('SIMU_LIG C1_0 C2 C3_0', 'SIMU_LIG C1 C2 C3'),
    ('EADP_LIG C1_2 C2', 'EADP_LIG C1 C2'), ('EXYZ_LIG C1_7 C2', 'EXYZ_LIG C1 C2')])
def test_a_class_line_with_numbers_is_the_line_without_them(numbered, plain):
    if numbered.startswith(('EADP', 'EXYZ')):
        read = [insfile.read(with_lines([line], chains())) for line in (numbered, plain)]
        assert (read[0].shared_u, read[0].shared_sites) == (read[1].shared_u, read[1].shared_sites)
        assert read[0].shared_u or read[0].shared_sites
    else:
        assert resolved(numbered, chains()) == resolved(plain, chains()) != []


def test_a_name_that_the_residue_lacks_is_left_out_whatever_its_number():
    text = three().replace('RESI 3 LIG\nC1 1 ', 'RESI 3 LIG\nC9 1 ', 1)
    assert pairs('DFIX_LIG 1.5 C1_1 C2', text) == EACH[:2]


@pytest.mark.parametrize('line, expected', [
    ('DFIX 1.5 C1_1 C2_2', [('C1_1', 'C2_2')]), ('DFIX_1 1.5 C1_2 C2', [('C1_2', 'C2_1')]),
    ('SADI_2 C1 C2_3 C1_1 C2', [('C1_2', 'C2_3'), ('C1_1', 'C2_2')])])
def test_a_line_with_a_number_or_no_suffix_follows_the_numbers(line, expected):
    assert pairs(line) == expected


@pytest.mark.parametrize('line, message', [
    ('DFIX 1.5 C1_5 C2_1', 'No match for C1_5 in DFIX'), ('DFIX_1 1.5 C1_5 C2', 'No match for C1_5 in DFIX'),
    ('ISOR_2 C1_5', 'No match for C1_5 in ISOR'), ('SADI_1 C1_0 C2 C1 C2_2', 'Explicit _0 with this restraint'),
    ('SIMU_2 C1_0 C2', 'Explicit _0 with this restraint'),
    # relative residues are as they were, and SAME uses the numbers
    ('ISOR_LIG C1_+', 'INCORRECT USE OF'), ('SAME_LIG C1_7 C2', 'No match for C1_7 in SAME'),
    ('SAME_LIG C1_0 C2', 'Explicit _0 with this restraint')])
def test_the_lines_that_still_stop(line, message):
    with pytest.raises(insfile.ShelxError, match=message):
        resolved(line)


def test_same_uses_the_number():
    items = resolved('SAME_LIG C1_2 C2')
    assert [atoms for _, atoms in items] == [['C1_2', 'C2_1'], ['C1_2', 'C2_2'], ['C1_2', 'C2_3']]


def test_conn_uses_the_number_and_bind_and_free_do_not():
    def groups(line):
        ins = insfile.read(with_lines([line], three()))
        control, = connectivity.read_controls(ins)
        return [[name(ins, selection[0]) for selection in group] for group in control.groups]
    assert groups('CONN_LIG 1 C1_2') == [['C1_2']]          # (the atom is taken once: test_connectivity.py)
    for keyword in ('BIND', 'FREE'):
        assert groups(keyword + '_LIG C1_1 C2_7') == groups(keyword + '_LIG C1 C2') == [list(pair) for pair in EACH]


@pytest.mark.parametrize('keyword, numbered, expected', [
    ('CONF', 'C1_1', 'C1_2'), ('RTAB', 'C1_7', 'C1_2'), ('MPLA', 'C1_1', 'C1_2'), ('HTAB', 'C1_1', 'C1_2')])
def test_the_names_of_the_geometry_lines_of_a_class(keyword, numbered, expected):
    ins = insfile.read(three())
    names = geometry_listing.Names(ins)
    record = SimpleNamespace(keyword=keyword, suffix='LIG', first_line=1)
    assert [name(ins, ref) for ref in names.refs(record, numbered, 2)] == [expected]


def warnings(line, text=None):
    """The warnings of `line`, without the name of the line and its number."""
    model = build.build(with_lines([line], text or three()))
    found, _ = restraint_warnings.messages(model.ins, model)
    return [re.sub(r'^Warning: \S+: | \(line \d+\)$', '', w) for w in found]


def unused(*names):
    return 'the residue number%s of %s %s not used on a line with a class or *, as by SHELXL' % (
        '' if len(names) == 1 else 's', ', '.join(names), 'is' if len(names) == 1 else 'are')


UNCONSTRAINED = '; no residue has two of the atoms of the line, and it constrains nothing'


@pytest.mark.parametrize('line, said', [
    ('DFIX_LIG 1.5 C1_1 C2', [unused('C1_1')]), ('ISOR_LIG C1_1', [unused('C1_1')]),
    ('SADI_LIG C1_5 C2 C1 C2', [unused('C1_5') + '; the pairs C1_1-C2_1, C1_2-C2_2, C1_3-C2_3 are named more than '
                                'once, and each counts once, as by SHELXL']),
    ('DFIX_* 1.5 C1_0 C2', [unused('C1_0')]),
    ('EADP_LIG C1_1 C2', [unused('C1_1')]), ('BIND_LIG C1_1 C2_2', [unused('C1_1', 'C2_2')]),
    ('EADP_LIG C1_1 C1_2 C1_3', [unused('C1_1', 'C1_2', 'C1_3') + UNCONSTRAINED]),
    ('EXYZ_* C2_1 C2_2', [unused('C2_1', 'C2_2') + UNCONSTRAINED]),
    ('FREE_* C1_1 C2', [unused('C1_1')]), ('RTAB_LIG DIST C1_1 C2', [unused('C1_1')]),
    ('CONF_LIG C1_1 C2 C1 C2_3', [unused('C1_1', 'C2_3')]), ('MPLA_LIG 2 C1_1 C2 C1', [unused('C1_1')]),
    ('HTAB_LIG C1 C2_1', [unused('C2_1')]),
    # nothing: the numbers are used, or there is none, or the number is that of the one residue
    ('DFIX 1.5 C1_1 C2_1', []), ('CONN_LIG 1 C1_2', []), ('SAME_LIG C1_1 C2', None), ('EADP C1_1 C2_1', []),
    ('RTAB_1 DIST C1_2 C2', []), ('BIND 1 2', [])])
def test_the_warning_of_a_number_that_is_not_used(line, said):
    found = warnings(line)
    if said is None:        # (SAME: what else is said of the line is not the number)
        assert not any('residue number' in w for w in found)
    else:
        assert found == said


@pytest.mark.parametrize('suffix', ['*', 'LIG'])
def test_a_star_on_a_line_of_the_geometry_takes_no_residue_0(suffix):
    # shelxl, on HTAB, RTAB, CONF and MPLA (as on the restraints, BIND, FREE, EADP and EXYZ; not on CONN)
    ins = insfile.read(three().replace('RESI 1 LIG\n', 'C1 1 .1 .2 .3 11 .03\nRESI 1 LIG\n', 1))
    record = SimpleNamespace(keyword='RTAB', suffix=suffix, first_line=1)
    assert geometry_listing.Names(ins).residues(record) == [1, 2, 3]


def test_the_number_of_the_one_residue_of_a_class_is_no_difference():
    text = three().replace('RESI 2 LIG', 'RESI 2 WAT').replace('RESI 3 LIG', 'RESI 3 WAT')
    assert warnings('ISOR_LIG C1_1', text) == []
    assert warnings('ISOR_LIG C1_2', text) == [unused('C1_2')]
