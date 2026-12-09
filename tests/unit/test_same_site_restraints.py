"""Restraints that name two atoms on one site (the same coordinates) are refused by name (step 29; decided by
the owner, docs/findings/differential-stage34-fixes.md).  Their distance has no direction: the rows used to
stop with a ValueError, or a named DELU or RIGU pair was left out without a word."""
import pytest
from takanawa.shelx import build

HEADER = ('TITL one site\nCELL .71073 14 15 16 90 90 90\nZERR 2 .001 .001 .001 0 0 0\nLATT 1\nSFAC C\n'
          'DISP C 0 0 0\nUNIT 24\nL.S. 1\nWGHT .03 .5\nFVAR .8\n')
# C2 on the site of C1; C3 1.5 A from both, so C1 and C2 are 1,3 related through C3; C4 bonded to C3
SITES = {'C1': (2., 2., 2.), 'C2': (2., 2., 2.), 'C3': (3.5, 2., 2.), 'C4': (4.4, 3.2, 2.)}
ATOMS = ''.join('%s 1 %.9f %.9f %.9f 11 .03 .04 =\n .05 .001 .002 .003\n' % (name, x/14, y/15, z/16)
                for name, (x, y, z) in SITES.items())


def refusals(commands):
    """The unsupported messages of the model, and the text it was built from."""
    text = HEADER + commands + '\n' + ATOMS + 'HKLF 4\nEND\n'
    return build.build(text).unsupported, text


def line_of(text, command):
    return text.splitlines().index(command) + 1


@pytest.mark.parametrize('command, keyword', [
    ('DELU .02 .04 C1 C2', 'DELU'),
    ('DELU .02 .04 C1 C2 C3', 'DELU'),
    ('RIGU .004 .008 C1 C2 C3', 'RIGU'),
    ('DFIX 1.5 .02 C1 C2', 'DFIX'),
    ('DANG 2.5 .02 C1 C2', 'DANG'),
    ('SADI .02 C1 C2 C3 C4', 'SADI'),
    ('SAME C3 > C4', 'SAME'),
])
def test_named_pair_on_one_site_is_refused_with_its_atoms_and_line(command, keyword):
    messages, text = refusals(command)
    assert ('takanawa does not support %s with C1 and C2 on one site (line %d)'
            % (keyword, line_of(text, command))) in messages


@pytest.mark.parametrize('command, keyword', [('DELU .02 .04', 'DELU'), ('RIGU .004 .008', 'RIGU')])
def test_unnamed_delu_or_rigu_with_a_compiled_pair_on_one_site_is_refused(command, keyword):
    messages, text = refusals(command)
    assert ('takanawa does not support %s with C1 and C2 on one site (line %d)'
            % (keyword, line_of(text, command))) in messages


@pytest.mark.parametrize('command', [
    'DFIX 1.5 .02 C1 C4',              # two atoms apart
    'SADI .02 C1 C2',                  # one pair makes no rows
    'SIMU .01 .02 2 C1 C2 C3',         # no distance in the rows
    'ISOR .02 .04 C1 C2',
    'FLAT .1 C1 C2 C3 C4',
    'CHIV 0 .1 C3',                    # the two neighbours on one site have a zero volume, no division
    'DELU .02 .04 C1 C3',              # a bonded pair apart from the site
])
def test_restraints_without_a_distance_division_are_not_refused(command):
    messages, _ = refusals(command)
    assert not [m for m in messages if 'on one site' in m]


def test_exyz_distance_keeps_its_own_message_and_gets_no_second_one():
    messages, text = refusals('EXYZ C1 C2\nEADP C1 C2\nDFIX 1.5 .02 C1 C2')
    assert ('takanawa does not support a distance restraint between atoms that share their coordinates '
            'by EXYZ (C1 and C2, line %d)' % line_of(text, 'DFIX 1.5 .02 C1 C2')) in messages
    assert not [m for m in messages if 'on one site' in m]


def test_exyz_pair_named_by_delu_is_refused():
    messages, text = refusals('EXYZ C1 C2\nEADP C1 C2\nDELU .02 .04 C1 C2')
    assert ('takanawa does not support DELU with C1 and C2 on one site (line %d)'
            % line_of(text, 'DELU .02 .04 C1 C2')) in messages
