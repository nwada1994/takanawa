"""CONN without a class (no suffix, a number suffix) and the H atoms of a CONN with one, on the synthetic chains of
test_conn_class.py: the connectivity table of takanawa is that of shelxl, the names that shelxl does not know are those
that takanawa says have no match, and both stop with the same words (docs/findings/restraint-names.md)."""
import re

import pytest

from takanawa.dev import listing_format_check as lfc, shelxl

from test_conn_class import CHAIN, data, model, probe, table

pytestmark = [pytest.mark.shelxl,
              pytest.mark.skipif(shelxl.find() is None, reason='shelxl not installed')]

ALL = tuple(name for name, *_ in CHAIN)
FLAT = dict(order=(), zero=ALL)         # a structure without residues
TWO = dict(order=(1, 2))


def with_hydrogen(text):
    """An H atom H1 after C1 of each chain of a text of `model`."""
    text = text.replace('SFAC C\nDISP C 0 0 0\n', 'SFAC C H\nDISP C 0 0 0\nDISP H 0 0 0\n').replace('UNIT 15', 'UNIT 15 3')
    return re.sub(r'(?m)^C1 1 (\S+) (\S+) (\S+) .*\n',
                  lambda m: m[0] + 'H1 2 %.6f %.6f %.6f 11 .04\n' % (float(m[1]) - .05, float(m[2]) - .04, float(m[3])),
                  text)


def run(commands, tmp_path, order=(1, 2, 3), drop=(), classes=(), zero=(), may_stop=False, inside=False,
        hydrogen=False):
    """`inside`: the lines at the end of the last residue; `hydrogen`: an H atom H1 after C1 of each chain."""
    key = tuple(order), tuple(drop), tuple(classes), tuple(zero)
    text = model(() if inside else commands, *key)
    if inside:
        text = text.replace('RESI 0\nHKLF 4', ''.join(c + '\n' for c in commands) + 'RESI 0\nHKLF 4')
    if hydrogen:
        text = with_hydrogen(text)
        reflections = probe.data(with_hydrogen(model((), *key)), dmin=1.1)     # (the commands can stop the run)
    else:
        reflections = data(*key)
    return lfc.run_both(text, reflections, tmp_path, 't', shelxl_may_stop=may_stop)


def unknown(listing):
    return sorted(re.findall(r'Unknown atom (\S+) in CONN', listing))


def unmatched(listing):
    return sorted(re.findall(r'CONN atom selector (\S+) has no match', listing))


def number(name):
    """A name without the suffix of the line, which shelxl writes with it (XX_1, C3_LIG)."""
    return name.split('_')[0]


SAME_TABLE = [(command, FLAT) for command in (
    'CONN 0 C1 > C2 C5', 'CONN 0 C4 > C2', 'CONN 0 C4 > C2 C5', 'CONN 0 C1 > XX', 'CONN 0 C1 > > C3',
    'CONN 0 C1 > C3 > C5', 'CONN 0 C1 XX > C3', 'CONN 0 C3_0', 'CONN 0 C3_+', 'CONN 0 C3_-', 'CONN 0 C3_1',
    'CONN 0 LAST', 'CONN 0 LAST > C1', 'CONN 0 C1 > LAST', 'CONN_0 0 C3', 'CONN 12 0.1 C1 > C2 C5', 'CONN 1 C1 > C5',
)] + [
    ('CONN 0 C3', TWO), ('CONN 0 C3', dict(order=(2, 1))), ('CONN 0 C3', dict(order=(1, 2), zero=('C3',))),
    ('CONN 0 C3', dict(order=(1, 2), inside=True)), ('CONN 0 C3 C4', dict(order=(1, 2), drop=['C3_1'])),
    ('CONN 0 C2 > C4', TWO), ('CONN_2 0 C3', TWO), ('CONN_1 0 C3', dict(order=(1, 2), drop=['C3_1'])),
    ('CONN_1 0 C2 > C3_2', TWO), ('CONN_1 0 C3_0', dict(order=(1, 2), zero=('C3',))), ('CONN_0 0 C3', TWO),
    ('CONN_0 0 C3_2', TWO), ('CONN_1 0 LAST', TWO), ('CONN_2 0 C1 > C3', dict(order=(1, 2), drop=['C3_2'])),
    ('CONN_1 0 $C', TWO), ('CONN 0 $C', dict(order=(1, 2), inside=True)),
    ('CONN 0 H1', dict(FLAT, hydrogen=True)), ('CONN 0 C1 > H1', dict(FLAT, hydrogen=True)),
    ('CONN 0 C3 > H1', dict(FLAT, hydrogen=True)), ('CONN 0 C1 H1 > C3', dict(FLAT, hydrogen=True)),
    ('CONN_LIG 0 H1', dict(order=(1, 2), hydrogen=True)), ('CONN_LIG 0 C1 > H1', dict(order=(1, 2), hydrogen=True)),
]


@pytest.mark.parametrize('command, kw', SAME_TABLE, ids=['%s %s' % (c, ' '.join(kw)) for c, kw in SAME_TABLE])
def test_the_table_is_that_of_shelxl(command, kw, tmp_path):
    out = run([command], tmp_path, **kw)
    assert table(out['takanawa'][1]) == table(out['shelxl'][1])
    assert [number(n) for n in unmatched(out['takanawa'][1])] == [number(n) for n in unknown(out['shelxl'][1])]


BOTH_STOP = [
    ('CONN 0 XX > C3', {}, 'BADLY PLACED > ON CONN INSTRUCTION'), ('CONN 0 > C3', {}, 'BADLY PLACED > ON CONN INSTRUCTION'),
    ('CONN 0 C1_0 > C3', {}, 'BADLY PLACED > ON CONN INSTRUCTION'), ('CONN 0 C1 >', {}, 'MISPLACED < OR >'),
    ('CONN 0 C1 > $C', {}, 'BADLY PLACED $C ON CONN INSTRUCTION'), ('CONN_0 0 C1 > C3', {}, 'BADLY PLACED > ON CONN'),
    ('CONN 0 H1 > C3', dict(hydrogen=True), 'BADLY PLACED > ON CONN INSTRUCTION'),
]


@pytest.mark.parametrize('command, kw, message', BOTH_STOP, ids=[c for c, *_ in BOTH_STOP])
def test_both_stop(command, kw, message, tmp_path):
    out = run([command], tmp_path, may_stop=True, **dict(FLAT, **kw))
    for program in ('shelxl', 'takanawa'):
        assert any(row.startswith(' **') and message in row for row in out[program][0].splitlines()), (
            program, out[program][0][-800:])


@pytest.mark.parametrize('command', ['CONN 0 $C^b', 'CONN 0 $C^a', 'CONN 0 $C', 'CONN 0 C3^b', 'CONN 1 $C^b'])
def test_an_element_with_a_part_mark(command, tmp_path):
    """C3 in PART 1 and C4 in PART 2, both bonded to C5 or C2 of PART 0."""
    key = (), (), (), ALL
    def parts(text):
        text = re.sub(r'(?m)^(C3 1 .*)$', r'PART 1\n\1\nPART 0', text)
        return re.sub(r'(?m)^(C4 1 .*)$', r'PART 2\n\1\nPART 0', text)
    out = lfc.run_both(parts(model([command], *key)), data(*key), tmp_path, 't')
    assert table(out['takanawa'][1]) == table(out['shelxl'][1])
