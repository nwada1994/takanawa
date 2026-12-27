"""CONN with a class or `*`, and which residues `*` takes on the other lines (docs/findings/restraint-names.md), on
synthetic chains in residues: the connectivity table of takanawa is that of shelxl, and both stop with the same words.
shelxl writes no row for an atom with CONN 0 where takanawa writes `no bonds found`; the two are the same here."""
import functools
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

CHAIN = (('C1', 2, 2, 2), ('C2', 3.45, 2, 2), ('C3', 4.25, 3.2, 2.18), ('C4', 5.5, 3.1, 2), ('C5', 6.2, 4.4, 2.2))


def model(commands, order=(1, 2, 3), drop=(), classes=(), zero=(), cycles=0):
    """Chains C1 to C5 in the residues `order` (class LIG), 4 A apart along b; `zero`: atoms of residue 0 before them;
    `classes`: (residue, class) of the residues that are not LIG."""
    def atom(name, x, y, z, shift):
        return '%s 1 %.6f %.6f %.6f 11 .03\n' % (name, x/14, (y+shift)/15, z/16)

    atoms = ''.join(atom(*site, -5) for site in CHAIN if site[0] in zero)
    for residue in order:
        atoms += 'RESI %d %s\n' % (residue, dict(classes).get(residue, 'LIG'))
        atoms += ''.join(atom(*site, 4*residue-4) for site in CHAIN if '%s_%d' % (site[0], residue) not in drop)
    return ('TITL conn\nCELL .71073 14 15 16 90 90 90\nZERR 1 .001 .001 .001 0 0 0\nLATT -1\nSFAC C\nDISP C 0 0 0\n'
            'UNIT 15\nL.S. %d\nMERG 2\n%sFVAR 1\n%sRESI 0\nHKLF 4\nEND\n'
            % (cycles, ''.join(c + '\n' for c in commands), atoms))


@functools.lru_cache(maxsize=None)
def data(order, drop, classes, zero):
    return probe.data(model((), order, drop, classes, zero), dmin=1.1)


def table(listing):
    """{atom: neighbours} of the connectivity table of a .lst, without the atoms that have none."""
    rows, lines = {}, listing.splitlines()
    start = next(i for i, line in enumerate(lines) if 'Covalent radii and connectivity table' in line)
    for line in lines[start+1:]:
        if re.search('Operators for|Summary of restraints|Reflections read|^ h  k|Floating origin', line):
            break
        row = re.match(r'\s*(\S+) - (.*)$', line)
        if row and row[2].strip() != 'no bonds found':
            rows[row[1]] = row[2].split()
    return rows


def run(commands, tmp_path, order=(1, 2, 3), drop=(), classes=(), zero=(), may_stop=False):
    key = tuple(order), tuple(drop), tuple(classes), tuple(zero)
    return lfc.run_both(model(commands, *key), data(*key), tmp_path, 't', shelxl_may_stop=may_stop)


SAME_TABLE = [
    (['CONN_LIG 1 C3'], {}), (['CONN_* 1 C3'], {}), (['CONN_LIG 12 0.1 C3'], {}), (['CONN_* 1 0.1 C3'], {}),
    (['CONN_LIG 1 C3'], dict(order=(1, 2))), (['CONN_LIG 0 C3'], dict(order=(3, 1, 2))),
    (['CONN_LIG 0 C3 C4'], dict(drop=['C3_1'])), (['CONN_* 0 C3'], dict(zero=['C2', 'C3', 'C4'])),
    (['CONN_LIG 0 C3'], dict(zero=['C2', 'C3', 'C4'])), (['CONN_LIG 0 C3'], dict(classes=[(1, 'SOL')])),
    (['CONN_LIG 0 C3_2'], dict(classes=[(2, 'SOL')])), (['CONN_XYZ 0 C3_2'], {}), (['CONN_LIG 0 $C'], {}),
    (['CONN_LIG 0 $C_2'], {}), (['CONN_LIG 0 C3_0'], dict(zero=['C3'])), (['CONN_LIG 0 C3_+'], {}),
    (['CONN_LIG 0 XX'], {}),
    (['CONN_LIG 0 C2 > C4'], {}), (['CONN_LIG 0 C2 > C4'], dict(drop=['C4_1'], classes=[(2, 'SOL')])),
    (['CONN_LIG 0 C2 > C4'], dict(drop=['C2_1'])), (['CONN_LIG 0 C4 > C2'], {}),
    (['CONN_LIG 0 C1 > C2 C4'], {}), (['CONN_LIG 0 C2 > C3 C1 C4'], {}), (['CONN_LIG 0 C4 > C2 C5'], {}),
    (['CONN_LIG 0 C1 > > C3'], {}), (['CONN_LIG 0 C1 XX > C3'], {}), (['CONN_LIG 0 C1 > XX C3'], {}),
    (['CONN_LIG 0 C3', 'CONN_* 12 C3'], {}),
]

BOTH_STOP = [
    ('CONN_LIG 0 XX > C3', 'BADLY PLACED > ON CONN INSTRUCTION'), ('CONN_LIG 0 C1 >', 'MISPLACED < OR >'),
    ('CONN_LIG 0 C1 < C3', '< NOT ALLOWED HERE'), ('CONN_LIG 0 C1 > C2 $C', 'BADLY PLACED $C ON CONN INSTRUCTION'),
    ('CONN_LIG 0 C1 $C > C3', 'BADLY PLACED $C ON CONN INSTRUCTION'),
]


@pytest.mark.parametrize('commands, kw', SAME_TABLE, ids=['%s %s' % (' | '.join(c), kw or '') for c, kw in SAME_TABLE])
def test_the_table_is_that_of_shelxl(commands, kw, tmp_path):
    out = run(commands, tmp_path, **kw)     # (`table` fails where a listing has no table; all atoms may be without bonds)
    assert table(out['takanawa'][1]) == table(out['shelxl'][1])


@pytest.mark.parametrize('command, message', BOTH_STOP, ids=[c for c, _ in BOTH_STOP])
def test_both_stop(command, message, tmp_path):
    out = run([command], tmp_path, may_stop=True)
    for program in ('shelxl', 'takanawa'):
        assert any(row.startswith(' **') and message in row for row in out[program][0].splitlines()), (
            program, out[program][0][-800:])


# `*` takes residue 0 on CONN (above) and not on these; HTAB, the same names in geometry_listing.py, needs H atoms
STARRED = [
    ('RTAB_* DIST C1 C3', r'\(\s*[\d.]+\)\s+(C1\S*) - (C3\S*)'),
    ('CONF_* C1 C2 C3 C4', r'(C1\S*) - (C2\S*) - (C3\S*) - (C4\S*)'),
    ('MPLA_* 4 C1 C2 C3 C4', r'(?m)^\s*\*\s+-?[\d.]+ \(\s*[\d.]+\)\s+(C\S+)'),
]


@pytest.mark.parametrize('command, row', STARRED, ids=[c for c, _ in STARRED])
def test_a_star_on_a_table_takes_no_residue_0(command, row, tmp_path):
    key = (1, 2), (), (), tuple(name for name, *_ in CHAIN)
    text = model([command], *key, cycles=4)
    out = lfc.run_both(text, data(*key), tmp_path, 't')
    theirs, ours = (re.findall(row, out[program][1]) for program in ('shelxl', 'takanawa'))
    assert ours == theirs and theirs
    assert all(re.fullmatch(r'C\d_[12]', name) for found in theirs
               for name in (found if isinstance(found, tuple) else (found,)))


@pytest.mark.parametrize('command', ['BIND_* C1 C4', 'FREE_* C1 C2'])
def test_a_star_on_bind_and_free_takes_no_residue_0(command, tmp_path):
    zero = [name for name, *_ in CHAIN]
    out = run([command], tmp_path, zero=zero)
    assert table(out['takanawa'][1]) == table(out['shelxl'][1])
    plain = run([], tmp_path/'plain', zero=zero)
    changed = {atom for atom in set(table(out['shelxl'][1])) | set(table(plain['shelxl'][1]))
               if table(out['shelxl'][1]).get(atom) != table(plain['shelxl'][1]).get(atom)}
    assert changed and all('_' in atom for atom in changed)


def test_a_star_on_eadp_takes_no_residue_0(tmp_path):
    key = (1, 2), (), (), tuple(name for name, *_ in CHAIN)
    out = lfc.run_both(model(['EADP_* C1 C2'], *key, cycles=2), data(*key), tmp_path, 't')
    theirs, ours = (re.findall(r'(\d+) /\s*(\d+) parameters', out[program][1])[0]
                    for program in ('shelxl', 'takanawa'))
    assert ours == theirs
    assert int(theirs[1]) == 1 + 4*15 - 2       # (the scale factor, x y z U of 15 atoms, one U less per residue)

