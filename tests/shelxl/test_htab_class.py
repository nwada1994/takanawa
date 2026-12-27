"""`HTAB D A` with a class or `*` over several residues, on synthetic O-H...O pairs in residues: takanawa writes the
rows and the lines `No suitable H-bond found` that shelxl writes (docs/findings/restraint-names.md)."""
import random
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

CELL = (14., 15., 16.)
SITES = (('C1', 1, -.5, 1.33, .05), ('O1', 3, 0., 0., 0.), ('H1', 2, .84, .05, .02), ('O2', 3, 2.75, 0., 0.))


def model(commands, order=(1, 2), drop=(), far=(), classes=(), ls=0):
    """An O1-H1...O2 pair and a C atom in each residue of `order` (class LIG), 4 A apart along b; `far`: atoms moved
    away; `classes`: (residue, class) of the residues that are not LIG."""
    text = ''
    for k in order:
        rng = random.Random(10 + k)
        text += 'RESI %d %s\n' % (k, dict(classes).get(k, 'LIG'))
        for name, element, x, y, z in SITES:
            if '%s_%d' % (name, k) in drop:
                continue
            if name == 'O2':
                x, y = x + .07*(k-1), y + .12*(k-1)
            if '%s_%d' % (name, k) in far:
                x, y, z = x + 2., y + 1., z + .5
            site = [(o + c + rng.uniform(-.02, .02))/l for o, c, l in zip((2., 1.5 + 4.*(k-1), 2.), (x, y, z), CELL)]
            text += '%s %d %.6f %.6f %.6f 11 .035\n' % (name, element, *site)
    return ('TITL htab\nCELL .71073 14 15 16 90 90 90\nZERR 2 .001 .001 .001 0 0 0\nLATT 1\nSFAC C H O\n'
            'DISP C 0 0 0\nDISP H 0 0 0\nDISP O 0 0 0\nUNIT 20 10 20\nL.S. %d\nWGHT .1\nMERG 2\n%sFVAR .8\n%sRESI 0\n'
            'HKLF 4\nEND\n' % (ls, ''.join(c + '\n' for c in commands), text))


def run(commands, tmp_path, order=(1, 2), **kw):
    text = model(commands, order, **kw)
    return lfc.run_both(text, probe.data(model((), order, **kw), dmin=1.), tmp_path, 't')


def table(listing):
    """The heading, rows and lines of the table of the specified hydrogen bonds; [] without one."""
    lines = listing.splitlines()
    start = next((i for i, line in enumerate(lines) if 'Specified hydrogen bonds' in line), None)
    if start is None:
        return []
    found = []
    for line in lines[start:]:
        if re.search(r'H\.\.\.A|suitable H-bond|Specified|-H\S*\.\.\.', line) and 'Warning' not in line:
            found.append(line.split())
        elif line.strip() and 'Warning' not in line:
            break
    return found


CASES = [
    ('HTAB_LIG O1 O2', {}), ('HTAB_* O1 O2', {}), ('HTAB_LIG O1 O2', dict(order=(2, 1))),
    ('HTAB_LIG O1 O2', dict(far=['O2_2'])), ('HTAB_LIG O1 O2', dict(far=['O2_1'])),
    ('HTAB_LIG O1 O2', dict(drop=['H1_1'])), ('HTAB_LIG O1 O2', dict(drop=['H1_2'])),
    ('HTAB_LIG O1 O2', dict(drop=['H1_1', 'H1_2'])), ('HTAB_LIG O1 O2', dict(order=(1,))),
    ('HTAB_LIG O1 O2', dict(drop=['O2_1'])), ('HTAB_LIG O1 O2', dict(drop=['O1_2'])),
    ('HTAB_LIG O1 O2', dict(order=(1, 2, 3), drop=['O2_2'])), ('HTAB_LIG O1 O2_1', {}),
    ('HTAB_SOL O1 O2\nHTAB_1 O1 O2', dict(classes=[(2, 'SOL')])),
    ('HTAB_* O1 O2\nHTAB_2 O1 C1', {}), ('HTAB_LIG O1 O2\nHTAB_1 O1 O2', {}),
    ('HTAB_XYZ O1 O2', {}), ('HTAB_LIG O1 XX', {}),
]

NOTHING = ('HTAB_XYZ O1 O2', 'HTAB_LIG O1 XX')     # no heading where no residue has the atoms


@pytest.mark.parametrize('commands, kw', CASES, ids=['%s %s' % (c.replace('\n', ' | '), kw or '') for c, kw in CASES])
def test_the_table_is_that_of_shelxl(commands, kw, tmp_path):
    out = run(commands.split('\n'), tmp_path, **kw)
    theirs = table(out['shelxl'][1])
    # the heading with the columns and a row or a line for each command that names atoms of a residue
    assert table(out['takanawa'][1]) == theirs and (len(theirs) >= 3) == (commands not in NOTHING)


@pytest.mark.parametrize('order', [(1, 2, 3), (3, 1, 2)])
def test_three_residues_give_one_line_with_the_names_of_the_first(order, tmp_path):
    # (the distance that SHELXL writes there follows no rule that was found: 0.00 or 8.00 A in such runs)
    out = run(['HTAB_LIG O1 O2'], tmp_path, order=order)
    theirs, ours = ([row for row in table(out[program][1]) if '**' in row] for program in ('shelxl', 'takanawa'))
    assert len(theirs) == len(ours) == 1
    assert ours[0][:8] == theirs[0][:8] and ours[0][6] == 'O1_%d...O2_%d' % (order[0], order[0])


def bonds_of(cif):
    """The atoms D, H and A of the rows of the loop of the hydrogen bonds of a name.cif."""
    lines = cif.splitlines()
    start = next(i for i, line in enumerate(lines) if line.strip().startswith('_geom_hbond'))
    rows = []
    for line in lines[start:]:
        if not line.strip():
            break
        if not line.strip().startswith('_'):
            rows.append(line.split()[:3])
    return rows


@pytest.mark.parametrize('commands, kw', [
    ('HTAB_SOL O1 O2\nHTAB_1 O1 O2', dict(classes=[(2, 'SOL')])),
    ('HTAB_LIG O1 O2\nHTAB_2 O1 O2', {}),
], ids=['a class line before a numbered line', 'two residues have both atoms'])
def test_the_rows_of_the_cif_are_those_of_shelxl(commands, kw, tmp_path):
    out = run(['ACTA'] + commands.split('\n'), tmp_path, ls=1, **kw)
    theirs, ours = (bonds_of((tmp_path / program / 't.cif').read_text(encoding='latin-1'))
                    for program in ('shelxl', 'takanawa'))
    assert ours == theirs and theirs
