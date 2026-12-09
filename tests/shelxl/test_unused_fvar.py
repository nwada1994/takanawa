"""Free variables that no parameter carries (decisions D64): shelxl counts each of them as a
parameter, with a su of 9.99999 in its .lst.  The micro is the SUMP tuning structure without any
restraint (docs/findings/unused-fvar.md)."""
import re
import statistics
from pathlib import Path
import sys

import pytest

from takanawa.dev import shelxl

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT/'scripts/dev'))
import probe_dfix_weights as probe
import probe_dfix_final as final

pytestmark = [pytest.mark.shelxl,
              pytest.mark.skipif(shelxl.find() is None, reason='shelxl not installed')]


def micro_text(fvar, sofs):
    """`fvar`: the FVAR values after the first (the scale); `sofs`: the occupancy code of C1 to C6."""
    text = probe.micro().replace('FVAR .8', 'FVAR .8 ' + fvar)
    codes = iter(sofs)
    out = []
    for line in text.split('\n'):
        if re.match(r'^C\d 1 ', line):
            tokens = line.split()
            tokens[5] = next(codes)
            line = ' '.join(tokens)
        out.append(line)
    return '\n'.join(out)


@pytest.mark.parametrize('name,fvar,sofs', [
    ('last', '.6', ['11'] * 6),                              # FVAR 2 unused, last
    ('two', '.5 .5', ['11'] * 6),                            # FVAR 2 and 3 unused
    ('middle', '.5 .3 .5', ['11', '21', '11', '41', '21', '41']),   # FVAR 3 unused, in the middle
    ('values', '0 -.5 10.5', ['11'] * 6)])                   # the values do not matter
def test_unused_free_variables_as_shelxl(name, fvar, sofs, tmp_path):
    text = shelxl.edited(micro_text(fvar, sofs), ls_cycles=40, add=['MORE 3'])
    hkl = probe.data(text, dmin=1.1, seed=144)
    result = final.run_case(tmp_path, name, text, hkl)
    assert result['converged']
    rows = {row['item']: row for row in result['rows']}
    assert rows['parameters']['ok'] is True
    assert rows['GooF']['ok'] is True
    assert rows['Restrained GooF']['ok'] is True
    assert not result['failures']


def test_su_with_many_unused_free_variables_scales_as_shelxl(tmp_path):
    # 40 unused FVARs: shelxl's su grows by sqrt((n - p0) / (n - p0 - u)), and takanawa's must grow
    # by the same factor (su_scale counts the unused FVARs in p and not in smtbx's n - n_independents)
    base = probe.micro()
    hkl = probe.data(base, dmin=1.5, seed=144)

    def text(u):
        words = ['.8'] + ['.5'] * u
        lines = [' '.join(words[i:i + 7]) for i in range(0, len(words), 7)]
        return shelxl.edited(base.replace('FVAR .8', 'FVAR ' + ' =\n '.join(lines)),
                             ls_cycles=40, add=['MORE 3'])

    rows = {}
    for u in (0, 40):
        result = final.run_case(tmp_path, 'su%d' % u, text(u), hkl)
        assert result['converged'] and not result['failures']
        rows[u] = {row['item']: row for row in result['rows']}
    items = [k for k in rows[0] if k.endswith(' su') and not k.startswith('FVAR') and k in rows[40]]
    assert len(items) > 10
    ratios = [(rows[40][k]['takanawa'] / rows[0][k]['takanawa']) / (rows[40][k]['shelxl'] / rows[0][k]['shelxl'])
              for k in items]
    assert statistics.median(ratios) == pytest.approx(1, abs=3e-3)
