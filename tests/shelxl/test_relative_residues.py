"""Relative residues (`_+`, `_-`), CHIV and FLAT over residues, and SIMU with an atom on a centre of inversion,
compared with SHELXL at the initial structure: the number of restraints and every row of the first cycle
(docs/findings/macromolecules.md)."""
import io
import re
import sys
from pathlib import Path

import pytest
from takanawa import job
from takanawa.dev import shelxl

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import peptide_synth
import probe

pytestmark = [pytest.mark.shelxl,
              pytest.mark.skipif(shelxl.find() is None, reason='shelxl not installed')]

ONE = '.0001'       # a sigma so small that every row is listed as disagreeable, whatever MORE
CASES = {
    'bond_to_the_residue_before': ([f'DFIX_* 1.3 {ONE} C_- N'], {}),
    'class_suffix': ([f'DFIX_ALA 1.3 {ONE} C_- N', f'DFIX_GLY 1.3 {ONE} C N_+'], {}),
    'angles': ([f'DANG_* 2.4 {ONE} C_- CA', f'DANG_* 2.4 {ONE} CB_- N'], {}),
    'numbers_below_10': ([f'DFIX_* 1.3 {ONE} C_- N', f'CHIV_* 0 {ONE} C'], {'numbers': (8, 9, 10, 11)}),
    'planes': ([f'FLAT_* {ONE} O_- CA_- N C_- CA'], {}),
    'volumes': ([f'CHIV_* 0 {ONE} C', f'CHIV_ALA 2.5 {ONE} CA'], {}),
    'equal_pairs': ([f'SADI_* {ONE} C_- N C N_+'], {}),
    'file_order': ([f'DFIX_* 1.3 {ONE} C_- N', f'FLAT_ALA {ONE} O_- CA_- N C_- CA'],
                   {'numbers': (12, 11, 14, 13), 'classes': ('ALA',) * 4}),
    'similar_u': ([f'SIMU_* {ONE} {ONE} 2 C_- N CA'], {}),
    'special_water': ([f'SIMU {ONE} {ONE} 3'], {'water': True}),
    'special_water_with_anisotropic_chain': ([f'SIMU {ONE} {ONE} 3'], {'water': True, 'anisotropic': True}),
}
BLOCK = re.compile(r'(?: Disagreeable restraints before cycle\s+1\n(.*?)\n\n\n)?'
                   r' Summary of restraints applied in cycle\s+1\n(.*?)\n\n\n', re.S)


def _blocks(path):
    text = path.read_text(encoding='latin-1')
    found = BLOCK.search(text)
    rows = [line.split() for line in (found[1] or '').splitlines()[2:] if line.strip()]
    count = re.search(r'Restrained GooF =\s+\S+ for\s+(\d+) restraints', text)
    return rows, found[2], int(count[1])


def _split(row):
    """(the numbers, the name) of a row."""
    for i, word in enumerate(row):
        if not re.fullmatch(r'-?\d+\.\d+', word):
            return [float(v) for v in row[:i]], ' '.join(row[i:])
    raise AssertionError(row)


@pytest.mark.parametrize('name', sorted(CASES))
def test_rows_agree_with_shelxl(name, tmp_path):
    lines, atoms = CASES[name]
    text = peptide_synth.text(lines, **atoms)
    hkl = probe.hkl_text(peptide_synth.text([], **atoms).replace('MORE 3\n', ''), d_min=.9, seed=3)
    for part in ('shelxl', 'takanawa'):
        (tmp_path / part).mkdir()
        (tmp_path / part / 't.ins').write_text(text, encoding='latin-1')
        (tmp_path / part / 't.hkl').write_text(hkl, encoding='latin-1')
    shelxl.run(tmp_path / 'shelxl', 't', flags=('-t1',), mem='2g')
    assert job.run(str(tmp_path / 'takanawa' / 't'), threads=1, stream=io.StringIO()) == 0
    expected, summary, count = _blocks(tmp_path / 'shelxl' / 't.lst')
    actual, ours, our_count = _blocks(tmp_path / 'takanawa' / 't.lst')
    assert our_count == count
    if name.startswith('special_water'):
        # the order of the SIMU pairs of a whole structure is not SHELXL's (findings/restraint-table.md): by name
        actual, expected = (sorted(rows, key=lambda r: _split(r)[1]) for rows in (actual, expected))
    assert [_split(r)[1] for r in actual] == [_split(r)[1] for r in expected]
    for ours_row, row in zip(actual, expected):
        assert _split(ours_row)[0] == pytest.approx(_split(row)[0], abs=1.5e-4)
    assert ours.splitlines()[:3] == summary.splitlines()[:3]      # the counts of each kind
