"""The forms of the BOND tables that were compared with SHELXL one by one (step L-3, review fixes):
riding and rotating H atoms (which rows carry an su), the order of the H atoms, the images of an H
atom on a special position, and the numbers of the generated operations.  The tables are scored by
spec section 2 (scripts/dev/bond_listing_score.py)."""
import io
import re
import sys
from pathlib import Path

import pytest

from takanawa import job
from takanawa.dev import shelxl

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'scripts/dev'))
import bond_listing_score as scoring  # noqa: E402
import probe_bond_listing_fix as forms  # noqa: E402

pytestmark = [pytest.mark.shelxl,
              pytest.mark.skipif(shelxl.find() is None, reason='shelxl not installed')]


def run_both(tmp_path, text, hkl, timeout=300):
    dirs = [tmp_path / name for name in ('shelxl', 'takanawa')]
    for directory in dirs:
        directory.mkdir(parents=True, exist_ok=True)
        (directory / 't.ins').write_text(text, encoding='latin-1')
        (directory / 't.hkl').write_text(hkl, encoding='latin-1')
    assert shelxl.run(dirs[0], 't', flags=('-t1',), mem='2g', timeout=timeout).returncode == 0
    assert job.run(dirs[1] / 't', threads=1, stream=io.StringIO()) == 0
    return dirs, [(d / 't.lst').read_text(encoding='latin-1') for d in dirs]


def assert_scores(texts):
    result = scoring.score(*(scoring.extract(text) for text in texts))
    assert result['passes'], result['outside']
    return result


def h_rows(text):
    return [line for line in scoring.section(text).splitlines() if re.match(r' H\d\w* ', line)]


def su_flags(text):
    """For every row of H, whether each field carries an su."""
    return [[bool(su) for su in re.findall(r'\d\.\d+( \()?', line)] for line in h_rows(text)]


# AFIX n = 3, 7: no su at the H atom; n = 4, 8: an su on the X-H distance only
@pytest.mark.parametrize('case, replacements', [
    ('rid', {}),
    ('rid2', {}),
    ('rid3', {}),
    ('rid4', {}),
    ('rid', {'43': '44', '137': '138', '23': '24', '147': '148'}),
    ('rid2', {'33': '34', '43': '44', '147': '148'}),
    ('rid3', {'93': '94', '23': '24'}),
    ('rid4', {'163': '164', '23': '24'}),
    ('rid', {'43': '4', '137': '8', '23': '4', '147': '8'}),      # AFIX 4, 8 (m = 0)
    ('rid', {'43': '3', '137': '7', '23': '3', '147': '7'}),      # AFIX 3, 7 (m = 0)
], ids=lambda value: str(value)[:40])
def test_riding_and_rotating_hydrogen_su(case, replacements, tmp_path):
    text, hkl = forms.CASES[case]()
    if replacements:
        first, _ = run_both(tmp_path / 'first', text, hkl)
        text, hkl = forms.from_res(case, replacements, directory=first[0])
    dirs, texts = run_both(tmp_path / 'second', text, hkl)
    assert_scores(texts)
    expected = su_flags(texts[0])
    assert expected and su_flags(texts[1]) == expected
    stretching = any(value[-1] in '48' for value in replacements.values()) if replacements else False
    # the first field of a row of H is the X-H distance; no angle of an H atom has an su
    assert all(not flag for row in expected for flag in row[1:])
    assert all(row[0] == stretching for row in expected)


def test_hydrogen_atoms_are_listed_in_the_order_of_the_atom_list(tmp_path):
    first, _ = run_both(tmp_path / 'first', *forms.CASES['rid']())
    text, hkl = forms.free_h_order(directory=first[0])
    _, texts = run_both(tmp_path / 'second', text, hkl)
    assert_scores(texts)
    rows = [row for row in h_rows(texts[0]) if row.split()[0] in ('H4A', 'H4B')]
    assert [row.split()[0] for row in rows] == ['H4A', 'H4B']
    # H4A is the longer bond, listed first; a sort by distance would swap them
    assert float(rows[0].split()[1]) > float(rows[1].split()[1])


@pytest.mark.parametrize('case', ['h_axis', 'h_mirror', 'h_inversion'])
def test_no_image_of_a_hydrogen_atom_on_a_special_position_is_listed(case, tmp_path):
    _, texts = run_both(tmp_path, *forms.CASES[case]())
    assert_scores(texts)
    assert not any('H1_$' in row for row in scoring.section(texts[0]).splitlines())
    assert not any('H1_$' in row for row in scoring.section(texts[1]).splitlines())


def connectivity(text):
    table, _, rest = text.split(' Covalent radii and connectivity table', 1)[1].partition('\n\n\n')
    rows = [line for line in table.splitlines() if re.match(r' \S+ - ', line)]
    legend = []
    if rest.lstrip('\n').startswith(' Operators for generating equivalent atoms:'):
        legend = re.findall(r'^ \$\d+ .*$', rest.lstrip('\n').split('\n\n')[0], flags=re.M)
    return rows, legend


def test_generated_operations_are_numbered_as_shelxl_does(tmp_path):
    import probe_bond_table as source
    text = source.cases()['sym_translation'].replace('L.S. 0', 'L.S. 0')
    hkl = source.survey.probe.hkl_text(source.survey.micro(), d_min=1., seed=14)
    _, texts = run_both(tmp_path, text, hkl)
    (rows, legend), (their_rows, their_legend) = connectivity(texts[1]), connectivity(texts[0])
    assert rows == their_rows and legend == their_legend and len(legend) == 2


def test_numbers_of_operations_with_an_inversion_a_mirror_and_a_two_fold_axis(tmp_path):
    # the pairs C2-N6 (inversion), C3-C4 (mirror) and C5-C8 (two-fold axis) are numbered in this order,
    # whichever of the two atoms of a pair comes first in the table
    import probe_negative_part_compare as negative
    text, hkl = negative.case('axis', 3, False)
    _, texts = run_both(tmp_path, text.replace('FVAR ', 'BOND\nFVAR ', 1), hkl)
    (rows, legend), (their_rows, their_legend) = connectivity(texts[1]), connectivity(texts[0])
    assert rows == their_rows
    # SHELXL's legend also has two operations that no row uses
    assert legend == their_legend[:len(legend)] and len(legend) == 3


def test_an_su_below_the_printed_digit_is_written_as_zero(tmp_path):
    # both atoms fixed, a tiny ZERR: the su of the distance is about 1e-5 A
    _, texts = run_both(tmp_path, *forms.CASES['tiny_su']())
    assert_scores(texts)
    assert all('1.4500 (0.0000)' in scoring.section(text) for text in texts)


@pytest.mark.parametrize('case', ['zerr_mono_a', 'zerr_mono_c', 'zerr_orth_a', 'zerr_orth_c', 'zerr_tri'])
def test_zerr_of_an_angle_that_the_symmetry_fixes_counts_as_given(case, tmp_path):
    # P 1 21/c 1: alpha and gamma are 90 degrees by symmetry, P b c a: all three; SHELXL counts the error
    _, texts = run_both(tmp_path, *forms.CASES[case]())
    assert_scores(texts)


@pytest.mark.parametrize('case', ['no_bonds', 'h_only'])
def test_no_section_when_the_heavy_atoms_have_no_bond(case, tmp_path):
    _, texts = run_both(tmp_path, *forms.CASES[case]())
    assert ' Bond lengths and angles' not in texts[0] and ' Bond lengths and angles' not in texts[1]
