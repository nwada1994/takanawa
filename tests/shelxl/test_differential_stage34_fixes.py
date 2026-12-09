"""The three fixes that followed the differential tests of stages 3 and 4 (step 29), against SHELXL:
a general twin whose BASF went below 0 (the R1 that was nan), a DFIX of a negative PART atom near a
mirror or an inversion centre, and two atoms on one site (the EXYZ partner in the connectivity table).
The inputs are those of scripts/dev/differential_stage34_fixes.py; the findings are in
docs/findings/differential-stage34-fixes.md."""
import re
import sys
from pathlib import Path

import pytest
from takanawa.dev import shelxl

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'scripts' / 'dev'))
import differential_stage34_fixes as fixes  # noqa: E402

pytestmark = [pytest.mark.shelxl,
              pytest.mark.skipif(shelxl.find() is None, reason='shelxl not installed')]

# (case, cycles) that agree with SHELXL in every row of spec section 2.  a2 is not converged in takanawa at
# L.S. 100 (the last shift/su 3.9e-4, not under 1e-4; findings 4-1): its rows agree, and the test checks that
# its R1 is finite; its acceptance rests on a1 and seed 74, not on a2.
AGREE = [('a1', 100), ('a2', 100), ('b2', 100), ('b3', 0), ('b3', 100), ('b1', 0),
         ('bu1', 100), ('bu2', 100), ('cu1', 100)]


def saved_inputs_missing(seed, *names):
    """Why a case is skipped, or None: the cases on a registered seed (below 96) read its saved input from
    out/diff29 of the main checkout (fixes.SAVED; not in git, and gone when out/ is cleaned)."""
    directory = fixes.SAVED / 'inputs' / ('%03d' % seed)
    missing = [str(directory / name) for name in names if not (directory / name).exists()]
    return 'the saved input of step 29 is not here: ' + ', '.join(missing) if missing else None


def registered_seed_missing(name):
    seed = fixes.CASES[name]['seed']
    return saved_inputs_missing(seed, 't.hkl', 'true.ins') if seed in fixes.d34.PLAN and seed < 96 else None


def skip_without_saved(reason):
    return pytest.mark.skipif(reason is not None, reason=reason or '')


AGREE_PARAMS = [pytest.param(name, cycles, id='%s-%d' % (name, cycles),
                             marks=skip_without_saved(registered_seed_missing(name)))
                for name, cycles in AGREE]
SEED_8_MISSING = saved_inputs_missing(8, 'start-100.ins', 't.hkl')


@pytest.fixture
def work(tmp_path, monkeypatch):
    monkeypatch.setattr(fixes, 'OUT', tmp_path)
    monkeypatch.setattr(fixes, 'RUN_LOG', tmp_path / 'shelxl_runs.txt')
    return tmp_path


@pytest.mark.parametrize('name, cycles', AGREE_PARAMS)
def test_the_fixed_inputs_agree_with_shelxl(work, name, cycles):
    result = fixes.run(name, cycles, work / 'runs')
    assert not result['failures'], result['failures']
    assert sum(row['ok'] is True for row in result['rows']) > 8
    rows = {row['item']: row for row in result['rows']}
    assert rows['restraints']['ok'] is True
    if name.startswith('a'):                       # the R1 that was nan
        assert rows['R1(all)']['takanawa'] == pytest.approx(rows['R1(all)']['shelxl'], abs=1e-4)
    if name == 'a1':                               # a row of the Most Disagreeable table with Fc^2 < 0
        shelxl_lst = (work / 'runs' / 'shelxl' / 'a1-100' / 't.lst').read_text(encoding='latin-1')
        takanawa_lst = fixes.takanawa_lst(work / 'runs' / 'takanawa' / 'a1-100')
        starred = [line.rstrip() for line in shelxl_lst.splitlines() if line.startswith(' *  ')]
        assert starred and starred == [line.rstrip() for line in takanawa_lst.splitlines()
                                       if line.startswith(' *  ')]


@skip_without_saved(registered_seed_missing('b1'))
def test_a_mirror_dfix_in_a_polar_group_differs_only_by_the_polar_origin(work):
    """b1 is seed 49 (Pm) with `DFIX 1.5 .02 C2 C3`: the failures are the coordinates along x and z,
    their su, and one common shift, the polar origin (I-9), as for seed 49 without the DFIX."""
    result = fixes.run('b1', 100, work / 'runs')
    assert result['failures'] and all(re.fullmatch(r'\S+ [xz]( su)?', row['item'])
                                      for row in result['failures'])
    assert fixes.classify_result('b1', result) == 'I-9'
    rows = {row['item']: row for row in result['rows']}
    assert rows['restraints']['ok'] is True and rows['R1(all)']['ok'] is True and rows['wR2']['ok'] is True


def test_the_simu_of_a_mixed_site_has_shelxls_sigma_and_differs_only_in_su(work):
    """cu2 (P41212, EXYZ and EADP on C5 and O6, SIMU naming both): the restraints (24) and their rms
    sigma (0.0200: the two atoms are not neighbours) are SHELXL's; the values agree; the su of the U of the
    mixed site differ by up to 10 % (the I-36 type: a SIMU row between atoms of one EADP group)."""
    result = fixes.run('cu2', 100, work / 'runs')
    assert result['failures']
    for row in result['failures']:
        assert re.fullmatch(r'(C3|C5|O6) U\d\d su|FVAR 2 su', row['item']), row
        assert row['takanawa'] / row['shelxl'] == pytest.approx(1.0, abs=.10), row
    rows = {row['item']: row for row in result['rows']}
    assert rows['restraints']['ok'] is True and rows['wR2']['ok'] is True
    lst = (work / 'runs' / 'shelxl' / 'cu2-100' / 't.lst').read_text(encoding='latin-1')
    assert fixes.lst_rms_sigma(lst, 'SIMU') == 0.02


@pytest.mark.parametrize('form', ['ii', 'iii'])
@skip_without_saved(SEED_8_MISSING)
def test_the_pair_on_one_site_is_not_bonded_as_in_shelxl(work, form):
    """Without EXYZ (ii, PART 0) and in different PARTs (iii) SHELXL has no bond between the two
    atoms on one site, and takanawa's ISOR end rule counts C5 as an end, sigma 0.04.  The row of C3
    that lists both is not compared as text: SHELXL puts O6 before C5 (a tie in the distance)."""
    result = fixes.c_form(form)
    shelxl_table, takanawa_table = result['shelxl'], result['takanawa']
    for row in ('C5 - C3', 'C5^a - C3', 'O6 - C3', 'O6^b - C3'):
        assert (row in shelxl_table) == (row in takanawa_table)
    assert any(row.startswith('C5') and row.endswith('- C3') for row in takanawa_table)
    assert result['shelxl_isor_sigma'] == result['takanawa_isor_sigma'] == 0.04
    other = [row for row in shelxl_table if not row.startswith('C3 -')]
    assert other == [row for row in takanawa_table if not row.startswith('C3 -')]
