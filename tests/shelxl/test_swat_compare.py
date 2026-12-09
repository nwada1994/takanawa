"""Compare converged SWAT refinements and L.S. 0 runs with SHELXL (step 27b, docs/findings/swat.md).

The inputs are the tuning cases of scripts/dev/probe_swat.py: a micro model whose intensities carry
the multiplier A(s)^2 of a true g and U (the form of the least-squares cycles; for t-p-1-14 the
form with the 6.5 A limit, so that the converged g and U are not the true ones: the cycles of
SHELXL have no limit).  The hold-out inputs are in docs/findings/swat.md and ran once.
"""

import re
import sys
from pathlib import Path

import pytest

from takanawa.dev import shelxl

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'scripts/dev'))
import probe_swat as ps                                              # noqa: E402

pytestmark = [pytest.mark.shelxl,
              pytest.mark.skipif(shelxl.find() is None, reason='shelxl not installed')]

def _agrees(summary, *, table=True):
    """What has to agree in a run of probe_swat.run_main: the parameters with su, the lines of the
    listing, the Most Disagreeable table (not at L.S. 0 with an osf, I-25), the LIST 6 .fcf (Fc,
    phase, Fo', sigma) and the Q peaks (all 20, in the same order, to 0.01 e/A^3 and 0.02 A)."""
    assert summary['parameters']['failures'] == [], summary['parameters']
    assert summary['listing']['lines'] == [], summary['listing']
    if table:
        assert summary['listing']['table_failures'] == 0, summary['listing']
    fcf = summary['fcf6']
    assert fcf['same_reflections'] and not fcf['header'], fcf
    assert (fcf['fc2_over'], fcf['phase_over'], fcf['fo2_over'], fcf['sigma_over']) == (0, 0, 0, 0), fcf
    q = summary['qpeaks']
    assert q['paired'] == q['shelxl'] == q['takanawa'] and q['misordered'] == 0, q
    assert q['max_d_height'] <= 0.0100001 and q['max_d_position'] <= 0.02, q


def _list4_agrees(summary):
    assert summary['same_reflections'] and not summary['header'], summary
    assert summary['fc2_over'] == 0, summary
    # Fo^2 and sigma of LIST 4 are judged too (review of step 28b)
    assert summary['fo2_over'] == summary['sigma_over'] == 0, summary


def _swat_rows(tmp_path):
    rows = (tmp_path / 'main' / 'comparison.md').read_text().splitlines()
    return [r for r in rows if r.startswith('| SWAT ')]


@pytest.mark.parametrize("name", ["t-p-1-14b", "t-p-1-14"])
def test_centric_swat_matches_shelxl(tmp_path, name):
    """P-1: the parameters (g and U with su), the listing, LIST 6, LIST 4, the Q peaks.  t-p-1-14
    has the limit of 6.5 A in its data, where the converged g and U are not the true ones."""
    ins, hkl, kind = ps.case(name)
    _agrees(ps.run_main(ins, hkl, tmp_path / 'main', kind, False))
    rows = _swat_rows(tmp_path)
    assert len(rows) == 4 and all(r.endswith('| yes |') for r in rows), rows
    _list4_agrees(ps.run_list4(ins, hkl, tmp_path / 'list4'))


def test_noncentric_swat_matches_shelxl(tmp_path):
    """P2(1)2(1)2(1) with an anomalous scatterer: LIST 6 and LIST 4 (Friedel opposites apart)."""
    ins, hkl, kind = ps.case('t-p212121-79')
    _agrees(ps.run_main(ins, hkl, tmp_path / 'main', kind, False))
    rows = _swat_rows(tmp_path)
    assert len(rows) == 4 and all(r.endswith('| yes |') for r in rows), rows
    _list4_agrees(ps.run_list4(ins, hkl, tmp_path / 'list4'))


@pytest.mark.parametrize("name", ["t-p-1-14-def", "t-p-1-14-g0", "t-p-1-14-gonly"])
def test_the_forms_of_the_start_reach_the_same_values(tmp_path, name):
    """`SWAT` alone starts from (0.8, 5), `SWAT .4` from (0.4, 5) and `SWAT 0 2` from g = 0: the
    cycles of both programs end at the same g and U."""
    ins, hkl, kind = ps.case(name)
    summary = ps.run_main(ins, hkl, tmp_path / 'main', kind, False)
    assert summary['parameters']['failures'] == [], summary['parameters']
    rows = _swat_rows(tmp_path)
    assert len(rows) == 4 and all(r.endswith('| yes |') for r in rows), rows


def test_damp_and_restraints_with_swat_match_shelxl(tmp_path):
    ins, hkl, kind = ps.case('t-p212121-79-dfix-damp')
    _agrees(ps.run_main(ins, hkl, tmp_path / 'main', kind, False))
    _list4_agrees(ps.run_list4(ins, hkl, tmp_path / 'list4'))


@pytest.mark.parametrize("name", ["t-ls0-p-1-14", "t-ls0-p212121-79"])
def test_l_s_0_with_swat_matches_shelxl(tmp_path, name):
    """L.S. 0 and an osf of the input that is not 1: R1, wR2, GooF, the parameter count and the SWAT
    line of the .res (the values written back as they are), the one-pass scale of LIST 4 and 6, the
    Q peaks.  Fc^2 has the multiplier of the limited spacing."""
    ins, hkl, kind = ps.case(name)
    summary = ps.run_main(ins, hkl, tmp_path / 'main', kind, False)
    _agrees(summary, table=False)
    rows = _swat_rows(tmp_path)
    assert len(rows) == 2 and all(r.endswith('| yes |') for r in rows), rows
    _list4_agrees(ps.run_list4(ins, hkl, tmp_path / 'list4'))


@pytest.mark.parametrize("name", ["t-r-rigu", "t-r-simu", "t-r-chiv", "t-r-bind-free"])
def test_restraints_with_swat_match_shelxl(tmp_path, name):
    """SIMU, RIGU, CHIV and BIND/FREE (the restraints that the policy lets through with SWAT) on
    the P-1 frame: the parameters with su, the listing, LIST 6, the Q peaks."""
    ins, hkl, kind = ps.case(name)
    _agrees(ps.run_main(ins, hkl, tmp_path / 'main', kind, False))
    rows = _swat_rows(tmp_path)
    assert len(rows) == 4 and all(r.endswith('| yes |') for r in rows), rows


POLAR_ITEM = re.compile(r'^\S+ [xyz]( su)?$')


@pytest.mark.parametrize("name,groups,q_peaks", [
    # the Q peaks of COD 2243923 are 16/20 without SWAT too (docs/findings/swat.md)
    ("cod:2243923", "AFIX 137 (and 23, 43) of a deposit in a centrosymmetric group", False),
    ("cod:1571068", "AFIX 163, 33, 137, 23, 43 of a deposit in Pca2(1)", True),
    ("cod:1571068:hfix", "the same groups as HFIX 163, 33, 137, 23, 43", True),
    ("cod:2244034:no13,afix83", "AFIX 83 (hydroxyl groups with the coordinates of the deposit)", True),
    ("cod:2244034:no13,to-hfix147", "HFIX 147 for the hydroxyl groups", True),
    ("cod:1569406:to-hfix13", "HFIX 13 (and AFIX 23, 43, 137)", True),
])
def test_riding_groups_with_swat_match_shelxl(tmp_path, name, groups, q_peaks):
    """The riding and idealised groups that the policy lets through with SWAT, on deposits (the
    intensities carry a multiplier A^2 of known g and U; docs/findings/swat.md).  In a polar
    space group the coordinates along the polar axis and their su differ as they do without
    SWAT (I-9); nothing else may."""
    try:
        ins, hkl, kind = ps.case(name)
    except FileNotFoundError:
        pytest.skip('the deposit is not in tests/data/cod')
    summary = ps.run_main(ins, hkl, tmp_path / 'main', kind, False)
    failures = summary['parameters']['failures']
    assert all(POLAR_ITEM.match(item) for item in failures) and len(failures) <= 12, failures
    assert summary['listing']['lines'] == [] and summary['listing']['table_failures'] == 0, \
        summary['listing']
    fcf = summary['fcf6']
    assert fcf['same_reflections'] and not fcf['header'], fcf
    assert (fcf['fc2_over'], fcf['phase_over'], fcf['fo2_over'], fcf['sigma_over']) == (0, 0, 0, 0), fcf
    q = summary['qpeaks']
    if q_peaks:
        assert q['paired'] == q['shelxl'] == q['takanawa'] and q['misordered'] == 0, q
    rows = _swat_rows(tmp_path)
    assert len(rows) == 4 and all(r.endswith('| yes |') for r in rows), rows
