"""Negative PART atoms near symmetry elements, compared to SHELXL 2025/1."""
from pathlib import Path
import sys

import pytest
from takanawa.dev import compare, shelxl

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'scripts' / 'dev'))
import probe_negative_part_compare as probe  # noqa: E402
import probe_negative_part_occupancy as occupancy_probe  # noqa: E402
import probe_negative_part_riding as riding_probe  # noqa: E402

pytestmark = [pytest.mark.shelxl,
              pytest.mark.skipif(shelxl.find() is None, reason='shelxl not installed')]


@pytest.mark.parametrize('kind,seed,distance', [
    ('axis', 3, .005), ('axis', 3, .075), ('mirror', 3, .075), ('centre', 3, .075),
    ('axis', 11, .09), ('mirror', 11, .09), ('centre', 11, .09),
])
def test_isotropic_near_special_agrees_with_shelxl(kind, seed, distance, tmp_path):
    ins, hkl = probe.case(kind, seed, aniso=False, distance=distance)
    result = compare.compare(ins, hkl, tmp_path, mem='2g')
    assert not result.failures, compare.format_comparison(result)
    assert sum(row.ok is not None for row in result.rows) > 30
    shift = next(row for row in result.rows if row.item == 'max shift/su, last cycle')
    assert shift.shelxl < .05 and shift.takanawa < .05


@pytest.mark.parametrize('hydrogen_near', [False, True], ids=['parent', 'hydrogen'])
def test_riding_near_twofold_agrees_with_shelxl(hydrogen_near, tmp_path):
    ins, hkl = riding_probe.case(hydrogen_near=hydrogen_near)
    result = compare.compare(ins, hkl, tmp_path, mem='2g')
    assert not result.failures, compare.format_comparison(result)
    assert sum(row.ok is not None for row in result.rows) > 30
    shift = next(row for row in result.rows if row.item == 'max shift/su, last cycle')
    assert shift.shelxl < .05 and shift.takanawa < .05


@pytest.mark.parametrize('kind', ['axis', 'mirror', 'centre'])
def test_fixed_half_occupancy_near_special_agrees_with_shelxl(kind, tmp_path):
    ins, hkl = probe.case(kind, 3, aniso=False, occupancy=.5)
    result = compare.compare(ins, hkl, tmp_path, mem='2g')
    assert not result.failures, compare.format_comparison(result)
    assert sum(row.ok is not None for row in result.rows) > 30
    shift = next(row for row in result.rows if row.item == 'max shift/su, last cycle')
    assert shift.shelxl < .05 and shift.takanawa < .05


# ---- a fixed occupancy other than 1 and 0.5 (step R-1) ----

@pytest.mark.parametrize('name', sorted(occupancy_probe.CASES))
def test_fixed_occupancy_near_special_agrees_with_shelxl(name, tmp_path):
    """A negative PART atom near a twofold axis, a mirror or an inversion centre with a fixed occupancy
    0.1 to 0.75 (on the atom line or on the PART line): isotropic, with a riding AFIX 23 group (the parent or
    its hydrogen atoms near the axis), with a DFIX, and anisotropic 0.6 A from its image.  Made-up inputs
    (docs/findings/negative-part.md, R-1: 12 inputs, 8 of the tuning seed 3 and 4 of the held-out seed 11)."""
    ins, hkl = occupancy_probe.CASES[name][1]()
    result = compare.compare(ins, hkl, tmp_path, mem='2g')
    assert not result.failures, compare.format_comparison(result)
    assert sum(row.ok is not None for row in result.rows) > 30
    shift = next(row for row in result.rows if row.item == 'max shift/su, last cycle')
    assert shift.shelxl < .05 and shift.takanawa < .05


# ---- EXTI and SWAT with a negative PART (step 27b, second round of fixes) ----

# (case, whether the Q peaks are compared).  The Q peaks are compared where the case and its
# control without the correction both match SHELXL's list; the flat maps of the seed-11 mirror
# and axis cases (1/20 to 5/20 with and without the correction, not in the list) and the ties at the end of the list of
# axis3-occ and cod2022795 are in docs/findings/exti.md and swat.md.
CORRECTION_CASES = [
    ('axis3', True), ('mirror3', True), ('centre3', True), ('centre11', True), ('axis3-dfix', True),
    ('axis3-occ', False), ('riding-parent', True), ('riding-hydrogen', True),
    ('axis3-far-iso', True), ('axis3-far-aniso', True), ('mirror3-far-aniso', True),
    ('cod2022795', False),
]


def _r_sigma_within(line, units):
    """Whether a differing listing line is the data line whose R(sigma) differs by at most `units`
    of its last printed digit and nothing else (it depends on the data only: the control without
    the correction has the same difference)."""
    import re
    kind, shelxl_line, takanawa_line = line
    a, b = (re.search(r'R\(sigma\) = (\d+)\.(\d+)', x) for x in (shelxl_line, takanawa_line))
    if kind != 'data' or not a or not b or len(a.group(2)) != len(b.group(2)):
        return False
    rest = [(x[:m.start()] + x[m.end():]).split()
            for x, m in ((shelxl_line, a), (takanawa_line, b))]
    return rest[0] == rest[1] and abs(int(a.group(1) + a.group(2))
                                       - int(b.group(1) + b.group(2))) <= units


@pytest.mark.parametrize('kind', ['exti', 'swat'])
@pytest.mark.parametrize('case,q_peaks', CORRECTION_CASES)
def test_extinction_and_swat_with_a_negative_part_agree_with_shelxl(kind, case, q_peaks, tmp_path):
    """The negative PART forms of step 22b (and a general position, and COD 2022795) with a
    synthetic extinction (EXTI) or the multiplier A^2 (SWAT) in the intensities: the parameters
    with su (EXTI or SWAT and its su included), the listing, LIST 6 and the Q peaks agree.  The
    listing may differ in one row of the Most Disagreeable table, (0 1 0) at d = 10.265 A, which
    SHELXL prints as 10.26 and takanawa as 10.27 (and in R(sigma) by one unit in centre11, below)."""
    import probe_correction_negative_part as pc
    try:
        out = pc.run_case('%s:%s' % (kind, case), tmp_path)['main']
    except FileNotFoundError:
        pytest.skip('the deposit is not in tests/data/cod')
    assert out['parameters']['failures'] == [], out['parameters']
    # R(sigma) is shelxl's (step L-6s) but for centre11: 0.06355017 is 1.7e-7 above the rounding boundary
    # of four decimals, where shelxl has 0.0635 (a single precision sum, docs/findings/listing-reflections.md
    # section 11); only that one unit is allowed, and only there
    units = 1 if case == 'centre11' else 0
    assert all(_r_sigma_within(line, units) for line in out['listing']['lines']), out['listing']
    assert out['listing']['table_failures'] <= 1, out['listing']
    fcf = out['fcf6']
    assert fcf['same_reflections'] and not fcf['header'], fcf
    assert (fcf['fc2_over'], fcf['phase_over'], fcf['fo2_over'], fcf['sigma_over']) == (0, 0, 0, 0), fcf
    rows = [r for r in out['rows'] if ('EXTI' in r or 'SWAT' in r)]
    assert rows and all(r.endswith('| yes |') or r.endswith('| - |') for r in rows), rows
    if q_peaks:
        q = out['qpeaks']
        assert q['paired'] == q['shelxl'] == q['takanawa'] and q['misordered'] == 0, q
