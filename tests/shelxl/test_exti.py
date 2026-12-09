"""Compare a converged extinction refinement with SHELXL."""

import math
import re
from pathlib import Path
import sys

import pytest

from takanawa.dev import compare, listing_check, shelxl

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'scripts/dev'))
import probe_restraints_survey as survey

pytestmark = [pytest.mark.shelxl,
              pytest.mark.skipif(shelxl.find() is None, reason='shelxl not installed')]


def extinguished_hkl(base, seed=14, scaled=()):
    """The synthetic reflections of `base` with extinction put in (EXTI near .02), and the
    intensities of the strongest reflections multiplied by `scaled`, one factor each."""
    hkl = survey.probe.hkl_text(base, d_min=1.0, seed=seed)
    rows = []
    for line in hkl.splitlines():
        try:
            h, k, l = (int(line[i:i + 4]) for i in (0, 4, 8))
            intensity, sigma = float(line[12:20]), float(line[20:28])
        except ValueError:
            rows.append(line)
            continue
        s = .71073 * math.sqrt((h / 14)**2 + (k / 15)**2 + (l / 16)**2) / 2
        sin2 = 2 * s * math.sqrt(max(0, 1 - s*s))
        if sin2:
            intensity /= math.sqrt(1 + .00001 * max(intensity, 0) / sin2)
        rows.append([h, k, l, intensity, sigma])
    data = [r for r in rows if isinstance(r, list)]
    for row, factor in zip(sorted(data, key=lambda r: -r[3]), scaled):
        row[3] *= factor
    return '\n'.join(r if isinstance(r, str) else '%4d%4d%4d%8.2f%8.2f' % tuple(r)
                     for r in rows) + '\n'


@pytest.mark.parametrize("extra,wght", [("", ".03 .5"), ("", ".03 3"),
                                        ("SADI .02 C1 C2 C2 C3", ".03 .5"),
                                        ("CHIV 0 .1 C3", ".03 .5"), ("EADP C1 C2", ".03 .5")])
def test_converged_centric_extinction(tmp_path, extra, wght):
    base = survey.micro().replace('L.S. 1', 'L.S. 40').replace('WGHT .03 .5', 'WGHT ' + wght)
    ins = base.replace('FVAR .8', extra + '\nEXTI .02\nFVAR .8')
    result = compare.compare(ins, extinguished_hkl(base), tmp_path, name='t', mem='2g')
    assert any(row.item == 'EXTI' and row.ok is True for row in result.rows)
    assert any(row.item == 'EXTI su' and row.ok is True for row in result.rows)
    assert not result.failures, compare.format_comparison(result, all_rows=True)


def parameter_rows(lst):
    """(value, esd) of the EXTI row of every least-squares cycle of a .lst."""
    return [(float(m.group(1)), float(m.group(2)))
            for m in re.finditer(r'^\s*\d+\s+(\S+)\s+(\S+)\s+\S+\s+EXTI\s*$', lst, re.M)]


def test_extinction_row_number_without_a_fvar_line(tmp_path):
    """Without a FVAR line the overall scale factor is parameter 1 for shelxl, so the EXTI row
    of the parameter table is number 2 (takanawa wrote 1 before the review of step 28a)."""
    base = survey.micro().replace('L.S. 1', 'L.S. 40')
    ins = base.replace('FVAR .8\n', 'EXTI .02\n')
    assert 'FVAR' not in ins
    out = listing_check.run_both(ins, extinguished_hkl(base), tmp_path, 't', mem='2g')
    numbers = {who: set(re.findall(r'^\s*(\d+)\s+\S+\s+\S+\s+\S+\s+EXTI\s*$', out[who][1], re.M))
               for who in ('shelxl', 'takanawa')}
    assert numbers == {'shelxl': {'2'}, 'takanawa': {'2'}}, numbers


def test_extinction_listing_matches_shelxl(tmp_path):
    """The Most Disagreeable Reflections table (Fo^2 / (K m), the uncorrected Fc^2 and Fc(max))
    with extinguished reflections in it, the EXTI row of the cycles, the terminal lines."""
    base = survey.micro().replace('L.S. 1', 'L.S. 40')
    ins = base.replace('FVAR .8', 'EXTI .02\nFVAR .8')
    hkl = extinguished_hkl(base, scaled=(.5, 2.0, .6, 1.8, .7, 1.5))
    out = listing_check.run_both(ins, hkl, tmp_path, 't', mem='2g')
    report = listing_check.check(out['shelxl'][0], out['shelxl'][1],
                                 out['takanawa'][0], out['takanawa'][1], 't',
                                 symmetry=out['symmetry'], ties=out['ties'])
    # R(sigma) of the data line is shelxl's (the merged intensities as OMIT s clips them, step L-6s; it
    # differed by one unit of its last digit, 0.0926 and 0.0927, before)
    assert report.failures == [], listing_check.format_report(report)
    assert report.table_failures == [], listing_check.format_report(report)
    # the strongly extinguished reflections are in the table (Fc^2 above 1000)
    assert sum(1 for row in report.table if row.shelxl and row.shelxl[2] > 1000) >= 4
    shelxl_rows = parameter_rows(out['shelxl'][1])
    takanawa_rows = parameter_rows(out['takanawa'][1])
    assert len(shelxl_rows) == len(takanawa_rows) == 40
    (value_s, su_s), (value_t, su_t) = shelxl_rows[-1], takanawa_rows[-1]
    assert value_t == pytest.approx(value_s, abs=6e-6)
    assert su_t == pytest.approx(su_s, abs=6e-6)


# ---- non-centrosymmetric EXTI and L.S. 0 with EXTI (step 27a, additions) ----

import probe_exti_nc as nc                        # noqa: E402
import probe_exti_polar as polar                  # noqa: E402


def _agrees(summary, *, table=True):
    """What has to agree in a run of probe_exti_nc.run_main: parameters, su, the lines of the
    listing, the Most Disagreeable table (not at L.S. 0 with an osf, I-25), the LIST 6 .fcf (Fc,
    phase, Fo', sigma), the Q peaks."""
    assert summary['parameters']['failures'] == [], summary['parameters']
    assert summary['listing']['lines'] == [], summary['listing']
    if table:
        assert summary['listing']['table_failures'] == 0, summary['listing']
    fcf = summary['fcf6']
    assert fcf['same_reflections'] and not fcf['header'], fcf
    assert (fcf['fc2_over'], fcf['phase_over'], fcf['fo2_over'], fcf['sigma_over']) == (0, 0, 0, 0), fcf
    q = summary['qpeaks']
    assert q['paired'] == q['shelxl'] == q['takanawa'] and q['misordered'] == 0, q


def _list4_agrees(summary):
    assert summary['same_reflections'] and not summary['header'], summary
    assert summary['fc2_over'] == 0, summary
    # Fo^2 and sigma of LIST 4 are judged too (review of step 28b)
    assert summary['fo2_over'] == summary['sigma_over'] == 0, summary


@pytest.mark.parametrize("name", ["t-p212121-79"])
def test_noncentric_extinction_matches_shelxl(tmp_path, name):
    """P2(1)2(1)2(1) (not polar): the parameters with su, the lines of the listing, the Most
    Disagreeable table, LIST 6 and LIST 4 (Friedel opposites apart in LIST 4), the Q peaks."""
    ins, hkl, kind = nc.synthetic(nc.CASES[name])
    _agrees(nc.run_main(ins, hkl, tmp_path / 'main', kind, False))
    _list4_agrees(nc.run_list4(ins, hkl, tmp_path / 'list4'))


def test_polar_extinction_differs_from_shelxl_only_by_the_origin(tmp_path):
    """P2(1) (polar along y): what differs from shelxl is the same with and without EXTI, a
    common translation of the atoms along y (I-9, no new warning); everything else agrees."""
    ins, hkl, kind = nc.synthetic(nc.CASES['t-p21-73'])
    summary = nc.run_main(ins, hkl, tmp_path / 'main', kind, False)
    assert summary['parameters']['failures'], "the origin differences of I-9 are expected here"
    assert all(re.fullmatch(r'C\d y( su)?', item) for item in summary['parameters']['failures']), \
        summary['parameters']
    rows = polar.read(tmp_path / 'main' / 'comparison.md')
    atoms = [k for k in rows if k[1] == 'y']
    shifts = [rows[k]['value'][1] - rows[k]['value'][0] for k in atoms]
    mean = sum(shifts) / len(shifts)
    for k, shift in zip(atoms, shifts):
        # after the common translation the coordinates agree to 0.05 su of shelxl
        assert abs(shift - mean) < 0.05 * rows[k]['su'][0] + 5e-7, (k, shift, mean)
    assert abs(mean) * 15.0 < 0.001                # Angstrom
    # step R-4 (D-127): the su along y are shelxl's to the print precision (0.94 to 1.03) except the one of the
    # atom C1, which is a sulfur among the carbons: 3e-5 in shelxl, 5.5e-5 here (0.0004 A)
    su_ratio = {k[0]: rows[k]['su'][1] / rows[k]['su'][0] for k in atoms}
    assert all(0.93 < r < 1.04 for name, r in su_ratio.items() if name != 'C1'), su_ratio
    assert 1.0 < su_ratio['C1'] < 2.0, su_ratio
    assert summary['listing']['kinds'] == [], summary['listing']
    assert summary['listing']['table_failures'] == 0
    fcf = summary['fcf6']
    assert (fcf['fc2_over'], fcf['phase_over'], fcf['fo2_over'], fcf['sigma_over']) == (0, 0, 0, 0)


@pytest.mark.parametrize("name", ["t-ls0-p-1-14", "t-ls0-p212121-79"])
def test_l_s_0_with_extinction_matches_shelxl(tmp_path, name):
    """L.S. 0 with EXTI and an osf of the input that is not 1: R1, wR2, GooF, the parameter count
    and the EXTI of the .res, the one-pass scale of LIST 4 and 6, the Q peaks of FMAP 2."""
    ins, hkl, kind = nc.synthetic(nc.CASES[name])
    summary = nc.run_main(ins, hkl, tmp_path / 'main', kind, False)
    _agrees(summary, table=False)
    assert any(row.startswith('| EXTI | ') and row.endswith('| yes |')
               for row in (tmp_path / 'main' / 'comparison.md').read_text().splitlines())
    _list4_agrees(nc.run_list4(ins, hkl, tmp_path / 'list4'))


@pytest.mark.parametrize("name", ["x-2244034-afix83", "x-2244034-hfix83", "x-2243994-afix83"])
def test_afix_and_hfix_83_with_extinction_match_shelxl(tmp_path, name):
    """EXTI with AFIX 83 (the hydroxyl groups of a deposit, with their coordinates) and HFIX 83
    (docs/findings/exti.md, step 27b): the intensities carry a synthetic extinction.  The deposits
    are in a triclinic polar group, whose origin-dependent coordinates and su differ from shelxl's
    as they do without EXTI (I-9); EXTI and its su, and everything else, agree."""
    import re
    sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'scripts/dev'))
    import probe_exti_afix83 as px
    import probe_swat as ps
    from takanawa.shelx import insfile
    number, variant, x = px.CASES[name]
    try:
        ins, hkl, _ = ps.cod_input(number, variant)
    except FileNotFoundError:
        pytest.skip('the deposit is not in tests/data/cod')
    ins = shelxl.edited(ins, drop={'FMAP', 'PLAN', 'LIST'})
    parsed = insfile.read(ins)
    hkl = px.with_extinction(hkl, parsed.cell, parsed.wavelength, parsed.fvar[0] ** 2, x)
    result = compare.compare(shelxl.edited(ins, add=['EXTI .02']), hkl, tmp_path, name='t', mem='2g')
    assert any(row.item == 'EXTI' and row.ok is True for row in result.rows)
    assert any(row.item == 'EXTI su' and row.ok is True for row in result.rows)
    polar = re.compile(r'^\S+ [xyz]( su)?$')
    assert all(polar.match(row.item) for row in result.failures), compare.format_comparison(result)


@pytest.mark.parametrize("name,q_peaks", [
    ("x13-1569406-afix13", True),      # AFIX 13 with a strong extinction (the earlier one was weak)
    ("x13-1569406-hfix13", True),
    ("x13-2244206-hfix13", True),
    ("x13-2023085-hfix13", True),
    # P-1: the Q peak list differs from SHELXL's without EXTI too (1/20 in the control, which
    # docs/findings/exti.md records), so only the rest is compared
    ("x13-1569852-hfix13", False),
])
def test_hfix_13_with_extinction_matches_shelxl(tmp_path, name, q_peaks):
    """EXTI with HFIX 13 (and AFIX 13) on deposits whose intensities carry a synthetic extinction
    (step 27b, second round, docs/findings/exti.md): the parameters with su, EXTI and its su, the
    listing, the Most Disagreeable table, LIST 6 and the Q peaks agree."""
    sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'scripts/dev'))
    import probe_exti_hfix13 as px
    try:
        out = px.run_case(name, tmp_path, control=False)['exti']
    except FileNotFoundError:
        pytest.skip('the deposit is not in tests/data/cod')
    assert out['parameters']['failures'] == [], out['parameters']
    assert out['listing']['lines'] == [] and out['listing']['table_failures'] == 0, out['listing']
    fcf = out['fcf6']
    assert fcf['same_reflections'] and not fcf['header'], fcf
    assert (fcf['fc2_over'], fcf['phase_over'], fcf['fo2_over'], fcf['sigma_over']) == (0, 0, 0, 0), fcf
    assert len(out['exti_rows']) == 2 and all(r.endswith('| yes |') or r.endswith('| - |')
                                              for r in out['exti_rows']), out['exti_rows']
    if q_peaks:
        q = out['qpeaks']
        assert q['paired'] == q['shelxl'] == q['takanawa'] and q['misordered'] == 0, q
