"""Compare converged SWAT refinements and L.S. 0 runs with SHELXL (step 27b, docs/findings/swat.md).

The inputs are the tuning cases of scripts/dev/probe_swat.py: a micro model whose intensities carry
the multiplier A(s)^2 of a true g and U (the form of the least-squares cycles; for t-p-1-14 the
form with the 6.5 A limit, so that the converged g and U are not the true ones: the cycles of
SHELXL have no limit).  The hold-out inputs are in docs/findings/swat.md and ran once.
"""

import math
import re
import sys
from pathlib import Path
from types import SimpleNamespace

import pytest
from cctbx import uctbx

from takanawa.dev import cifref, compare, fcf_check, shelxl
from takanawa.shelx import build

import sponge_inputs as si
import test_general_twin as general_twin
import test_hklf5 as hklf5_test
import test_hklf5_fcf as hklf5_fcf
import test_sponge_combinations as sponge

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'scripts/dev'))
import compare_eadp_special as special                               # noqa: E402
import hklf5_synth as hs                                             # noqa: E402
import probe_swat as ps                                              # noqa: E402
import probe_twin_synth                                              # noqa: E402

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


# ------------------------------------------------------------------ the range of g and U (docs/findings/swat.md)

def _range_case(**spec):
    return ps.synthetic(spec)


def _converges_to_the_same_point(tmp_path, spec):
    ins, hkl, kind = _range_case(**spec)
    summary = ps.run_main(ins, hkl, tmp_path / 'main', kind, False)
    assert summary['parameters']['failures'] == [], summary['parameters']
    rows = _swat_rows(tmp_path)
    assert len(rows) == 4 and all(r.endswith('| yes |') for r in rows), rows
    return summary


def _warned(tmp_path, program):
    lst = (tmp_path / 'main' / program / 't.lst').read_text(encoding='latin-1')
    return 'Warning: unusual EXTI or SWAT parameter' in lst


@pytest.mark.parametrize("spec,warns", [
    # g above 1 in the data: the cycles go past 1 from a start below it
    (dict(kind="p-1", seed=14, g=1.3, u=2.0, start="0.8 2"), False),
    # g of the input of 1.2 or more: the warning of the input
    (dict(kind="p-1", seed=14, g=.5, u=2.0, start="1.5 2"), True),
    (dict(kind="p212121", seed=79, g=1.3, u=1.0, start="1.25 1"), True),
    # a negative g of the input is read as 0
    (dict(kind="p-1", seed=14, g=.5, u=2.0, start="-0.2 2"), False),
    # a start at U = 0 (SHELXL takes about 25 cycles to leave it)
    (dict(kind="p-1", seed=14, g=.5, u=2.0, start="0.5 0"), False),
    # a step takes U below 0 on the way
    (dict(kind="p-1", seed=14, g=.5, u=2.0, start="0.3 4"), False),
], ids=["g-above-1", "input-g-1.5", "input-g-noncentric", "input-g-negative", "input-u-0", "u-below-0"])
def test_the_range_of_g_and_u_reaches_the_same_values(tmp_path, spec, warns):
    _converges_to_the_same_point(tmp_path, spec)
    assert _warned(tmp_path, 'shelxl') == warns == _warned(tmp_path, 'takanawa')


@pytest.mark.parametrize("spec", [
    dict(kind="p-1", seed=14, g=2.0, u=.5, start="1.7 0.5", ls=0, osf=".4"),
    dict(kind="p212121", seed=79, g=2.0, u=.5, start="1.7 0.5", ls=0, osf=".4"),
], ids=["centric", "noncentric"])
def test_a_negative_multiplier_matches_shelxl(tmp_path, spec):
    """g = 1.7: A is negative below 3.6 A or so.  Fc of LIST 6 is |A F0| with the phase of A F0, LIST 4 has
    A^2 |F0|^2, the difference map has the phase of A F0 and the weight of |A F0|."""
    ins, hkl, kind = _range_case(**spec)
    summary = ps.run_main(ins, hkl, tmp_path / 'main', kind, False)
    _agrees(summary, table=False)
    rows = _swat_rows(tmp_path)
    assert len(rows) == 2 and all(r.endswith('| yes |') for r in rows), rows
    _list4_agrees(ps.run_list4(ins, hkl, tmp_path / 'list4'))


# ------------------------------------------------------------------ combinations (docs/findings/swat.md)

def _with_multiplier(ins, hkl, g=.5, u=2.0):
    """The intensities times A(s)^2 of the cell of `ins`, any cell."""
    cell = [float(v) for v in next(line for line in ins.splitlines() if line.startswith('CELL')).split()[2:8]]
    unit_cell = uctbx.unit_cell(cell)
    rows = []
    for line in hkl.splitlines():
        try:
            h, k, l = (int(line[i:i + 4]) for i in (0, 4, 8))
            intensity, sigma = float(line[12:20]), float(line[20:28])
        except ValueError:
            rows.append(line)
            continue
        a = 1 - g * math.exp(-8 * math.pi ** 2 * u * unit_cell.d_star_sq((h, k, l)) / 4)
        rows.append('%4d%4d%4d%8.2f%8.2f%s' % (h, k, l, intensity * a * a, sigma, line[28:]))
    return '\n'.join(rows) + '\n'


def _swat_line(res_text):
    return [float(v) for v in next(line for line in res_text.splitlines() if line.startswith('SWAT')).split()[1:]]


def _same_swat(shelxl_res, takanawa_res):
    """g and U of the two .res (their su are 0.01 and 0.1 or so)."""
    (g1, u1), (g2, u2) = (_swat_line(path.read_text(encoding='latin-1')) for path in (shelxl_res, takanawa_res))
    assert abs(g1 - g2) <= 1e-4 and abs(u1 - u2) <= 1e-3, (g1, u1, g2, u2)


def _converged_with_swat(tmp_path, ins, hkl, **kwargs):
    hkl = _with_multiplier(ins, hkl)
    ins = shelxl.edited(ins, drop={'SWAT'}, add=['SWAT 0.4 2.5'])
    result = si.compare_converged(ins, hkl, tmp_path, **kwargs)
    assert not result.failures, compare.format_comparison(result)
    _same_swat(tmp_path / 'compare' / 'shelxl' / 'cmp.res', tmp_path / 'compare' / 'takanawa' / 'cmp.res')


@pytest.mark.parametrize('name', ['exyz_restraints', 'disorder_sump', 'restraints', 'riding'])
def test_constraints_with_swat_match_shelxl(tmp_path, name):
    """EXYZ and EADP, SUMP on free variables, the restraints and HFIX of made-up P2(1)2(1)2(1) structures."""
    ins, hkl = sponge._synthetic_p212121(name)
    _converged_with_swat(tmp_path, ins, hkl)


@pytest.mark.parametrize('name', ['pmmm:three', 'exyz:same_mx'])
def test_groups_on_special_positions_with_swat_match_shelxl(tmp_path, name):
    group, case = name.split(':')
    ins, hkl = special.cases(group)[case]
    _converged_with_swat(tmp_path, ins, hkl)


@pytest.mark.parametrize('name', ['inversion', 'fixed', 'p21c_two', 'p212121_neg4'])
def test_a_twin_with_swat_matches_shelxl(tmp_path, name):
    """The inversion twin (BASF refined and fixed) and general twins: g, U and BASF, LIST 6, the Q peaks and LIST 4 (A^2 is
    that of the mixed intensity)."""
    if name in ('inversion', 'fixed'):
        ins, hkl = probe_twin_synth.case(79, .5 if name == 'fixed' else .3, cycles=20)
    else:
        ins, hkl, _, _, _ = general_twin._case(name, cycles=20)
    hkl = _with_multiplier(ins, hkl)
    start = si.converged(shelxl.edited(ins, drop={'SWAT'}, add=['SWAT 0.4 2.5']), hkl, tmp_path / 'start', cycles=60)
    if name == 'fixed':
        start = re.sub(r'^BASF.*\n', '', start, flags=re.M)
    ins = shelxl.edited(start, drop={'ACTA'}, ls_cycles=20)
    summary = ps.run_main(ins, hkl, tmp_path / 'main', 'twin', False)
    if name == 'p21c_two':
        # one weak peak of the list is another: a shoulder of the map (0.15 e/A^3) that is a maximum on the grid with one of
        # the two weights of the difference map and not with the other, whose maps differ by 0.0003 e/A^3 at most
        # (docs/findings/swat.md, "The weight of the difference map")
        q = summary['qpeaks']
        assert q['paired'] >= 19 and q['misordered'] == 0, q
        summary['qpeaks'] = dict(q, paired=20)
    _agrees(summary)
    _same_swat(tmp_path / 'main' / 'shelxl' / 't.res', tmp_path / 'main' / 'takanawa' / 't.res')
    _list4_agrees(ps.run_list4(ins, hkl, tmp_path / 'list4'))


@pytest.mark.parametrize('name', ['c2c_two', 'i2_three', 'p21c_glide'])
def test_swat_with_absent_first_components_matches_shelxl(tmp_path, name):
    """General twins with measurements that the space group extinguishes for the first component, so that the .fcf writes them
    under the index of a component: LIST 4, LIST 6 and the difference map have A of the measurement's own index.  c2c_two
    keeps the metric (both indices have one spacing); i2_three and p21c_glide do not, and there SHELXL's Fc of LIST 6 shows
    that it is not A of the index that is written (docs/findings/swat.md, "General twins with absent first components")."""
    from takanawa import fourier
    from takanawa.dev import fourier_check
    ins, hkl = general_twin._absent_input(name, omit_atom=3)
    hkl = _with_multiplier(ins, hkl)
    ins = shelxl.edited(general_twin._ls0(tmp_path, ins, hkl, name), drop={'SWAT', 'ACTA'}, add=['SWAT 0.5 2'])
    for code in (4, 6):
        reference, written = general_twin._fcf_of_both(tmp_path, ins, hkl, code)
        report = fcf_check.compare(reference, written(), name, ties=True)
        assert report.ok, fcf_check.format_report(report)
    # the difference map with its peaks on SHELXL's grid (as test_general_twin does without SWAT)
    ins = ins.replace('FVAR', 'FMAP 2\nPLAN 20\nFVAR', 1)
    probe = tmp_path / 'grid'
    probe.mkdir()
    (probe / 'a.ins').write_text(ins)
    (probe / 'a.hkl').write_text(hkl)
    assert shelxl.run(probe, 'a', flags=('-t1',), mem='2g').returncode == 0
    grid = fourier_check.grid_instructions((probe / 'a.lst').read_text(encoding='latin-1'))
    result = compare.compare(fourier_check.with_grid(ins, grid), hkl, tmp_path / 'compare', mem='2g')
    assert not general_twin._outside(result, general_twin.ABSENT_POLAR.get(name)), compare.format_comparison(result)
    res_s, res_t = ((tmp_path / 'compare' / who / 'cmp.res').read_text(encoding='latin-1') for who in ('shelxl', 'takanawa'))
    xs = build.build((tmp_path / 'compare' / 'takanawa' / 'cmp.ins').read_text()).xray_structure
    peaks = fourier_check.compare_peak_lists(fourier_check.q_lines(res_s), fourier_check.q_lines(res_t), xs, count=20)
    assert len(peaks.pairs) >= 18 and not peaks.misordered and peaks.max_d_height <= 0.02, fourier_check.format_list(name, peaks)
    assert fourier_check.rem_peak(res_s) == fourier_check.rem_peak(res_t)


@pytest.mark.parametrize('name,sump', [('p21c_two', 'SUMP 0.45 0.001 1 2'), ('p212121_neg4', 'SUMP 0.6 0.002 1 2 1 3 1 4')])
def test_a_sump_on_basf_with_swat_matches_shelxl(tmp_path, name, sump):
    """The BASF are numbered before g and U: a SUMP on them is taken with SWAT."""
    ins, hkl, _, _, _ = general_twin._case(name, cycles=20)
    hkl = _with_multiplier(ins, hkl)
    ins = shelxl.edited(ins, drop={'SWAT'}, add=['SWAT 0.4 2.5', sump])
    start = si.converged(ins, hkl, tmp_path / 'start', cycles=60)
    summary = ps.run_main(shelxl.edited(start, drop={'ACTA'}, ls_cycles=20), hkl, tmp_path / 'main', 'twin', False)
    assert summary['parameters']['failures'] == [], summary['parameters']
    assert summary['listing']['lines'] == [] and summary['listing']['table_failures'] == 0, summary['listing']
    _same_swat(tmp_path / 'main' / 'shelxl' / 't.res', tmp_path / 'main' / 'takanawa' / 't.res')


@pytest.mark.parametrize('spec', [
    dict(kind='p-1', seed=14, g=.5, u=2.0, start='0.3 4'),
    dict(kind='p212121', seed=79, g=1.3, u=1.0, start='1.25 1'),
], ids=['u-below-0', 'g-above-1'])
def test_cgls_with_swat_reaches_the_same_values(tmp_path, spec):
    """CGLS has no su: g, U and the scale factor of the .res after 300 cycles."""
    ins, hkl, kind = ps.synthetic(spec)
    ins = ins.replace('L.S. 80', 'CGLS 300')
    ps.run_main(ins, hkl, tmp_path / 'main', kind, False)
    shelxl_res, takanawa_res = (tmp_path / 'main' / who / 't.res' for who in ('shelxl', 'takanawa'))
    _same_swat(shelxl_res, takanawa_res)
    fvar = [float(next(line for line in path.read_text().splitlines() if line.startswith('FVAR')).split()[1])
            for path in (shelxl_res, takanawa_res)]
    assert abs(fvar[0] - fvar[1]) <= 2e-5, fvar


# ------------------------------------------------------------------ HKLF 5 (docs/findings/swat.md, "HKLF 5")

LAW2, LAW3 = hklf5_test.LAW2, hklf5_test.LAW3


def _multiplier(s, h, g, u, clamp=False):
    """A of the index h; `clamp`: of a spacing limited to 6.5 A (the calculation after the cycles and L.S. 0)."""
    s_sq = s.xs.unit_cell().d_star_sq(h) / 4
    return 1 - g * math.exp(-8 * math.pi ** 2 * u * (max(s_sq, 1 / (4 * 6.5 ** 2)) if clamp else s_sq))


def _label(s, group):
    """The index of a group that shelxl writes it under: that of the last line that is not systematically absent."""
    return next((h for h in reversed(group) if not hs.is_absent(s, h)), group[-1])


def _groups(lines):
    """The lines of an HKLF 5 file by group (the lines of one measurement), without the line 0 0 0."""
    groups, group = [], []
    for line in lines[:-1]:
        group.append(line)
        if int(line[28:].split()[0]) > 0:
            groups.append(group)
            group = []
    return groups


def _solvent_hklf5(s, lines, g=.7, u=1.0):
    """Every measurement times A^2 of the index of its label: the whole mixed intensity, whatever the spacing of the components."""
    out = []
    for group in _groups(lines):
        a = _multiplier(s, _label(s, [tuple(int(line[i:i + 4]) for i in (0, 4, 8)) for line in group]), g, u)
        out.extend("%s%8.2f%s" % (line[:12], float(line[12:20]) * a * a, line[20:]) for line in group)
    return out + [lines[-1]]


def _hklf5_forms():
    """{name: (structure, BASF of the .ins, lines with the multiplier, extra lines of the .ins)}: the twin laws are not those of
    the lattice (beta = 97.5), so the components of a measurement have other spacings than its label.  With no BASF the fractions
    are fixed at 1/N."""
    s = hklf5_test.synth(d_min=1.0)
    sa = hklf5_test.synth("P 21 21 21", seed=6, d_min=1.0, anomalous=True, cell=(7.9, 6.4, 10.8, 90.0, 90.0, 90.0))

    def made(structure, laws, fractions, seed):
        return _solvent_hklf5(structure, hs.hklf5(structure, laws, fractions, noise=1.0, seed=seed)[0])

    forms = {
        "two domains": (s, [0.3], made(s, [LAW2], [0.3], 2), ()),
        "three domains": (s, [0.3, 0.2], made(s, [LAW2, LAW3], [0.3, 0.2], 3), ()),
        "no BASF": (s, None, made(s, [LAW2], [0.5], 4), ()),
        "restraint": (s, [0.3], made(s, [LAW2], [0.3], 6), ("DFIX 1.72 .02 O6 N7",)),
        "f'' P212121": (sa, [0.3], made(sa, [LAW2], [0.3], 7), ()),
    }
    # observations that are systematically absent (their label is a component at low angle, where the multiplier is small)
    groups = hs.absent_observation_groups(s, LAW2)
    scale_of = lambda b: 0.7 if abs(b) == 1 else 0.3
    forms["absent observations"] = (s, [0.3], _solvent_hklf5(s, hs.raw_lines(s, groups, scale_of, noise=1.0)), ())
    return forms


def _hklf5_agrees(tmp_path, form, ls):
    s, basf, lines, extra = _hklf5_forms()[form]
    ins = _hklf5_ins(tmp_path, s, basf, lines, extra, ls, "0.7 1" if not ls else "0.5 1.5")
    # (the Flack x and Parsons lines of a non-centrosymmetric group are named, as for a general twin: D-107)
    hklf5_test.assert_agrees(tmp_path, ins, lines, osf=False, table=bool(ls), basf_bound=2e-4, absolute=form.startswith("f''"))


def _hklf5_ins(tmp_path, s, basf, lines, extra, ls, swat, lists=("LIST 4",)):
    ins = hs.ins_for(s, ls=ls, basf=basf, lists=lists, extra_lines=("SWAT %s" % swat,) + tuple(extra))
    if not ls:
        ins = ins.replace("FVAR 1.0", "FVAR " + hklf5_test.osf_of(ins.replace("FVAR 1.0", "FVAR 1.0001"), lines, tmp_path))
    return ins


@pytest.mark.parametrize("ls", [0, 15])
@pytest.mark.parametrize("form", ["two domains", "three domains", "absent observations", "no BASF", "f'' P212121"])
def test_hklf5_data_with_swat_match_shelxl(tmp_path, form, ls):
    """The parameters with su (g, U and BASF), the listing, the .fcf of LIST 4 and the Most Disagreeable table."""
    _hklf5_agrees(tmp_path, form, ls)


@pytest.mark.slow
@pytest.mark.parametrize("ls", [0, 15])
def test_hklf5_data_with_swat_and_a_restraint_match_shelxl(tmp_path, ls):
    _hklf5_agrees(tmp_path, "restraint", ls)


@pytest.mark.parametrize("ls", [0, 15])
@pytest.mark.parametrize("form", ["two domains", "absent observations", "f'' P212121"])
def test_the_list_6_of_hklf5_data_with_swat_matches_shelxl(tmp_path, form, ls):
    s, basf, lines, extra = _hklf5_forms()[form]
    ins = _hklf5_ins(tmp_path, s, basf, lines, extra, ls, "0.7 1" if not ls else "0.5 1.5", lists=("LIST 6",))
    out = hklf5_fcf.listing_check.run_both(ins, "\n".join(lines) + "\n", tmp_path / "check", "cmp")
    report = fcf_check.compare(out["shelxl_fcf"], out["takanawa_fcf"], "cmp")
    assert out["shelxl_fcf"].strip() and hklf5_test.fcf_agrees(report), fcf_check.format_report(report)


@pytest.mark.parametrize("form", ["two domains", "three domains", "absent observations"])
def test_shelxl_applies_the_multiplier_of_the_label_to_the_whole_mixed_intensity(tmp_path, form):
    """What the data of these tests can tell apart: Fc^2 of shelxl's LIST 4 at L.S. 0 is A^2 of the label times the mixed
    intensity, not the sum of the components with A^2 of each one's own index, nor (where the observation is absent) A^2 of the
    index of the observation line."""
    s, basf, lines, extra = _hklf5_forms()[form]
    g, u = .7, 1.0
    ins = _hklf5_ins(tmp_path, s, basf, lines, extra, 0, "%g %g" % (g, u))
    out = hklf5_fcf.listing_check.run_both(ins, "\n".join(lines) + "\n", tmp_path / "check", "cmp")
    rows = fcf_check.read(out["shelxl_fcf"]).rows
    groups = _groups(lines)
    scales = [1 - sum(basf)] + list(basf)
    indices = [[tuple(int(line[i:i + 4]) for i in (0, 4, 8)) for line in group] for group in groups]
    batches = [[abs(int(line[28:].split()[0])) for line in group] for group in groups]
    # (a group all of whose lines are systematically absent has no row)
    kept = [k for k, group in enumerate(indices) if not all(hs.is_absent(s, h) for h in group)]
    indices, batches = [indices[k] for k in kept], [batches[k] for k in kept]
    assert len(rows) == len(indices)
    every = sorted({h for group in indices for h in group})
    f_sq = dict(zip(every, hs.intensities(s, every)))
    rules = {"label": [], "each component": [], "observation line": []}
    for group, batch in zip(indices, batches):
        mixed = sum(scales[b - 1] * f_sq[h] for h, b in zip(group, batch))
        rules["label"].append(_multiplier(s, _label(s, group), g, u, True) ** 2 * mixed)
        rules["observation line"].append(_multiplier(s, group[-1], g, u, True) ** 2 * mixed)
        rules["each component"].append(sum(scales[b - 1] * _multiplier(s, h, g, u, True) ** 2 * f_sq[h] for h, b in zip(group, batch)))
    # (in units of the sigma of the row: spec, section 2, asks for 0.05)
    worst = {name: max((abs(row.values["fc2"] - value) - 0.01) / row.values["sigma"] for row, value in zip(rows, values))
             for name, values in rules.items()}
    assert worst["label"] < 0.05 and worst["each component"] > 0.5, worst
    if form == "absent observations":
        assert worst["observation line"] > 1, worst


def test_cgls_with_hklf5_data_and_swat_reaches_the_same_values(tmp_path):
    """CGLS has no su: g, U, BASF and the scale factor of the .res after 300 cycles."""
    s, basf, lines, extra = _hklf5_forms()["two domains"]
    ins = _hklf5_ins(tmp_path, s, basf, lines, extra, 15, "0.5 1.5").replace("L.S. 15", "CGLS 300")
    hklf5_fcf.listing_check.run_both(ins, "\n".join(lines) + "\n", tmp_path / "check", "cmp")
    res = [(tmp_path / "check" / who / "cmp.res").read_text(encoding="latin-1") for who in ("shelxl", "takanawa")]
    (g1, u1), (g2, u2) = (_swat_line(text) for text in res)
    assert abs(g1 - g2) <= 1e-4 and abs(u1 - u2) <= 1e-3, (g1, u1, g2, u2)
    for keyword, bound in (("FVAR", 2e-5), ("BASF", 1e-4)):
        a, b = (float(next(line for line in text.splitlines() if line.startswith(keyword)).split()[1]) for text in res)
        assert abs(a - b) <= bound, (keyword, a, b)


@pytest.mark.slow
@pytest.mark.parametrize("name", ["2023215", "2022786"])
def test_a_cod_hklf5_structure_with_swat_matches_shelxl(tmp_path, name):
    """Real HKLF 5 data with riding H atoms: the measurements get the multiplier of g = 0.7, U = 1.5 of the index of
    their label, and the .res of the deposit a SWAT line."""
    deposit = cifref.read_deposit(hklf5_test.COD / (name + ".cif"))
    s = SimpleNamespace(xs=build.build(deposit.res_text).xray_structure)
    lines = [line for line in deposit.hkl_text.split("\n") if line.strip()] + ["   0   0   0    0.00    0.00"]

    def field(value):
        return next(text for text in (f % value for f in ("%8.2f", "%8.1f", "%7.0f.")) if len(text) == 8)

    multiplied = []
    for group in _groups(lines):
        a = _multiplier(s, _label(s, [tuple(int(line[i:i + 4]) for i in (0, 4, 8)) for line in group]), .7, 1.5)
        multiplied.extend(line[:12] + field(float(line[12:20]) * a * a) + line[20:] for line in group)
    ins = shelxl.edited(deposit.res_text, drop={"ACTA"}, ls_cycles=10).replace("\nFVAR", "\nSWAT 0.5 2\nFVAR", 1)
    hklf5_test.assert_agrees(tmp_path, ins, multiplied + [lines[-1]], name=name, osf=False)

