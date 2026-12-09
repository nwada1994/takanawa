"""Inversion-twin refinement and output against SHELXL."""
from pathlib import Path
import re
import sys
import warnings

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'scripts/dev'))
from probe_twin_synth import case
from takanawa.dev import compare, fcf_check, listing_check, shelxl

import origin_synth

pytestmark = [pytest.mark.shelxl,
              pytest.mark.skipif(shelxl.find() is None, reason='shelxl not installed')]


@pytest.mark.parametrize('variant', ['refined', 'fixed', 'sump', 'dfix', 'sump_without_fvar'])
def test_refinement_agrees_with_shelxl(tmp_path, variant):
    ins, hkl = case(79, .3)
    if variant == 'fixed':
        ins = ins.replace('BASF 0.2\n', '')
    if variant == 'sump':
        ins = ins.replace('TWIN\n', 'SUMP 0.3 0.05 1 2\nTWIN\n')
    if variant == 'sump_without_fvar':
        # no FVAR line: BASF is FVAR 2 for shelxl, as the osf is 1 (review of step 28a)
        ins = ins.replace('FVAR 1.0\n', '').replace('TWIN\n', 'SUMP 0.3 0.05 1 2\nTWIN\n')
    if variant == 'dfix':
        ins = ins.replace('TWIN\n', 'DFIX 1.6 0.02 S1 O2\nTWIN\n')
    result = compare.compare(ins, hkl, tmp_path, mem='2g')
    assert not result.failures, compare.format_comparison(result)


def test_weighting_with_b_agrees_with_shelxl(tmp_path):
    """WGHT 0.05 0.5 (b not 0, so the b·P term is in the weights, with the twin's Fc^2 in P): the
    other inputs use WGHT 0.1 only (review of step 28a).  Also the WGHT line of the .res."""
    ins, hkl = case(79, .3)
    ins = ins.replace('FVAR 1.0\n', 'WGHT 0.05 0.5\nFVAR 1.0\n')
    result = compare.compare(ins, hkl, tmp_path, mem='2g')
    assert not result.failures, compare.format_comparison(result)
    lines = {who: [line.split() for line in (tmp_path / who / 'cmp.res').read_text().splitlines()
                   if line.startswith('WGHT')] for who in ('shelxl', 'takanawa')}
    assert lines['shelxl'] == lines['takanawa'], lines


def test_basf_comparison_uses_the_listed_cycle_su_with_damping(tmp_path):
    import io
    from takanawa import job

    ins, hkl = case(79, .3)
    ins = ins.replace('TWIN\n', 'DAMP 5 10\nTWIN\n')
    result = compare.compare(ins, hkl, tmp_path / 'compare', mem='2g')
    name = tmp_path / 'twin'
    name.with_suffix('.ins').write_text(ins)
    name.with_suffix('.hkl').write_text(hkl)
    job.run(name, threads=1, stream=io.StringIO())
    text = name.with_suffix('.lst').read_text(encoding='latin-1')
    lines = re.findall(r'^\s*\d+\s+\S+\s+(\S+)\s+\S+\s+BASF  1\s*$', text, re.M)
    row = next(row for row in result.rows if row.item == 'BASF su')
    assert lines
    assert abs(float(lines[-1]) - row.takanawa) <= 0.0000051


def test_basf_number_without_a_fvar_line_agrees_with_shelxl(tmp_path):
    """No FVAR line: the overall scale factor is parameter 1 for shelxl, so BASF is number 2 in
    the parameter table of the .lst (takanawa wrote 1 before the review of step 28a), and the
    'Mean shift/esd' line of BASF has shelxl's trailing blanks."""
    import io
    from takanawa import job

    ins, hkl = case(79, .3)
    ins = ins.replace('FVAR 1.0\n', '')
    assert 'FVAR' not in ins
    result = compare.compare(ins, hkl, tmp_path / 'compare', mem='2g')
    assert not result.failures, compare.format_comparison(result)
    name = tmp_path / 'run' / 'cmp'
    name.parent.mkdir()
    name.with_suffix('.ins').write_text(ins)
    name.with_suffix('.hkl').write_text(hkl)
    job.run(name, threads=1, stream=io.StringIO())
    texts = {'shelxl': (tmp_path / 'compare' / 'shelxl' / 'cmp.lst').read_text(encoding='latin-1'),
             'takanawa': name.with_suffix('.lst').read_text(encoding='latin-1')}
    for who, text in texts.items():
        rows = re.findall(r'^\s*(\d+)\s+\S+\s+\S+\s+\S+\s+BASF  1\s*$', text, re.M)
        assert rows and set(rows) == {'2'}, (who, rows[:2])
        shifts = [line for line in text.splitlines() if ' for BASF' in line]
        assert shifts and all(line.endswith(' for BASF  1       ') for line in shifts), (who, shifts[:2])


@pytest.mark.parametrize('code', [4, 6])
def test_fcf_agrees_with_shelxl(tmp_path, code):
    ins, hkl = case(79, .3)
    ins = ins.replace('HKLF 4', 'LIST %d\nHKLF 4' % code)
    output = listing_check.run_both(ins, hkl, tmp_path, 'twin')
    report = fcf_check.compare(output['shelxl_fcf'], output['takanawa_fcf'], 'twin')
    assert report.header == [] and report.same_reflections, fcf_check.format_report(report)
    assert report.fc2_over == report.phase_over == 0, fcf_check.format_report(report)
    assert report.fo2_over == report.sigma_over == 0, fcf_check.format_report(report)


def test_twin_map_warns_in_listing_and_stdout(tmp_path):
    import io
    from takanawa import job

    ins, hkl = case(79, .3)
    ins = ins.replace('TWIN\n', 'FMAP 2\nPLAN 20\nTWIN\n')
    name = tmp_path / 'twin_map'
    name.with_suffix('.ins').write_text(ins)
    name.with_suffix('.hkl').write_text(hkl)
    output = io.StringIO()
    job.run(name, threads=1, stream=output)
    warning = 'Twin difference Fourier map, R1 and Q peaks may differ from SHELXL'
    assert warning in output.getvalue()
    assert warning in name.with_suffix('.lst').read_text(encoding='latin-1')
    assert 'Highest difference peak' in name.with_suffix('.res').read_text()


# ---- a large BASF with a heavy atom, along the polar axis of P2(1) and Cc (step R-4) ---------------------------------------
#
# The polar space groups fix the origin by a row of the normal matrix (docs/findings/origin-rows.md); with anomalous scattering
# of Br the twin fraction is well determined and the su of the heavy atom along the polar axis is small (6e-5 in P2(1), 3e-5 in
# Cc for shelxl).  takanawa's row anchors the heavy atom less than shelxl's: its su is larger by up to the sizes listed (spec I-9,
# D-127); the coordinates, BASF and the rest agree.  The structures start from shelxl's own converged structure.

D127 = "D-127: the row of the origin is shelxl's up to the weights of the heavy atoms (su along a polar direction)"
BASF_CASES = {
    "P2(1), BASF 0.35": (("P 1 21 1", 1, 0.35), [(r"^BR1 y su$", D127, 7)]),
    "P2(1), BASF 0.45": (("P 1 21 1", 2, 0.45), [(r"^BR1 y su$", D127, 11)]),
    "Cc, BASF 0.40": (("C 1 c 1", 3, 0.40), [(r"^BR1 [xz] su$", D127, 30), (r"^(S4|S5|O7) [xz] su$", D127, 4)]),
}


@pytest.mark.parametrize("name", list(BASF_CASES))
def test_a_large_basf_with_a_heavy_atom_in_a_polar_space_group_agrees_with_shelxl(tmp_path, name):
    (symbol, seed, fraction), known = BASF_CASES[name]
    ins, hkl = origin_synth.twin_case(symbol, seed, fraction)
    start = origin_synth.converged(ins, hkl, tmp_path / "pre")
    result = compare.compare(start, hkl, tmp_path / "compare", name="cmp", mem="2g")
    rows, unused = origin_synth.unexpected(result, known)
    assert rows == [], compare.format_comparison(result)
    basf = next(row for row in result.rows if row.item == "BASF")
    assert abs(basf.shelxl - fraction) < 0.05 and basf.ok, compare.format_comparison(result)
    for pattern, reason, _ in unused:
        warnings.warn("%s: no longer differs: %s (%s); take it out of KNOWN" % (name, pattern, reason))
