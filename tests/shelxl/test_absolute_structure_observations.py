"""Observed SHELXL absolute-structure output in synthetic structures."""
from pathlib import Path
import sys

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'scripts/dev'))
from probe_twin_synth import case
from takanawa.dev import shelxl

pytestmark = [pytest.mark.shelxl,
              pytest.mark.skipif(shelxl.find() is None, reason='shelxl not installed')]


def assert_classical_boundary(out, expected):
    import re

    pattern = re.compile(r' Flack x =\s*([-\d.]+)\((\d+)\) by classical fit to all intensities')
    values = []
    for program in ('shelxl', 'takanawa'):
        stdout, lst = out[program]
        sm, lm = pattern.search(stdout), pattern.search(lst)
        assert sm and lm and sm.group(0) == lm.group(0)
        values.append((float(lm.group(1)), int(lm.group(2))))
    assert values[0] == expected
    assert abs(values[0][0] - values[1][0]) < values[0][1] * 0.001 * 0.05 + 0.001
    assert abs(values[0][1] - values[1][1]) <= 1
    return values


@pytest.mark.parametrize('variant,flack,merged', [
    ('ordinary', True, False), ('merg3', False, True), ('merg4', False, True),
    ('inversion_twin', False, False), ('general_twin', True, False),
    ('no_dispersion', False, False), ('weak_dispersion', True, False),
    ('general_twin_four', False, False), ('noncentric_ls1', True, False),
])
def test_shelxl_output_conditions(tmp_path, variant, flack, merged):
    ins, hkl = case(79, 0, cycles=0)
    ins = ins.replace('TWIN\nBASF 0.2\n', '')
    if variant.startswith('merg'):
        ins = ins.replace('HKLF 4', 'MERG %s\nHKLF 4' % variant[-1])
    if variant == 'inversion_twin':
        ins = ins.replace('FVAR 1.0', 'TWIN\nBASF 0.2\nFVAR 1.0')
    if variant == 'general_twin':
        ins = ins.replace('6.308 8.146 6.466', '6.308 6.308 6.466')
        ins = ins.replace('FVAR 1.0', 'TWIN 0 1 0 1 0 0 0 0 -1\nBASF 0.2\nFVAR 1.0')
    if variant == 'general_twin_four':
        ins = ins.replace('6.308 8.146 6.466', '6.308 6.308 6.466')
        ins = ins.replace('FVAR 1.0', 'TWIN 0 1 0 1 0 0 0 0 -1 -4\nBASF 0.2 0.1 0.1\nFVAR 1.0')
    if variant == 'noncentric_ls1':
        ins = ins.replace('L.S. 0', 'L.S. 1')
    if variant in ('no_dispersion', 'weak_dispersion'):
        dispersion = '0' if variant == 'no_dispersion' else '0.001'
        ins = ins.replace('DISP $S 0.3 0.8 0', 'DISP $S 0.3 %s 0' % dispersion)
    (tmp_path / 'x.ins').write_text(ins)
    (tmp_path / 'x.hkl').write_text(hkl)
    result = shelxl.run(tmp_path, 'x', flags=('-t1',), mem='2g', timeout=180)
    assert result.returncode == 0
    text = (tmp_path / 'x.lst').read_text(encoding='latin-1')
    assert ('by classical fit to all intensities' in text) == flack
    assert ("selected quotients (Parsons' method)" in text) == flack
    assert ('Friedel opposites merged' in text) == merged
    if variant == 'weak_dispersion':
        assert 'Absolute structure cannot be determined reliably' in text


@pytest.mark.parametrize('variant,merged', [('centric', True), ('merg3', True),
                                            ('noncentric', False)])
def test_friedel_line_matches_shelxl_and_precedes_memory(tmp_path, variant, merged):
    from takanawa.dev import listing_check

    ins, hkl = case(79, 0, cycles=0, symbol='P -1' if variant == 'centric' else 'P 21 21 21')
    ins = ins.replace('TWIN\nBASF 0.2\n', '')
    if variant == 'merg3':
        ins = ins.replace('HKLF 4', 'MERG 3\nHKLF 4')
    out = listing_check.run_both(ins, hkl, tmp_path, 'x')
    lines = {}
    for program in ('shelxl', 'takanawa'):
        stdout, lst = out[program]
        assert 'Friedel opposites' not in stdout
        all_lines = lst.splitlines()
        matching = [(i, line) for i, line in enumerate(all_lines) if 'Friedel opposites' in line]
        assert len(matching) == 1
        i, lines[program] = matching[0]
        assert lines[program].endswith('Friedel opposites ' + ('merged' if merged else 'not merged'))
        assert next(line for line in all_lines[i + 1:] if line.strip()).lstrip().startswith(
            'Maximum memory for data reduction')
    assert lines['shelxl'] == lines['takanawa']


def test_unpaired_friedel_observation_and_merging_line(tmp_path):
    from takanawa import reflections
    from takanawa.dev import listing_check
    from takanawa.shelx import build

    ins, hkl = case(79, 0, cycles=0)
    ins = ins.replace('TWIN\nBASF 0.2\n', '')
    xs = build.build(ins).xray_structure
    raw = reflections.read_hklf4(hkl, xs.crystal_symmetry())
    _, matches = raw.map_to_asu().match_bijvoet_mates()
    dropped = {tuple(raw.indices()[j]) for _, j in matches.pairs()}
    hkl = '\n'.join(line for line in hkl.splitlines()
                    if tuple(int(line[i:i+4]) for i in (0, 4, 8)) not in dropped) + '\n'
    out = listing_check.run_both(ins, hkl, tmp_path, 'x')
    shelxl_lst, actual_lst = out['shelxl'][1], out['takanawa'][1]
    assert 'No quotients, so Flack x determined by classical fit to all intensities' in shelxl_lst
    assert 'by classical fit to all intensities' in shelxl_lst
    expected = next(line for line in shelxl_lst.splitlines() if 'Friedel opposites' in line)
    actual = next(line for line in actual_lst.splitlines() if 'Friedel opposites' in line)
    assert expected == actual and actual.endswith('Friedel opposites not merged')
    assert_classical_boundary(out, (-0.004, 34))


def test_weak_dispersion_classical_printing_limits_match_shelxl(tmp_path):
    from takanawa import job
    from takanawa.absolute_structure import ordinary
    from takanawa.dev import listing_check

    ins, hkl = case(79, 0, cycles=0)
    ins = ins.replace('TWIN\nBASF 0.2\n', '').replace('DISP $S 0.3 0.8 0', 'DISP $S 0.3 0.001 0')
    out = listing_check.run_both(ins, hkl, tmp_path, 'x')
    values = assert_classical_boundary(out, (-99.999, 999))
    assert values[1] == (-99.999, 999)
    raw_x, raw_su = ordinary(job.refine_files(tmp_path / 'takanawa/x.ins').refinement).classical
    assert raw_x < -99.999 and raw_su > 1.0


@pytest.mark.parametrize('seed,cycles,osf', [
    (79, 0, 1.0), (73, 0, 1.0), (81, 0, 1.0), (79, 1, 1.0),
    (73, 1, 1.0), (79, 2, 1.0), (79, 0, 0.8), (73, 0, 0.8),
])
def test_classical_fit_printing_agrees_within_one_su_digit(tmp_path, seed, cycles, osf):
    import re
    from takanawa.dev import listing_check

    ins, hkl = case(seed, 0, cycles=cycles)
    ins = ins.replace('TWIN\nBASF 0.2\n', '').replace('FVAR 1.0', 'FVAR %s' % osf)
    out = listing_check.run_both(ins, hkl, tmp_path, 'x')
    pattern = re.compile(r' Flack x =\s*([-\d.]+)\((\d+)\) by classical fit to all intensities')
    values = []
    for program in ('shelxl', 'takanawa'):
        stdout, lst = out[program]
        sm, lm = pattern.search(stdout), pattern.search(lst)
        assert sm and lm and sm.group(0) == lm.group(0)
        assert lst.index(' R1 = ') < lm.start()
        values.append((float(lm.group(1)), int(lm.group(2))))
    assert abs(values[0][0] - values[1][0]) < values[0][1] * 0.001 * 0.05 + 0.001
    assert abs(values[0][1] - values[1][1]) <= 1


@pytest.mark.parametrize('seed,cycles', [(79, 0), (73, 0), (73, 1)])
def test_swat_classical_within_one_su_digit(tmp_path, seed, cycles):
    import re
    from takanawa.dev import listing_check

    ins, hkl = case(seed, 0, cycles=cycles)
    ins = ins.replace('TWIN\nBASF 0.2\n', '').replace('FVAR 1.0', 'SWAT 0.2 3\nFVAR ' + ('0.8' if cycles == 0 else '1.0'))
    out = listing_check.run_both(ins, hkl, tmp_path, 'x')
    pattern = re.compile(r' Flack x =\s*([-\d.]+)\((\d+)\) by classical fit to all intensities')
    matches = [pattern.search(out[name][1]) for name in ('shelxl', 'takanawa')]
    assert all(matches)
    assert abs(float(matches[0].group(1)) - float(matches[1].group(1))) < int(matches[0].group(2)) * 0.001 * 0.05 + 0.001
    assert abs(int(matches[0].group(2)) - int(matches[1].group(2))) <= 1


@pytest.mark.parametrize('seed,cycles', [(79, 0), (73, 0), (79, 1), (73, 1)])
def test_exti_classical_output_uses_corrected_endpoints(tmp_path, seed, cycles):
    import re
    from takanawa.dev import listing_check

    ins, hkl = case(seed, 0, cycles=cycles)
    ins = ins.replace('TWIN\nBASF 0.2\n', '').replace('FVAR 1.0', 'EXTI 0.02\nFVAR ' + ('0.8' if cycles == 0 else '1.0'))
    out = listing_check.run_both(ins, hkl, tmp_path, 'x')
    pattern = re.compile(r' Flack x =\s*([-\d.]+)\((\d+)\) by classical fit to all intensities')
    values = []
    for program in ('shelxl', 'takanawa'):
        stdout, lst = out[program]
        sm, lm = pattern.search(stdout), pattern.search(lst)
        assert sm and lm and sm.group(0) == lm.group(0)
        assert lst.index(' R1 = ') < lm.start()
        values.append((float(lm.group(1)), int(lm.group(2))))
    assert abs(values[0][0] - values[1][0]) < values[0][1] * 0.001 * 0.05 + 0.001
    assert abs(values[0][1] - values[1][1]) <= 1
    assert 'classical absolute-structure x and su are not verified' not in out['takanawa'][1]


@pytest.mark.parametrize('variant,quotient_warning,pair_warning', [
    ('intermediate_dispersion', None, False),
    ('all_pairs_high_sigma', 'Only 0 quotients: too few to estimate Flack x by Parsons\' method', False),
    ('one_strong_pair', 'Only 1 quotients: too few to estimate Flack x by Parsons\' method', True),
])
def test_coarse_warning_observations(tmp_path, variant, quotient_warning, pair_warning):
    from probe_absolute_warnings import warning_cases

    _, ins, hkl = next(case for case in warning_cases() if case[0] == variant)
    (tmp_path / 'x.ins').write_text(ins)
    (tmp_path / 'x.hkl').write_text(hkl)
    result = shelxl.run(tmp_path, 'x', flags=('-t1',), mem='2g', timeout=180)
    assert result.returncode == 0
    lst = (tmp_path / 'x.lst').read_text(encoding='latin-1')
    for text in (result.stdout, lst):
        assert 'Absolute structure cannot be determined reliably' not in text
        assert ('Warning: too few Friedel pairs to determine Flack parameter reliably' in text) == pair_warning
        assert ('too few to estimate Flack x by Parsons\' method' in text) == bool(quotient_warning)
        if quotient_warning:
            assert quotient_warning in text
        else:
            assert '-9.379(446)' in text


@pytest.mark.parametrize('name,expected', [
    ('x 0, su .03', None), ('x .3, su .01', 'Possible inversion twin'), ('x .5, su .01', 'Possible inversion twin'),
    ('x .5, su .1', 'cannot be determined reliably'), ('x 1, su .03', 'probably wrong'), ('x .85, su .2', 'probably wrong'),
    ('9 quotients', None), ('10 quotients', None), ('0 pairs', None)])
def test_both_values_and_the_remarks_on_made_up_data_are_those_of_shelxl(tmp_path, name, expected):
    """Data with the part x of the other hand (scripts/dev/probe_parsons_weights.py): every line from the first value of x to the next
    section of name.lst, and the lines of the standard output."""
    import sys
    from pathlib import Path

    sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'scripts/dev'))
    import probe_parsons_weights as probe
    from takanawa.dev import listing_check

    if 'quotients' in name:
        data = probe.strong_pairs(int(name.split()[0]))
    else:
        words = name.replace(',', '').split()
        data = probe.mixture(*((float(words[1]), float(words[3])) if words[0] == 'x' else (0.0, 0.03)))
    hkl = probe.hkl_text(*data)
    if name == '0 pairs':
        lines = hkl.splitlines(keepends=True)
        hkl = ''.join(lines[:-1:2] + lines[-1:])
    out = listing_check.run_both(probe.ins_text(probe.MIXTURE_FDP), hkl, tmp_path, 'x')
    report = listing_check.check(out['shelxl'][0], out['shelxl'][1], out['takanawa'][0], out['takanawa'][1])
    differing = [p for p in report.pairs if p.kind in listing_check.ABSOLUTE and not (p.layout_ok and p.values_ok)]
    remark = 'Classical Flack determination preferred because s.u. lower'
    if 'quotients' in name:
        # (data without noise: the su of the classical value is that of the rounding of the file)
        differing = [p for p in differing if p.kind != 'Flack x']
        if shelxl.x86():
            # both su are 0 in the printed digits and which of them is the lower is the noise of the arithmetic (0.003 against 0.000 in the
            # arm64 SHELXL, which so prefers Parsons' value without a remark): the x86_64 one prefers the classical value and says so
            differing = [p for p in differing if not (p.kind == 'classical preferred' and remark in p.shelxl and not p.takanawa)
                         and not (p.kind == 'absolute structure block' and p.shelxl.replace(' | ** ' + remark + ' **', '') == p.takanawa)]
    missing = set(report.missing) & set(listing_check.ABSOLUTE)
    if 'quotients' in name and shelxl.x86():
        missing -= {'classical preferred'}
    assert not differing and not missing, differing
    assert not set(report.extra) & set(listing_check.ABSOLUTE), report.extra
    block = listing_check.absolute_block(out['shelxl'][1])
    if 'quotients' in name and shelxl.x86():
        block = [line for line in block if remark not in line]
    assert len(block) >= 2 and (any(expected in line for line in block) if expected else len(block) == 2), block
