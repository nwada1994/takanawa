"""Comparisons of the general twins with shelxl: the adjustment inputs of step 28b, and the forms of 0.4.0 (docs/findings/twin.md)."""
from pathlib import Path
import dataclasses
import io
import re
import sys

import numpy as np

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'scripts/dev'))
import probe_twin_negative
import probe_twin_three
import probe_twin_general_refine
from takanawa import fcf, job
from takanawa.dev import compare, fcf_check, shelxl
from takanawa.shelx import insfile

pytestmark = [pytest.mark.shelxl,
              pytest.mark.skipif(shelxl.find() is None, reason='shelxl not installed')]


@pytest.mark.parametrize('variant', ['plain', 'fixed', 'sump', 'dfix', 'negative',
                                     'two_plain', 'two_fixed', 'two_sump'])
def test_adjustment_input_against_shelxl(tmp_path, variant):
    if variant == 'negative':
        ins, hkl = probe_twin_negative.make_input()
    elif variant.startswith('two_'):
        ins, hkl = probe_twin_general_refine.make_input(variant[4:])
    else:
        ins, hkl = probe_twin_three.make_input(variant)
    result = compare.compare(ins, hkl, tmp_path, mem='2g')
    assert not result.failures, compare.format_comparison(result)


@pytest.mark.parametrize('variant', ['two', 'three', 'negative'])
@pytest.mark.parametrize('code', [4, 6])
def test_general_twin_fcf_against_shelxl(tmp_path, variant, code):
    maker = {'two': probe_twin_general_refine.make_input,
             'three': probe_twin_three.make_input,
             'negative': probe_twin_negative.make_input}[variant]
    ins, hkl = maker()
    ins = ins.replace('HKLF 4', 'LIST %d\nHKLF 4' % code)
    (tmp_path / 'cmp.ins').write_text(ins)
    (tmp_path / 'cmp.hkl').write_text(hkl)
    result = shelxl.run(tmp_path, 'cmp', flags=('-t1',), mem='2g')
    assert result.returncode == 0
    refined = job.refine_files(tmp_path / 'cmp.ins', strict=True)
    document = fcf.document(refined.refinement, insfile.read(ins), 'cmp', code)
    reference = (tmp_path / 'cmp.fcf').read_text()
    report = fcf_check.compare(reference, fcf.write(document))
    assert report.ok, fcf_check.format_report(report)
    # the comparison must see an error in the two observed columns: one row with Fo^2 and
    # sigma ten times too large (review of step 28b: LIST 4 did not judge the two columns)
    index = max(range(len(document.reflections)),
                key=lambda i: abs(document.reflections[i].f_sq_meas))
    row = document.reflections[index]
    rows = list(document.reflections)
    rows[index] = dataclasses.replace(row, f_sq_meas=row.f_sq_meas * 10,
                                      f_sq_sigma=row.f_sq_sigma * 10)
    wrong = fcf_check.compare(reference, fcf.write(dataclasses.replace(document, reflections=rows)))
    assert not wrong.ok and wrong.fo2_over >= 1 and wrong.sigma_over >= 1, \
        fcf_check.format_report(wrong)


@pytest.mark.parametrize('variant,count', [('three', 2), ('negative', 3)])
def test_general_twin_cycle_listing_contains_each_basf(tmp_path, variant, count):
    ins, hkl = (probe_twin_three.make_input() if variant == 'three'
                else probe_twin_negative.make_input())
    (tmp_path / 'cmp.ins').write_text(ins)
    (tmp_path / 'cmp.hkl').write_text(hkl)
    result = shelxl.run(tmp_path, 'cmp', flags=('-t1',), mem='2g')
    assert result.returncode == 0
    reference = (tmp_path / 'cmp.lst').read_text(encoding='latin-1')
    job.run(tmp_path / 'cmp', threads=1, stream=io.StringIO())
    actual = (tmp_path / 'cmp.lst').read_text(encoding='latin-1')
    pattern = r'^\s*(\d+)\s+(\S+)\s+(\S+)\s+\S+\s+BASF\s+(\d+)\s*$'
    for text in (reference, actual):
        rows = re.findall(pattern, text, re.M)
        assert {int(row[3]) for row in rows} == set(range(1, count + 1))
        assert all(int(number) == int(component) + 1 for number, _, _, component in rows)


@pytest.mark.parametrize('variant', ['two', 'three', 'negative', 'inversion'])
def test_twin_extinction_against_shelxl(tmp_path, variant):
    """Converged twin and extinction refinements, including parameter rows."""
    import random
    import numpy as np
    from cctbx import xray
    from takanawa import fourier_data
    from takanawa.shelx import build

    from probe_twin_synth import case

    if variant == 'inversion':
        ins, hkl = case(79, .3, cycles=100)
        ins = ins.replace('TWIN\n', 'TWIN -1 0 0 0 -1 0 0 0 -1 2\n')
    else:
        maker = {'two': probe_twin_general_refine.make_input,
                 'three': probe_twin_three.make_input,
                 'negative': probe_twin_negative.make_input}[variant]
        ins, hkl = maker()
    ins = ins.replace('TWIN ', 'EXTI 0.005\nTWIN ')
    ins = ins.replace('L.S. 40', 'L.S. 100').replace('L.S. 60', 'L.S. 100')
    model = build.build(ins)
    xs = model.xray_structure
    indices = [tuple(int(line[i:i + 4]) for i in (0, 4, 8))
               for line in hkl.splitlines()[:-1]]
    unit = np.eye(3, dtype=int)
    exchange = np.array([[0, 1, 0], [1, 0, 0], [0, 0, -1]])
    rotation = np.array([[0, -1, 0], [1, -1, 0], [0, 0, 1]])
    laws = {'two': ((.7, unit), (.3, exchange)),
            'three': ((.55, unit), (.18, rotation), (.27, rotation @ rotation)),
            'negative': ((.4, unit), (.25, exchange), (.2, -unit), (.15, -exchange)),
            'inversion': ((.7, unit), (.3, -unit))}[variant]
    intensities = np.zeros(len(indices))
    for fraction, law in laws:
        factors, _ = fourier_data.structure_factors(
            [tuple(law @ h) for h in indices], xs.crystal_symmetry(), xs)
        intensities += fraction * np.abs(np.asarray(factors)) ** 2
    correction = xray.shelx_extinction_correction(xs.unit_cell(), model.wavelength, .01)
    intensities = np.asarray([value * correction.compute(h, value, False)[0]
                              for h, value in zip(indices, intensities)])
    intensities *= 3000 / max(intensities)
    rng = random.Random(79)
    lines = []
    for h, value in zip(indices, intensities):
        sigma = .03 * abs(value) + 2
        lines.append('%4d%4d%4d%8.2f%8.2f' % (*h, value + rng.gauss(0, sigma), sigma))
    lines.append('   0   0   0    0.00    0.00')
    report = compare.compare(ins, '\n'.join(lines) + '\n', tmp_path, mem='2g')
    assert not report.failures, compare.format_comparison(report)
    reference = (tmp_path / 'shelxl' / 'cmp.lst').read_text(encoding='latin-1')
    job.run(tmp_path / 'shelxl' / 'cmp', threads=1, stream=io.StringIO())
    actual = (tmp_path / 'shelxl' / 'cmp.lst').read_text(encoding='latin-1')
    count = len(laws) - 1
    pattern = r'^\s*(\d+)\s+\S+\s+\S+\s+\S+\s+(BASF\s+\d+|EXTI)\s*$'
    expected = [(str(i + 1), 'BASF %d' % i) for i in range(1, count + 1)]
    expected.append((str(count + 2), 'EXTI'))
    for text in (reference, actual):
        rows = [(number, ' '.join(name.split())) for number, name in re.findall(pattern, text, re.M)]
        assert rows and len(rows) % len(expected) == 0
        assert all(rows[i:i + len(expected)] == expected
                   for i in range(0, len(rows), len(expected)))


# ---- the general twins of 0.4.0: the laws, the groups and the numbers of components (docs/findings/twin.md, "0.4.0") ----------
#
# The inputs are made by tests/shelxl/twin_inputs.py (the cell keeps the law's metric, the data are the mixture of the components
# with noise, from a seed).  The seeds here were not used to find the rules (the rules were found on seed 11 and on single inputs): each
# input is counted for the rule it touches: the share of the reflections whose component indices are not equivalent to their own, the
# starting BASF and the true fractions between 0.1 and 0.5, and that the mutations of takanawa's reading (the transposed matrix, the
# order of the components, the sign of n) are not shelxl's.

sys.path.insert(0, str(Path(__file__).resolve().parent))
import twin_inputs as ti          # noqa: E402

# name: (space group, law, n, seed, fractions of all the components).  Polar groups have the origin along their axis free: the rows
# of that axis may differ by what D-127 and I-9 say (POLAR).
LAWS = {
    'pm1_two': ('P -1', (1, 0, 1, 0, -1, 0, 0, 0, -1), 2, 301, (0.6, 0.4)),
    'pm1_three': ('P -1', (0, -1, 0, 1, -1, 0, 0, 0, 1), 3, 302, (0.45, 0.25, 0.3)),
    'pm1_four': ('P -1', (0, -1, 0, 1, 0, 0, 0, 0, 1), 4, 303, (0.3, 0.2, 0.25, 0.25)),
    'p21c_two': ('P 1 21/c 1', (1, 0, 1, 0, -1, 0, 0, 0, -1), 2, 304, (0.55, 0.45)),
    'c2c_two': ('C 1 2/c 1', (1, 0, 1, 0, -1, 0, 0, 0, -1), 2, 305, (0.6, 0.4)),
    'p212121_neg4': ('P 21 21 21', (0, 1, 0, 1, 0, 0, 0, 0, -1), -4, 306, (0.4, 0.2, 0.2, 0.2)),
    'p212121_three': ('P 21 21 21', (0, 0, 1, 1, 0, 0, 0, 1, 0), 3, 307, (0.4, 0.3, 0.3)),
    'rm3_obrev': ('R -3 :H', (-1, 0, 0, 0, -1, 0, 0, 0, 1), 2, 308, (0.6, 0.4)),
    'p21_neg4': ('P 1 21 1', (1, 0, 0, 0, -1, 0, 0, 0, -1), -4, 309, (0.4, 0.2, 0.2, 0.2)),
    'p4_two': ('P 4', (0, 1, 0, 1, 0, 0, 0, 0, -1), 2, 310, (0.55, 0.45)),
    'p3_two': ('P 3', (0, 1, 0, 1, 0, 0, 0, 0, -1), 2, 311, (0.55, 0.45)),
    'r3_obrev': ('R 3 :H', (-1, 0, 0, 0, -1, 0, 0, 0, 1), 2, 312, (0.6, 0.4)),
}
POLAR = {'p21_neg4': 'y', 'p4_two': 'z', 'p3_two': 'z', 'r3_obrev': 'z'}
FAST = ['pm1_two', 'p21c_two', 'c2c_two', 'p212121_neg4', 'rm3_obrev']
SLOW = [name for name in LAWS if name not in FAST]


def _case(name, **kw):
    symbol, law, n, seed, fractions = LAWS[name]
    ins, hkl, info = ti.make(symbol, seed, law, n, fractions=list(fractions), cycles=kw.pop('cycles', 30), **kw)
    return ins, hkl, info, law, n


def _osf(tmp_path, ins, hkl):
    """The osf of the least squares of this input (an input with an osf of exactly 1.0 and L.S. 0 is named: shelxl estimates it)."""
    (tmp_path / 'osf.ins').write_text(ins)
    (tmp_path / 'osf.hkl').write_text(hkl)
    return round(job.refine_files(tmp_path / 'osf.ins', strict=True).refinement.fvar()[0], 5)


def _list4(tmp_path, ins, hkl, name='ls0', program='shelxl'):
    """name.fcf of LIST 4 at L.S. 0, from shelxl or takanawa (strict: the policy decides)."""
    folder = tmp_path / program
    folder.mkdir(exist_ok=True)
    text = re.sub(r'L\.S\. \d+', 'L.S. 0', ins).replace('HKLF 4', 'LIST 4\nHKLF 4')
    (folder / (name + '.ins')).write_text(text)
    (folder / (name + '.hkl')).write_text(hkl)
    if program == 'shelxl':
        assert shelxl.run(folder, name, flags=('-t1',), mem='2g').returncode == 0
        return (folder / (name + '.fcf')).read_text()
    refined = job.refine_files(folder / (name + '.ins'), strict=True)
    return fcf.write(fcf.document(refined.refinement, insfile.read(text), name, 4))


def _mutations(ins, law, n):
    """The inputs that read the twin otherwise: the transposed matrix, the reversed order of the BASF, the sign of n."""
    words = ' '.join('%g' % v for v in law)
    out = {}
    transposed = ' '.join('%g' % v for v in np.array(law).reshape(3, 3).T.flat)
    if transposed != words:
        out['transposed matrix'] = ins.replace('TWIN ' + words, 'TWIN ' + transposed)
    basf = re.search(r'BASF (.*)', ins).group(1).split()
    if len(set(basf)) > 1:
        out['reversed BASF'] = ins.replace('BASF ' + ' '.join(basf), 'BASF ' + ' '.join(reversed(basf)))
    if n < 0:
        out['the sign of n'] = re.sub(r'(TWIN [^\n]* )-(\d+)\n', r'\1\2\n', ins)
    return out


@pytest.mark.parametrize('name', FAST + [pytest.param(n, marks=pytest.mark.slow) for n in SLOW])
def test_the_intensities_of_the_components_are_shelxls(tmp_path, name):
    """L.S. 0 and LIST 4 at the starting BASF: the Fc^2 of every reflection.  The input touches the rule (counted), and each
    mutation of takanawa's reading is told from shelxl's."""
    ins, hkl, info, law, n = _case(name, cycles=2)
    different, absent, count = ti.component_overlap(ins, hkl, law, n)
    assert different > 0.5 and count > 300
    assert all(0.1 <= f <= 0.5 for f in info['fractions'][1:])      # (the BASF of the data)
    ins = ins.replace('FVAR 1.0', 'FVAR %.5f' % _osf(tmp_path, ins, hkl))
    reference = _list4(tmp_path, ins, hkl)
    report = fcf_check.compare(reference, _list4(tmp_path, ins, hkl, program='takanawa'))
    assert report.ok, fcf_check.format_report(report)
    for what, mutated in _mutations(ins, law, n).items():
        wrong = fcf_check.compare(reference, _list4(tmp_path, mutated, hkl, name='mutated', program='takanawa'))
        assert not wrong.ok and wrong.fc2_over > 0.5 * count, (what, fcf_check.format_report(wrong))


def _only_the_polar_axis(result, axis):
    """The rows of a polar space group outside the criteria are the coordinate along the polar axis and its su (D-127, I-9)."""
    pattern = re.compile(r'^\S+ %s( su)?$' % axis)
    return [row for row in result.failures if not pattern.match(row.item)]


@pytest.mark.parametrize('name', FAST + [pytest.param(n, marks=pytest.mark.slow) for n in SLOW])
def test_the_refinement_agrees_with_shelxl(tmp_path, name):
    ins, hkl, info, law, n = _case(name, cycles=30)
    result = compare.compare(ins, hkl, tmp_path, mem='2g')
    other = _only_the_polar_axis(result, POLAR[name]) if name in POLAR else result.failures
    assert not other, compare.format_comparison(result)
    names = {row.item for row in result.rows}
    assert 'BASF' in names or 'BASF 1' in names
    # (the BASF the data have: the starting values are 0.7 of them and 0.04)
    basf = next(row for row in result.rows if row.item in ('BASF', 'BASF 1'))
    assert abs(basf.shelxl - info['fractions'][1]) < 0.06
