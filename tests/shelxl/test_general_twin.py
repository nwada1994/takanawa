"""Adjustment comparisons through the guarded general-twin development path."""
from pathlib import Path
import dataclasses
import io
import re
import sys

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
    result = compare.compare(ins, hkl, tmp_path, mem='2g', experimental_twin=variant == 'dfix')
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
