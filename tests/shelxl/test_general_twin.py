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
from takanawa import fcf, fourier_data, job, twin as twin_module
from takanawa.dev import compare, fcf_check, shelxl
from takanawa.shelx import insfile, policy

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
    'p212121_neg4': ('P 21 21 21', (0, 1, 0, 1, 0, 0, 0, 0, -1), -4, 306, (0.4, 0.25, 0.2, 0.15)),
    'p212121_two': ('P 21 21 21', (0, 1, 0, 1, 0, 0, 0, 0, -1), 2, 313, (0.6, 0.4)),
    'p212121_three': ('P 21 21 21', (0, 0, 1, 1, 0, 0, 0, 1, 0), 3, 307, (0.4, 0.25, 0.35)),
    'rm3_obrev': ('R -3 :H', (-1, 0, 0, 0, -1, 0, 0, 0, 1), 2, 308, (0.6, 0.4)),
    'p21_neg4': ('P 1 21 1', (1, 0, 0, 0, -1, 0, 0, 0, -1), -4, 309, (0.4, 0.15, 0.25, 0.2)),
    'p4_two': ('P 4', (0, 1, 0, 1, 0, 0, 0, 0, -1), 2, 310, (0.55, 0.45)),
    'p3_two': ('P 3', (0, 1, 0, 1, 0, 0, 0, 0, -1), 2, 311, (0.55, 0.45)),
    'r3_obrev': ('R 3 :H', (-1, 0, 0, 0, -1, 0, 0, 0, 1), 2, 312, (0.6, 0.4)),
}
POLAR = {'p21_neg4': 'y', 'p4_two': 'z', 'p3_two': 'z', 'r3_obrev': 'z'}
# (the tests that the plain `pytest` runs: one or two of each kind, the rest are slow)
FAST = ['p21c_two', 'c2c_two']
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


def _list4(tmp_path, ins, hkl, name='ls0', program='shelxl', strict=True):
    """name.fcf of LIST 4 at L.S. 0, from shelxl or takanawa (strict: the policy decides)."""
    folder = tmp_path / program
    folder.mkdir(exist_ok=True)
    text = re.sub(r'L\.S\. \d+', 'L.S. 0', ins).replace('HKLF 4', 'LIST 4\nHKLF 4')
    (folder / (name + '.ins')).write_text(text)
    (folder / (name + '.hkl')).write_text(hkl)
    if program == 'shelxl':
        assert shelxl.run(folder, name, flags=('-t1',), mem='2g').returncode == 0
        return (folder / (name + '.fcf')).read_text()
    refined = job.refine_files(folder / (name + '.ins'), strict=strict, experimental_twin=not strict)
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
    assert different > 0.5 and count > 100
    assert all(0.1 <= f <= 0.5 for f in info['fractions'][1:])      # (the BASF of the data)
    ins = ins.replace('FVAR 1.0', 'FVAR %.5f' % _osf(tmp_path, ins, hkl))
    reference = _list4(tmp_path, ins, hkl)
    report = fcf_check.compare(reference, _list4(tmp_path, ins, hkl, program='takanawa'))
    assert report.ok, fcf_check.format_report(report)
    for what, mutated in _mutations(ins, law, n).items():
        wrong = fcf_check.compare(reference, _list4(tmp_path, mutated, hkl, name='mutated', program='takanawa', strict=False))
        assert not wrong.ok and wrong.fc2_over > 0.1 * count, (what, fcf_check.format_report(wrong))


def _display_level(row):
    """A row outside the criteria by the last printed digit only (spec §2: the rounding of the printed digit): a number printed with d
    decimals that differs by at most 1.5 units of the last, and R1, wR2 and GooF that differ by one unit of the last digit (the
    ranges of the criteria of wR2 and GooF are the printed values less and plus the fluctuation of shelxl's own digits)."""
    try:
        shelxl_value, takanawa_value = float(row.shelxl), float(row.takanawa)
    except (TypeError, ValueError):
        return False
    match = re.match(r'(\d+) digits', str(row.tolerance))
    if match:
        return abs(shelxl_value - takanawa_value) <= 1.5 * 10.0 ** -int(match.group(1))
    if row.item in ('R1(Fo>4sig)', 'R1(all)', 'wR2'):
        return abs(shelxl_value - takanawa_value) <= 1.1e-4
    if row.item in ('GooF', 'Restrained GooF'):
        return abs(shelxl_value - takanawa_value) <= 1.1e-3
    return False


def _outside(result, axis=None, allowed=4):
    """The rows outside the criteria that are not the polar axis of a polar group (`axis`, D-127 and I-9) and not a last printed digit
    (at most `allowed` of them: the list of the rest is what the test asserts to be empty)."""
    rows = [row for row in result.failures if not (axis and re.match(r'^\S+ %s( su)?$' % axis, row.item))]
    shown = [row for row in rows if _display_level(row)]
    assert len(shown) <= allowed, compare.format_comparison(result)
    return [row for row in rows if row not in shown]


def test_a_matrix_of_four_decimals_whose_indices_are_a_ten_thousandth_from_a_half_agrees_with_shelxl(tmp_path):
    """`0.1667` x 3 = 0.5001: the index is a ten-thousandth from a half, beyond what shelxl's single precision errs by (5e-6, 1.4e-5, 3.0e-5 and
    4.8e-5 for indices up to 10, 30, 60 and 100), so it is rounded away from zero in both programs and the input is not stopped as a tie
    (twin.TIE_DISTANCE is 1e-5, for matrices of four decimals at most).  P-1, L.S. 5."""
    from takanawa import twin
    matrix = (1, 0, 0, 0, 1, 0, 0.1667, 0, 1)
    cell = ti.groups_synth.make('P -1', 501, special=False)[0]
    ins, hkl, _ = ti.make('P -1', 501, matrix, 2, fractions=[0.6, 0.4], cycles=5, cell=cell)
    h = np.array([[int(line[i:i + 4]) for i in (0, 4, 8)] for line in hkl.splitlines()[:-1]])
    near = twin.component_indices(h, np.array(matrix, dtype=float).reshape(3, 3))[1]
    assert np.count_nonzero(np.abs(np.abs(near - np.floor(near)) - 0.5) < 1.5e-4) > 10        # (indices that are 1e-4 from a half are in the data)
    assert twin.noisy_ties(h, [np.array(matrix, dtype=float).reshape(3, 3)]) == 0
    result = compare.compare(ins, hkl, tmp_path, mem='2g')
    assert not _outside(result), compare.format_comparison(result)


@pytest.mark.parametrize('name', FAST + [pytest.param(n, marks=pytest.mark.slow) for n in SLOW])
def test_the_refinement_agrees_with_shelxl(tmp_path, name):
    ins, hkl, info, law, n = _case(name, cycles=30)
    result = compare.compare(ins, hkl, tmp_path, mem='2g')
    other = _outside(result, POLAR.get(name))
    assert not other, compare.format_comparison(result)
    names = {row.item for row in result.rows}
    assert 'BASF' in names or 'BASF 1' in names
    # (the BASF the data have: the starting values are 0.7 of them and 0.04)
    basf = next(row for row in result.rows if row.item in ('BASF', 'BASF 1'))
    if n > 0:       # (the components of a negative n are correlated: the first BASF is the Friedel opposite of the second component)
        assert abs(basf.shelxl - info['fractions'][1]) < 0.06


# ---- the instructions that go with a general twin ----------------------------------------------------------------------------

# (a non-polar group of each kind: three components in P-1, two in C2/c with the lines that the centring extinguishes, four components with
# the Friedel opposites in P2(1)2(1)2(1)); the data are made from the model that has the instruction (an occupancy of 0.6 for `occ`
# and `part`), and the restraints have the targets that the made-up structure has
INSTRUCTION_CASES = ['pm1_three', 'c2c_two', 'p212121_neg4']


FAST_INSTRUCTIONS = [('dfix', 'pm1_three')]


# (the cell of the C2/c input is too small for a chiral centre with three neighbours that no other atom touches)
NO_ROOM = {('chiv', 'c2c_two')}


@pytest.mark.parametrize('instruction, name', [pytest.param(i, n, marks=() if (i, n) in FAST_INSTRUCTIONS else pytest.mark.slow)
                                               for i in ti.INSTRUCTIONS if i != 'plain' for n in INSTRUCTION_CASES if (i, n) not in NO_ROOM])
def test_the_instructions_that_the_inversion_twin_takes_agree_with_shelxl(tmp_path, name, instruction):
    symbol, law, n, seed, fractions = LAWS[name]
    ins, hkl, _ = ti.make(symbol, seed, law, n, fractions=list(fractions), cycles=20,
                          modify=lambda text: ti.with_instruction(text, instruction, n))
    result = compare.compare(ins, hkl, tmp_path, mem='2g')
    assert not _outside(result), compare.format_comparison(result)


@pytest.mark.parametrize('name', [pytest.param('c2c_two'), pytest.param('pm1_three', marks=pytest.mark.slow)])
@pytest.mark.parametrize('extra', [pytest.param('', id='plain'), pytest.param('EXTI 0.002', id='exti', marks=pytest.mark.slow),
                                   pytest.param('FMAP 2\nPLAN 8', id='fmap', marks=pytest.mark.slow)])
def test_l_s_0_agrees_with_shelxl(tmp_path, name, extra):
    """L.S. 0 with an osf that shelxl does not estimate (an osf of exactly 1.0 is named): R1, wR2, GooF, the numbers of reflections
    and the parameters."""
    symbol, law, n, seed, fractions = LAWS[name]
    ins, hkl, _ = ti.make(symbol, seed, law, n, fractions=list(fractions), cycles=20)
    osf = _osf(tmp_path, ins, hkl)
    text = re.sub(r'L\.S\. \d+', 'L.S. 0', ins).replace('FVAR 1.0', (extra + '\n' if extra else '') + 'FVAR %.5f' % osf)
    result = compare.compare(text, hkl, tmp_path / 'compare', mem='2g')
    assert not _outside(result), compare.format_comparison(result)
    assert any('estimates it' in e for e in policy.check(insfile.read(re.sub(r'L\.S\. \d+', 'L.S. 0', ins))).errors)
    assert not policy.check(insfile.read(text)).errors


@pytest.mark.parametrize('name, start', [('p212121_two', '-0.2'), ('p212121_two', '1.5'), ('pm1_three', '0.6 0.6'),
                                         ('p212121_neg4', '0.4 0.4 0.4'), ('pm1_three', '-0.1 0.3')])
@pytest.mark.slow
def test_the_starting_values_of_basf_outside_zero_to_one_agree_with_shelxl(tmp_path, name, start):
    """A starting value below 0 or above 1, and a sum above 1, are taken (the refinement goes to the same values): -0.2 to 1.5."""
    symbol, law, n, seed, fractions = LAWS[name]
    ins, hkl, _ = ti.make(symbol, seed, law, n, fractions=list(fractions), cycles=40)
    ins = re.sub(r'BASF .*', 'BASF ' + start, ins)
    result = compare.compare(ins, hkl, tmp_path, mem='2g')
    assert not _outside(result), compare.format_comparison(result)


@pytest.mark.parametrize('name', ['p21c_two', 'p212121_neg4', 'pm1_three'])
@pytest.mark.slow
def test_fixed_fractions_agree_with_shelxl(tmp_path, name):
    """No BASF: the components share the fractions equally and none of them is a parameter; su counts the reflections of the union of
    the components (docs/findings/twin.md)."""
    symbol, law, n, seed, fractions = LAWS[name]
    ins, hkl, _ = ti.make(symbol, seed, law, n, fractions=[1 / abs(n)] * abs(n), cycles=30, fixed=True)
    assert 'BASF' not in ins
    result = compare.compare(ins, hkl, tmp_path, mem='2g')
    assert not _outside(result), compare.format_comparison(result)


@pytest.mark.parametrize('name', [pytest.param('c2c_two'), pytest.param('pm1_three', marks=pytest.mark.slow),
                                  pytest.param('p212121_neg4', marks=pytest.mark.slow)])
def test_the_difference_map_of_a_general_twin_is_shelxls(tmp_path, name):
    """A model that lacks an atom: the 20 Q peaks, the highest peak, the deepest hole and the R1 after merging are shelxl's, and
    takanawa writes no warning that the map may differ."""
    from takanawa.dev import fourier_check
    from takanawa.shelx import build
    symbol, law, n, seed, fractions = LAWS[name]
    ins, hkl, _, = ti.make(symbol, seed, law, n, fractions=list(fractions), cycles=6, omit_atom=3)
    ins = ins.replace('FVAR 1.0', 'FMAP 2\nPLAN 20\nFVAR 1.0', 1)
    result = compare.compare(ins, hkl, tmp_path, mem='2g')
    assert not _outside(result), compare.format_comparison(result)
    shelxl_res = (tmp_path / 'shelxl' / 'cmp.res').read_text(encoding='latin-1')
    takanawa_res = (tmp_path / 'takanawa' / 'cmp.res').read_text(encoding='latin-1')
    xs = build.build((tmp_path / 'takanawa' / 'cmp.ins').read_text()).xray_structure
    peaks = fourier_check.compare_peak_lists(fourier_check.q_lines(shelxl_res), fourier_check.q_lines(takanawa_res), xs, count=20)
    assert len(peaks.pairs) >= 19 and not peaks.misordered and peaks.max_d_height <= 0.02, fourier_check.format_list(name, peaks)
    assert fourier_check.rem_peak(shelxl_res) == fourier_check.rem_peak(takanawa_res)
    job.run(tmp_path / 'takanawa' / 'cmp', threads=1, stream=(out := io.StringIO()))
    assert 'Twin difference Fourier map' not in out.getvalue()


# ---- matrices with numbers that are not integers ----------------------------------------------------------------------------------

NONINTEGER = {
    # the component's indices are the nearest integers, the extinction is tested before the rounding (ties: x.5), and the matrix is
    # used once (n = 2, -4); the numbers x.5 only: the other fractions on a plane of the absences are named (below)
    'ties_p212121': ('P 21 21 21', (0.5, 0, 0, 0, 1, 0, 0, 0, -1), 2),
    'ties_p21c': ('P 1 21/c 1', (-1, 0, 0, 0, -1, 0, 0.5, 0, 1), 2),
    'ties_c2c': ('C 1 2/c 1', (-1, 0, 0, 0, -1, 0, 0.5, 0, 1), 2),
    'p212121_neg4': ('P 21 21 21', (0.5, 0, 0, 0, 1, 0, 0, 0, -1), -4),
    'pm1': ('P -1', (1, 0, 0.5, 0, 1, 0, 0, 0, 1), 2),
}


@pytest.mark.parametrize('name', [pytest.param(n, marks=() if n == 'ties_p21c' else pytest.mark.slow) for n in NONINTEGER])
def test_a_matrix_with_numbers_that_are_not_integers_agrees_with_shelxl(tmp_path, name):
    from groups_synth import make as synthetic
    symbol, law, n = NONINTEGER[name]
    cell = synthetic(symbol, 321, special=False)[0]
    ins, hkl, _ = ti.make(symbol, 321, law, n, cycles=30, cell=cell, fractions=[0.6, 0.4] if n == 2 else [0.4, 0.2, 0.2, 0.2])
    result = compare.compare(ins, hkl, tmp_path, mem='2g')
    assert not _outside(result), compare.format_comparison(result)


@pytest.mark.parametrize('symbol, law', [pytest.param('P 1 21/c 1', (1, 0, 0, 0, -1, 0, -0.6, 0, -1)),
                                         pytest.param('R 3 :H', (1, 0, 0, 0, 1, 0, 0.333, 0.667, 1), marks=pytest.mark.slow)])
def test_the_indices_on_a_plane_of_the_absences_that_are_not_halves_are_named(tmp_path, symbol, law):
    """-0.6 and 0.333 make indices that are neither integers nor halves on the glide plane or in the centred lattice, where what shelxl
    does with them was not found by five hypotheses (docs/findings/twin.md): the run stops and says so."""
    from groups_synth import make as synthetic
    cell = synthetic(symbol, 322, special=False)[0]
    ins, hkl, _ = ti.make(symbol, 322, law, 2, cycles=3, cell=cell)
    (tmp_path / 'a.ins').write_text(ins)
    (tmp_path / 'a.hkl').write_text(hkl)
    with pytest.raises(policy.Refused, match='neither integers nor halves'):
        job.refine_files(tmp_path / 'a.ins', strict=True)


@pytest.mark.parametrize('twin', [pytest.param('TWIN 0 1 0 1 0 0 0 0 -1 -2'), pytest.param('TWIN 2 0 0 0 1 0 0 0 1', marks=pytest.mark.slow),
                                  pytest.param('TWIN 0 1 0 1 0 0 0 0 -1 -3', marks=pytest.mark.slow),
                                  pytest.param('TWIN 1 0 0 0 1 0 0 0 0', marks=pytest.mark.slow)])
def test_what_shelxl_stops_for_is_stopped_with_its_words_in_the_run_too(tmp_path, twin):
    ins, hkl, _ = ti.make('P 21 21 21', 331, (0, 1, 0, 1, 0, 0, 0, 0, -1), 2, cycles=3)
    ins = ins.replace('TWIN 0 1 0 1 0 0 0 0 -1', twin)
    for program in ('shelxl', 'takanawa'):
        (tmp_path / program).mkdir()
        (tmp_path / program / 'a.ins').write_text(ins)
        (tmp_path / program / 'a.hkl').write_text(hkl)
    shelxl.run(tmp_path / 'shelxl', 'a', flags=('-t1',), mem='2g')
    assert 'PARAMETER OUT OF RANGE' in (tmp_path / 'shelxl' / 'a.lst').read_text(encoding='latin-1')
    with pytest.raises(policy.Refused, match='PARAMETER OUT OF RANGE'):
        job.refine_files(tmp_path / 'takanawa' / 'a.ins', strict=True)


# ---- COD structures with a twin law (tests/data/cod/twin, CC0): the deposited models and data ------------------------------------

COD_TWINS = {
    # id: (space group, TWIN of the deposit, what it has)
    '2108362': ('P21/c', '-1 0 0 0 1 0 0 0 1', 'H atoms, BASF'),
    '2022987': ('P21/c', '1 0 0 0 -1 0 0 0 -1', 'H atoms, BASF, Cl'),
    '2020921': ('P21/c', '1 0 1 0 -1 0 0 0 -1', '50 restraints, a disordered chain with a free variable of occupancy'),
    '2312546': ('P-1', '-1 0 0 -1 1 0 0 0 -1 2', 'H atoms, BASF, 76000 lines'),
    # (11.6 MB, not in git: TAKANAWA_COD_DIR names the folder that has it.  B centring, three components and EXTI: 22000 of its 43677 measurements
    # have an own index that the centring extinguishes, and shelxl writes them under the index of the second or the third component)
    '2108645': ('B 1 21 1', '0 0 1 0 1 0 -1 0 -1 3', '3 components, B centring, EXTI, a first component that is absent for half of the data'),
}
COD_DIR = Path(__file__).resolve().parents[1] / 'data' / 'cod' / 'twin'
# the rows outside the criteria that the deposit has (recorded): the su of the two atoms O42 and O62 of the disordered chain, which are
# 3 to 17 % larger in takanawa at L.S. 15 (the other 1020 rows agree), and the 5th decimal of the occupancies 0.834 and 0.166 (the free
# variable 3, written 0.83400 by shelxl and 0.83401 by takanawa at L.S. 0), which _outside lets pass as the last printed digit
COD_KNOWN = {'2020921': (r'^(O42|O62) .* su$', 0.2)}
# the rows that differ by the last printed digit that _outside lets pass, by structure and cycles (measured: 32 for COD 2020921 at L.S. 0, the
# occupancies and the coordinates of its hydrogen atoms; 5 for COD 2108645 at L.S. 0: GooF and Restrained GooF 1.080 and 1.081, and three of
# its 384 hydrogen atoms a unit of the fifth decimal; none for the others, two more are allowed)
COD_DISPLAY = {('2020921', 0): 34, ('2108645', 0): 5}


@pytest.mark.slow
@pytest.mark.parametrize('cycles', [0, 15])
@pytest.mark.parametrize('cod', sorted(COD_TWINS))
def test_cod_twins_agree_with_shelxl(tmp_path, cod, cycles):
    from takanawa.dev import cifref
    import os
    path = next((d / ('%s.cif' % cod) for d in (COD_DIR, Path(os.environ.get('TAKANAWA_COD_DIR', '/nonexistent'))) if (d / ('%s.cif' % cod)).exists()), None)
    if path is None:
        pytest.skip('%s is not in tests/data/cod/twin (nor in $TAKANAWA_COD_DIR)' % cod)
    deposit = cifref.read_deposit(path)
    ins = shelxl.edited(deposit.res_text, drop={'ACTA'}, ls_cycles=cycles)
    result = compare.compare(ins, deposit.hkl_text, tmp_path, name=cod, mem='2g')
    failures = _outside(result, allowed=COD_DISPLAY.get((cod, cycles), 2))
    if cod in COD_KNOWN:
        pattern, limit = COD_KNOWN[cod]
        known = [row for row in failures if re.match(pattern, row.item)]
        # (an su of the atoms of the disordered chain: 3 to 17 % larger in takanawa, none beyond the limit)
        assert all(abs(float(row.shelxl) - float(row.takanawa)) <= limit * abs(float(row.shelxl)) for row in known), compare.format_comparison(result)
        failures = [row for row in failures if row not in known]
    assert not failures, compare.format_comparison(result)


@pytest.mark.slow
@pytest.mark.parametrize('code', [4, 6])
def test_cod_2108645_fcf_agrees_with_shelxl(tmp_path, code):
    """COD 2108645, whose first component is absent for half of its measurements: the .fcf of LIST 4 (the rows of one index in a block in any
    order) and of LIST 6 (every row), the header included."""
    import os
    from takanawa.dev import cifref
    path = Path(os.environ.get('TAKANAWA_COD_DIR', '/nonexistent')) / '2108645.cif'
    if not path.exists():
        pytest.skip('2108645 is not in $TAKANAWA_COD_DIR')
    deposit = cifref.read_deposit(path)
    ins = shelxl.edited(deposit.res_text, drop={'ACTA', 'LIST'}, ls_cycles=0, add=['LIST %d' % code])
    # (the f' and f'' that shelxl takes: compare.compare learns them from a CIF of its own in the same way)
    ins = shelxl.with_disp(ins, compare.learn_disp(ins, deposit.hkl_text, tmp_path / 'disp', 'a', mem='2g'))
    for program in ('shelxl', 'takanawa'):
        (tmp_path / program).mkdir()
        (tmp_path / program / 'a.ins').write_text(ins)
        (tmp_path / program / 'a.hkl').write_text(deposit.hkl_text)
    assert shelxl.run(tmp_path / 'shelxl', 'a', flags=('-t1',), mem='2g').returncode == 0
    refined = job.refine_files(tmp_path / 'takanawa' / 'a.ins', strict=True)
    written = fcf.write(fcf.document(refined.refinement, insfile.read(ins), 'a', code))
    report = fcf_check.compare((tmp_path / 'shelxl' / 'a.fcf').read_text(), written, '2108645', ties=True)
    assert report.ok, fcf_check.format_report(report)


@pytest.mark.slow
def test_cod_2108645_difference_map_agrees_with_shelxl(tmp_path):
    """COD 2108645 at L.S. 0 with FMAP 2 and PLAN 10 (the deposit's): the highest peak and the deepest hole are within 0.01 e/A^3, and the Q peaks that
    the two lists pair (most of them: the weak peaks of a noise map swap places) have the heights within 0.02."""
    import os
    from takanawa.dev import cifref, fourier_check
    from takanawa.shelx import build
    path = Path(os.environ.get('TAKANAWA_COD_DIR', '/nonexistent')) / '2108645.cif'
    if not path.exists():
        pytest.skip('2108645 is not in $TAKANAWA_COD_DIR')
    deposit = cifref.read_deposit(path)
    ins = shelxl.edited(deposit.res_text, drop={'ACTA'}, ls_cycles=0)
    result = compare.compare(ins, deposit.hkl_text, tmp_path, name='cmp', mem='2g')
    shelxl_res = (tmp_path / 'shelxl' / 'cmp.res').read_text(encoding='latin-1')
    takanawa_res = (tmp_path / 'takanawa' / 'cmp.res').read_text(encoding='latin-1')
    xs = build.build((tmp_path / 'takanawa' / 'cmp.ins').read_text()).xray_structure
    peaks = fourier_check.compare_peak_lists(fourier_check.q_lines(shelxl_res), fourier_check.q_lines(takanawa_res), xs, count=10)
    assert len(peaks.pairs) >= 6 and not peaks.misordered and peaks.max_d_height <= 0.02, fourier_check.format_list('2108645', peaks)
    a, b = fourier_check.rem_peak(shelxl_res), fourier_check.rem_peak(takanawa_res)
    assert abs(a[0] - b[0]) <= 0.01 and abs(a[1] - b[1]) <= 0.01, (a, b)


# ---- the data: MERG 3, SHEL, OMIT --------------------------------------------------------------------------------------------------

@pytest.mark.parametrize('name, extra', [pytest.param(n, e, id='%s-%s' % (k, n), marks=() if (k, n) == ('merg3', 'c2c_two') else pytest.mark.slow)
                                         for k, e in (('merg3', ['MERG 3']), ('shel', ['SHEL 12 1.2']), ('omit', ['OMIT -1']),
                                                      ('omit_hkl', ['OMIT 1 1 1', 'OMIT 2 2 1']))
                                         for n in ('c2c_two', 'p212121_neg4', 'pm1_three')])
def test_the_options_of_the_data_agree_with_shelxl(tmp_path, name, extra):
    """MERG 3 (the Friedel opposites merged, with takanawa's warning), a resolution limit, OMIT s and OMIT h k l: the reflections, R(int), the
    statistics and the parameters.  A polar axis is not in these groups.  (MERG 0, 1 and 4 stay errors, as without a twin.)"""
    symbol, law, n, seed, fractions = LAWS[name]
    ins, hkl, _ = ti.make(symbol, seed + 100, law, n, fractions=list(fractions), cycles=30, extra=extra)
    result = compare.compare(ins, hkl, tmp_path, mem='2g')
    assert not _outside(result), compare.format_comparison(result)


# ---- a measurement whose first component is a systematic absence (docs/findings/twin.md, 0.4.0, `the first component is absent`) -----------
#
# The data of a twin in a centred lattice, or with a glide plane or a screw axis, have measurements whose own index the space group extinguishes
# and another component makes present (the data of COD 2108645 are half such).  shelxl writes the measurement under the index that the first
# component that is present makes of it, calculates its F0 at that component's line, puts it in the Fourier class of that index, and has the
# rows of LIST 4 in blocks of 623 lines; the order of rows with the same index in a block is not found (fcf_check `ties`).

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'scripts/dev'))
import groups_synth                        # noqa: E402

# name: (space group, law, n, seed, fractions, the cell is made from the group alone: the law does not generate a finite group with it).
ABSENT = {
    'c2c_two': (*LAWS['c2c_two'], False),                                                   # C centring
    'b21_three': ('Hall: B 2yb', (0, 0, 1, 0, 1, 0, -1, 0, -1), 3, 401, (0.4, 0.25, 0.35), False),   # B centring, three components (COD 2108645's)
    'rm3_obrev': (*LAWS['rm3_obrev'], False),                                               # R centring, centrosymmetric
    'r3_obrev': (*LAWS['r3_obrev'], False),                                                 # R centring, polar
    'i2_three': ('I 1 2 1', (0, 1, 0, 0, 0, 1, 1, 1, 1), 3, 411, (0.4, 0.3, 0.3), True),    # I centring, a matrix that does not keep the metric
    'p21c_glide': ('P 1 21/c 1', (1, 0, 0, 0, 1, 0, 1, 0, 1), 2, 415, (0.55, 0.45), True),  # the c glide
    'p212121_screw': ('P 21 21 21', (1, 0, 0, 0, 1, 0, 1, 0, 1), 2, 416, (0.6, 0.4), True),  # the screw axes (a few rows)
}
ABSENT_POLAR = {'b21_three': 'y', 'r3_obrev': 'z', 'i2_three': 'y'}
# the forms in which the comparison sees the loss of a rule (measured with the rule taken out: fcf.without_absent_first_components,
# fourier_data.build's last_rank)
F_ZERO_SEEN = {'c2c_two', 'b21_three', 'rm3_obrev', 'r3_obrev', 'i2_three'}
LAST_MEMBER_SEEN = {'i2_three', 'p21c_glide', 'p212121_screw'}
ABSENT_FAST = ['c2c_two']


def _absent_input(name, cycles=2, **kw):
    symbol, law, n, seed, fractions, own_cell = ABSENT[name]
    if own_cell:
        kw['cell'] = groups_synth.make(symbol, seed, special=False)[0]
    ins, hkl, info = ti.make(symbol, seed, law, n, fractions=list(fractions), cycles=cycles, absent=True, **kw)
    return ins, hkl


def _own_absent(ins, hkl):
    """The number of measurements of the data whose own index is a systematic absence, and of all of them."""
    from takanawa.shelx import build
    group = build.build(ins).xray_structure.space_group()
    rows = [tuple(int(line[i:i + 4]) for i in (0, 4, 8)) for line in hkl.splitlines()[:-1]]
    return sum(group.is_sys_absent(h) for h in rows), len(rows)


def _ls0(tmp_path, ins, hkl, name, extra=()):
    ins = ins.replace('FVAR 1.0', 'FVAR %.5f' % _osf(tmp_path, ins, hkl))
    return re.sub(r'L\.S\. \d+', 'L.S. 0', ins).replace('HKLF 4', '\n'.join(list(extra) + ['HKLF 4']))


def _fcf_of_both(tmp_path, ins, hkl, code):
    """(shelxl's .fcf, takanawa's) of the input at L.S. 0 with LIST `code`."""
    text = ins.replace('HKLF 4', 'LIST %d\nHKLF 4' % code)
    folders = {}
    for program in ('shelxl', 'takanawa'):
        folders[program] = tmp_path / ('%s%d' % (program, code))
        folders[program].mkdir()
        (folders[program] / 'a.ins').write_text(text)
        (folders[program] / 'a.hkl').write_text(hkl)
    assert shelxl.run(folders['shelxl'], 'a', flags=('-t1',), mem='2g').returncode == 0
    refined = job.refine_files(folders['takanawa'] / 'a.ins', strict=True)
    return (folders['shelxl'] / 'a.fcf').read_text(), lambda: fcf.write(fcf.document(refined.refinement, insfile.read(text), 'a', code))


@pytest.mark.parametrize('code', [4, 6])
@pytest.mark.parametrize('name', [pytest.param(n, marks=() if n in ABSENT_FAST else pytest.mark.slow) for n in ABSENT])
def test_a_measurement_whose_first_component_is_absent_is_written_as_shelxl_writes_it(tmp_path, monkeypatch, name, code):
    """L.S. 0 and LIST 4 or 6: the index, the order (blocks of the maximum vector length, 623 lines), Fc^2 (F = 0 for the absent first component), the Fourier classes, Fo'^2, |F0|
    and the phase of every row, and the header (the resolution is that of the measurements) are shelxl's; without the rule (every measurement
    under its own index, the first component's F as it is) they are not."""
    ins, hkl = _absent_input(name)
    absent, count = _own_absent(ins, hkl)
    assert absent >= {'p21c_glide': 20, 'p212121_screw': 4}.get(name, 0.1 * count)         # (the glide and the screw have few: only the planes and axes)
    reference, written = _fcf_of_both(tmp_path, _ls0(tmp_path, ins, hkl, name), hkl, code)
    report = fcf_check.compare(reference, written(), name, ties=True)
    assert report.ok, fcf_check.format_report(report)
    with monkeypatch.context() as mutant:
        mutant.setattr(fcf, 'written_indices', lambda refinement, reps: ([tuple(int(v) for v in h) for h in reps], np.ones(len(reps), dtype=int)))
        wrong = fcf_check.compare(reference, written(), name, ties=True)
        assert not wrong.ok, fcf_check.format_report(wrong)
    if name in F_ZERO_SEEN and code == 4:
        # (the first component of a measurement whose own index the centring extinguishes has F = 0; the sum of cctbx has the centring factor and
        # is not 0 there.  Glide planes and screw axes are 0 in the sum as they are.)
        with monkeypatch.context() as mutant:
            mutant.setattr(fcf, 'without_absent_first_components', lambda sg, reps, factors: factors)
            wrong = fcf_check.compare(reference, written(), name, ties=True)
            assert not wrong.ok, fcf_check.format_report(wrong)
    if name in LAST_MEMBER_SEEN and code == 6:
        # (the |F0| and the phase of a class are those of its last member's line, not the mean of the members': they differ where the lines
        # of the members do, which a law that keeps the metric and a lattice with a centring make look alike to 0.0006)
        original = fourier_data.build
        with monkeypatch.context() as mutant:
            mutant.setattr(fourier_data, 'build', lambda *args, **kwargs: original(*args, **{**kwargs, 'last_rank': None}))
            wrong = fcf_check.compare(reference, written(), name, ties=True)
            assert not wrong.ok, fcf_check.format_report(wrong)


@pytest.mark.parametrize('c', [200, 400, pytest.param(1000, marks=pytest.mark.slow)])
def test_the_blocks_of_list_4_have_as_many_lines_as_the_maximum_vector_length_of_the_command_line(tmp_path, c):
    """shelxl's -c (a multiple of 8: -c300 is `Bad command line`) less 1 is the size of the blocks of the rows of a general twin's LIST 4
    (-c200: 199, -c400: 399, -c1000: 999, -c2000: 1999 on COD 2108645, whose blocks of any other size give another order).  The command
    line's flag reaches the blocks (job.run), and the blocks of the default size are not those of another -c."""
    ins, hkl = _absent_input('b21_three')
    ins = _ls0(tmp_path, ins, hkl, 'b21_three').replace('HKLF 4', 'LIST 4\nHKLF 4')
    folders = {}
    for program in ('shelxl', 'takanawa'):
        folders[program] = tmp_path / program
        folders[program].mkdir()
        (folders[program] / 'a.ins').write_text(ins)
        (folders[program] / 'a.hkl').write_text(hkl)
    assert shelxl.run(folders['shelxl'], 'a', flags=('-t1', '-c%d' % c), mem='2g').returncode == 0
    assert job.run(str(folders['takanawa'] / 'a'), threads=1, stream=io.StringIO(), flags={'c': c}) == 0
    reference = (folders['shelxl'] / 'a.fcf').read_text()
    report = fcf_check.compare(reference, (folders['takanawa'] / 'a.fcf').read_text(), 'b21_three', ties=True)
    assert report.ok, fcf_check.format_report(report)
    refined = job.refine_files(folders['takanawa'] / 'a.ins', strict=True)
    other = fcf.write(fcf.document(refined.refinement, insfile.read(ins), 'a', 4, fcf.VECTOR_LENGTH))
    assert not fcf_check.compare(reference, other, 'b21_three', ties=True).ok


def test_a_list_4_with_rows_under_one_index_in_a_block_is_named_in_a_warning(tmp_path):
    """The order of the rows that are written under the same index in a block is not found (`fcf._by_written`): the run says so, once, with
    the number of the rows; a twin with no such row (every measurement under its own index) has no such line."""
    ins, hkl = _absent_input('b21_three')
    ins = ins.replace('HKLF 4', 'LIST 4\nHKLF 4')
    (tmp_path / 'a.ins').write_text(ins)
    (tmp_path / 'a.hkl').write_text(hkl)
    stream = io.StringIO()
    assert job.run(str(tmp_path / 'a'), threads=1, stream=stream) == 0
    text = stream.getvalue()
    refined = job.refine_files(tmp_path / 'a.ins', strict=True)
    document = fcf.document(refined.refinement, insfile.read(ins), 'a', 4)
    assert document.tied_rows > 0
    assert text.count('Warning: LIST 4 of a general twin has %d rows written under the same index' % document.tied_rows) == 1
    plain_ins, plain_hkl, _ = ti.make('C 1 2/c 1', 9, (1, 0, 1, 0, -1, 0, 0, 0, -1), 2, cycles=2)
    (tmp_path / 'b.ins').write_text(plain_ins.replace('HKLF 4', 'LIST 4\nHKLF 4'))
    (tmp_path / 'b.hkl').write_text(plain_hkl)
    stream = io.StringIO()
    assert job.run(str(tmp_path / 'b'), threads=1, stream=stream) == 0
    assert 'written under the same index' not in stream.getvalue()


@pytest.mark.parametrize('name', ['p21c', 'pm1_three'])
def test_the_groups_of_the_analysis_of_variance_of_a_twin_with_negative_intensities_have_shelxls_r1(tmp_path, name):
    """The numbers in the groups, GooF, K and R1 of the resolution groups (3 decimals) are shelxl's, where the measurements are weak (13 of 514
    negative): |Fo| of a negative Fo^2 is sqrt(|Fo^2|) there (it was 0, and the R1 of a group was 0.059 against 0.050)."""
    import listing_diagnostics as ld
    symbol, seed, law, n, fractions = {'p21c': ('P 1 21/c 1', 304, (1, 0, 1, 0, -1, 0, 0, 0, -1), 2, [0.55, 0.45]),
                                       'pm1_three': ('P -1', 311, (0, -1, 0, 1, -1, 0, 0, 0, 1), 3, [0.4, 0.3, 0.3])}[name]
    ins, hkl, _ = ti.make(symbol, seed, law, n, fractions=fractions, cycles=5)
    result = compare.compare(ins, hkl, tmp_path, name='x', mem='2g')
    assert 'shelxl finished' not in {row.item for row in result.failures}, compare.format_comparison(result)
    assert job.run(str(tmp_path / 'takanawa' / 'x'), threads=1, stream=io.StringIO()) == 0
    shelxls = ld.analysis_of_variance((tmp_path / 'shelxl' / 'x.lst').read_text(errors='replace'))['res']
    ours = ld.analysis_of_variance((tmp_path / 'takanawa' / 'x.lst').read_text(errors='replace'))['res']
    for key in ('n', 'goof', 'k', 'r1'):
        assert shelxls[key] == ours[key], (key, shelxls[key], ours[key])



def test_the_groups_of_the_analysis_of_variance_without_a_twin_and_with_negative_intensities_have_shelxls_r1(tmp_path):
    """The same input with no twin (the data are those of the first component alone, noise included: weak measurements, some negative; the TWIN
    and BASF lines are taken out): the numbers in the groups, GooF, K and R1 of the resolution groups (3 decimals) are shelxl's."""
    import listing_diagnostics as ld
    ins, hkl, _ = ti.make('P 1 21/c 1', 304, (1, 0, 1, 0, -1, 0, 0, 0, -1), 2, fractions=[1.0, 0.0], cycles=5)
    ins = re.sub(r'(?m)^(TWIN|BASF).*\n', '', ins)
    assert sum(1 for line in hkl.splitlines()[:-1] if float(line[12:20]) < 0) >= 5
    result = compare.compare(ins, hkl, tmp_path, name='x', mem='2g')
    assert 'shelxl finished' not in {row.item for row in result.failures}, compare.format_comparison(result)
    assert job.run(str(tmp_path / 'takanawa' / 'x'), threads=1, stream=io.StringIO()) == 0
    shelxls = ld.analysis_of_variance((tmp_path / 'shelxl' / 'x.lst').read_text(errors='replace'))['res']
    ours = ld.analysis_of_variance((tmp_path / 'takanawa' / 'x.lst').read_text(errors='replace'))['res']
    for key in ('n', 'goof', 'k', 'r1'):
        assert shelxls[key] == ours[key], (key, shelxls[key], ours[key])



def test_the_groups_of_the_analysis_of_variance_of_hklf5_data_with_negative_intensities_have_shelxls_r1(tmp_path):
    """COD 2023215 (HKLF 5, 216 of its lines have a negative Fo^2; the deposit's own data): the numbers in the 10 groups, GooF, K and R1 (3
    decimals) are shelxl's (COD 2023478 and 2022754 of tests/data/cod/hklf5 have two groups with other members, the known difference of the
    boundaries of the groups, docs/findings/hklf5-abin-twst.md; the R1 of their other groups agrees)."""
    import listing_diagnostics as ld
    from takanawa.dev import cifref
    deposit = cifref.read_deposit(Path(__file__).resolve().parents[1] / 'data' / 'cod' / 'hklf5' / '2023215.cif')
    ins = shelxl.edited(deposit.res_text, drop={'ACTA'}, ls_cycles=0)
    assert re.search(r'(?m)^HKLF 5', ins) and sum(1 for line in deposit.hkl_text.splitlines() if line[12:20].strip().startswith('-')) > 100
    result = compare.compare(ins, deposit.hkl_text, tmp_path, name='x', mem='2g')
    assert 'shelxl finished' not in {row.item for row in result.failures}, compare.format_comparison(result)
    assert job.run(str(tmp_path / 'takanawa' / 'x'), threads=1, stream=io.StringIO()) == 0
    shelxls = ld.analysis_of_variance((tmp_path / 'shelxl' / 'x.lst').read_text(errors='replace'))['res']
    ours = ld.analysis_of_variance((tmp_path / 'takanawa' / 'x.lst').read_text(errors='replace'))['res']
    for key in ('n', 'goof', 'k', 'r1'):
        assert shelxls[key] == ours[key], (key, shelxls[key], ours[key])


def test_the_rows_of_the_same_index_in_a_block_may_come_in_any_order_in_the_comparison():
    rows = ['   1   0   0         10.00         11.00          1.00 o', '   1   0   0         20.00         21.00          1.00 o',
            '   2   0   0         30.00         31.00          1.00 o', '   1   0   0         40.00         41.00          1.00 o']
    head = '#\n# x\n#\ndata_a\n_shelx_refln_list_code          4\n\nloop_\n _refln_index_h\n _refln_index_k\n _refln_index_l\n'
    head += ' _refln_F_squared_calc\n _refln_F_squared_meas\n _refln_F_squared_sigma\n _refln_observed_status\n'
    one = fcf_check.read(head + '\n'.join(rows) + '\n')
    other = fcf_check.read(head + '\n'.join([rows[1], rows[0], rows[2], rows[3]]) + '\n')
    assert [r.values['fo2'] for r in one.rows] != [r.values['fo2'] for r in other.rows]
    assert [r.values['fo2'] for r in fcf_check.tie_sorted(one).rows] == [r.values['fo2'] for r in fcf_check.tie_sorted(other).rows]
    # (only the rows of one index change places: the rows of another index are where they were)
    assert [r.hkl for r in fcf_check.tie_sorted(other).rows] == [r.hkl for r in other.rows]


@pytest.mark.parametrize('cycles', [0, 20])
@pytest.mark.parametrize('name', [pytest.param(n, marks=() if n in ABSENT_FAST else pytest.mark.slow) for n in ABSENT])
def test_the_refinement_of_data_with_absent_first_components_agrees_with_shelxl(tmp_path, name, cycles):
    """L.S. 0 and 20: the statistics with R1 after merging and the number of its reflections, the parameters with su (a polar axis free)."""
    ins, hkl = _absent_input(name, cycles=max(cycles, 2))
    if cycles == 0:
        ins = _ls0(tmp_path, ins, hkl, name)
    result = compare.compare(ins, hkl, tmp_path / 'compare', mem='2g')
    other = _outside(result, ABSENT_POLAR.get(name))
    assert not other, compare.format_comparison(result)
    rows = {row.item: row for row in result.rows}
    assert rows['R1 after merging'].ok and rows['reflections after merging'].ok, compare.format_comparison(result)


@pytest.mark.slow
@pytest.mark.parametrize('name', ['c2c_two', 'rm3_obrev', 'i2_three', 'b21_three'])
def test_the_difference_map_of_data_with_absent_first_components_is_shelxls(tmp_path, name):
    """A model that lacks an atom, L.S. 0, on the grid that shelxl chose (the grid of its own choice is a fit that is not shelxl's for some groups
    such as R-3): the 20 Q peaks, the highest peak and the deepest hole.  The F0 of a class is its last member's and the grid is that of the
    measurements' resolution."""
    from takanawa import fourier
    from takanawa.dev import fourier_check
    from takanawa.shelx import build
    ins, hkl = _absent_input(name, omit_atom=3)
    ins = _ls0(tmp_path, ins, hkl, name, extra=())
    ins = ins.replace('FVAR', 'FMAP 2\nPLAN 20\nFVAR', 1)
    probe = tmp_path / 'grid'
    probe.mkdir()
    (probe / 'a.ins').write_text(ins)
    (probe / 'a.hkl').write_text(hkl)
    assert shelxl.run(probe, 'a', flags=('-t1',), mem='2g').returncode == 0
    grid = fourier_check.grid_instructions((probe / 'a.lst').read_text(encoding='latin-1'))
    assert grid is not None
    result = compare.compare(fourier_check.with_grid(ins, grid), hkl, tmp_path / 'compare', mem='2g')
    assert not _outside(result, ABSENT_POLAR.get(name)), compare.format_comparison(result)
    shelxl_res = (tmp_path / 'compare' / 'shelxl' / 'cmp.res').read_text(encoding='latin-1')
    takanawa_res = (tmp_path / 'compare' / 'takanawa' / 'cmp.res').read_text(encoding='latin-1')
    xs = build.build((tmp_path / 'compare' / 'takanawa' / 'cmp.ins').read_text()).xray_structure
    peaks = fourier_check.compare_peak_lists(fourier_check.q_lines(shelxl_res), fourier_check.q_lines(takanawa_res), xs, count=20)
    # (in R-3 shelxl's own list leaves out three peaks of 0.4 to 0.7 e/A^3 that the map of its own .fcf has, a rule of its peak search that is not
    # the twin's: takanawa's list is that of the map of shelxl's .fcf there)
    assert len(peaks.pairs) >= (16 if name == 'rm3_obrev' else 18) and not peaks.misordered and peaks.max_d_height <= 0.02, fourier_check.format_list(name, peaks)
    grid_object = fourier_check.printed_grid((tmp_path / 'compare' / 'shelxl' / 'cmp.lst').read_text(encoding='latin-1'))
    own = fourier_check.FcfMap((tmp_path / 'compare' / 'shelxl' / 'cmp.fcf').read_text(encoding='latin-1'), fourier.output_structure(build.build(shelxl_res)),
                               grid_object, fourier_check.operators_of(shelxl_res))
    against = fourier_check.compare_peak_lists(own.peaks(20), fourier_check.q_lines(takanawa_res), xs, count=20)
    assert len(against.pairs) >= 19 and not against.misordered and against.max_d_height <= 0.02, fourier_check.format_list(name, against)
    assert fourier_check.rem_peak(shelxl_res) == fourier_check.rem_peak(takanawa_res)


@pytest.mark.slow
@pytest.mark.parametrize('name', ['c2c_two', 'b21_three', 'rm3_obrev'])
@pytest.mark.parametrize('what', ['EXTI 0.002', 'MERG 3'])
def test_exti_and_merg_3_with_absent_first_components_agree_with_shelxl(tmp_path, name, what):
    ins, hkl = _absent_input(name, cycles=20, extra=[what])
    result = compare.compare(ins, hkl, tmp_path, mem='2g')
    assert not _outside(result, ABSENT_POLAR.get(name)), compare.format_comparison(result)


@pytest.mark.slow
@pytest.mark.parametrize('name', ['c2c_two', 'b21_three', 'rm3_obrev'])
@pytest.mark.parametrize('twst', ['TWST 0', 'TWST 2', 'TWST 1'])
def test_reflection_statistics_of_data_with_absent_first_components_are_shelxls(tmp_path, name, twst):
    """The counts of `Reflection statistics` for the first component alone, all components and the second (TWST 1, 0, 2): the unique
    reflections found and possible.  (With the matrix of `i2_three`, which makes indices of d = 0.3 A, the number of those possible differs
    by 4 at the limit of the data, as the empirical margin does elsewhere: not compared.)"""
    from takanawa.dev import listing_check, listing_reflections_check as lrc
    ins, hkl = _absent_input(name, cycles=3, extra=[twst])
    out = listing_check.run_both(ins, hkl, tmp_path, 'x', mem='2g')
    assert lrc.block(out['shelxl'][1]) and lrc.differences(out['shelxl'][1], out['takanawa'][1]) == []


@pytest.mark.slow
@pytest.mark.parametrize('name', ['c2c_two', 'rm3_obrev', 'p21c_glide'])
def test_r_free_with_absent_first_components_agrees_with_shelxl(tmp_path, monkeypatch, name):
    """`L.S. 6 -10` and LIST 4: which reflections are free (counted in the order of the representatives, not of the written indices), R1(Free),
    Nfree, the .fcf with the status x, the table of the most disagreeable reflections, the lines of name.lst."""
    import test_rfree as tr
    original = fcf_check.compare
    monkeypatch.setattr(fcf_check, 'compare', lambda a, b, name='case', ties=True: original(a, b, name, ties=True))
    ins, hkl = _absent_input(name, cycles=6)
    # (the boundaries of the groups of the analysis of variance are not shelxl's everywhere, variance.py: one group of the R-3 input is off)
    tr.synthetic_free(tmp_path, ins.replace('HKLF 4', 'LIST 4\nHKLF 4'), hkl.rstrip('\n').split('\n'), m=10, variance=name != 'rm3_obrev',
                      known_check={'Flack x': None, 'Parsons x': None, 'absolute structure block': None,
                                   'Sigma-A': None})       # (its shells are not shelxl's: docs/findings/rfree.md 1.8; a small reference set gives 0.01)


@pytest.mark.parametrize('name, start', [('c2c_two', '-0.2'), pytest.param('b21_three', '-0.1 0.3', marks=pytest.mark.slow)])
def test_a_negative_mixed_intensity_is_written_as_0_00_in_list_4_and_the_rest_agrees(tmp_path, name, start):
    """BASF below 0 makes a negative mixed Fc^2 where a component with a larger fraction is weak: shelxl writes 0.00 in LIST 4 (as for HKLF 5 data), and
    LIST 6 (a member with a mixed intensity that is not positive is not one of its class's), the statistics and the table are those of the clipped
    intensity."""
    ins, hkl = _absent_input(name)
    ins = re.sub(r'BASF .*', 'BASF ' + start, ins)
    ins = _ls0(tmp_path, ins, hkl, name)
    reference, written = _fcf_of_both(tmp_path, ins, hkl, 4)
    assert len(re.findall(r'(?m)^\s*-?\d+\s+-?\d+\s+-?\d+\s+0\.00\s', reference)) > 20
    text = written()
    assert not re.search(r'(?m)^\s*-?\d+\s+-?\d+\s+-?\d+\s+-\d', text)
    report = fcf_check.compare(reference, text, name, ties=True)
    assert report.ok, fcf_check.format_report(report)
    result = compare.compare(ins, hkl, tmp_path / 'compare', mem='2g')
    assert not _outside(result, ABSENT_POLAR.get(name)), compare.format_comparison(result)


# ---- the torsion angle of CH3 and OH groups without coordinates (HFIX 137, 147) in a general twin ---------------------------------------
#
# takanawa searches the angle in the difference density of the model without the hydrogen atoms: the coefficients are those of the plain
# search (docs/findings/hfix-initial-map.md) with the observation divided by the first component's share of the mixed intensity (Fo' of the
# Fourier data; `torsion.first_component_share`).  With the observation of the twin itself the angle was 0.04 A from shelxl's and more.

HFIX_DATA = Path(__file__).resolve().parents[1] / 'data' / 'cod'
HFIX_LAW = (1, 0, 1, 0, -1, 0, 0, 0, -1)
SEARCHED = 0.10         # A, the criterion of the torsion angle found from the difference density (tests/shelxl/test_hfix_cod.py)


def _hydrogen_distances(result, unit_cell):
    """{name: A} between shelxl's and takanawa's hydrogen atoms (the rows `H.. x`, `y`, `z` of the comparison)."""
    from cctbx import uctbx
    sites = {}
    for row in result.rows:
        match = re.match(r'^(H\S*) ([xyz])$', row.item)
        if match and row.shelxl is not None and row.takanawa is not None:
            sites.setdefault(match.group(1), {})[match.group(2)] = (float(row.shelxl), float(row.takanawa))
    cell = uctbx.unit_cell(unit_cell)
    return {name: cell.distance(tuple(v[k][0] for k in 'xyz'), tuple(v[k][1] for k in 'xyz')) for name, v in sites.items() if len(v) == 3}


@pytest.mark.slow
@pytest.mark.parametrize('basf', [0.3, 0.45])
@pytest.mark.parametrize('cod, kind, directory', [('1569379.cif', 'CH3 (P2(1)/c)', 'extra'), ('2244034.cif', 'OH (P1)', '')])
def test_the_torsion_angle_of_ch3_and_oh_in_a_general_twin_is_shelxls(tmp_path, cod, kind, directory, basf):
    """The data are the mixture of the components of the deposited model (the true angles in it) at 0.3 or 0.45; both programs find the angle
    of the groups of the model without hydrogen atoms: the hydrogen atoms are shelxl's to 0.03 A (to 0.015 A at most where the
    angle is the same; the criterion of the plain search is 0.1 A), the statistics are not compared."""
    ins, hkl = ti.hfix_twin(HFIX_DATA / directory, cod, HFIX_LAW, 2, [1 - basf, basf])
    result = compare.compare(ins, hkl, tmp_path, name='x', mem='2g')
    cell = insfile.read((tmp_path / 'shelxl' / 'x.res').read_text(encoding='latin-1')).cell
    distances = _hydrogen_distances(result, cell)
    assert len(distances) > 5 and max(distances.values()) < 0.03, distances
    assert sum(1 for d in distances.values() if d > 0.001) >= 1


@pytest.mark.slow
def test_the_torsion_angle_of_the_ch3_groups_of_a_deposited_twin_is_shelxls(tmp_path):
    """COD 2022987 (P2(1)/c, BASF 0.448; the deposit's own data, its hydrogen atoms taken out and HFIX put in): the two methyl groups are
    0.003 and 0.019 A from shelxl's (the observation of the twin as it was gave 0.32 A for the first)."""
    import hinputs
    ins, hkl, groups = hinputs.stripped('2022987', ls_cycles=0, directory=COD_DIR)
    assert sum(1 for g in groups if g[0] == 137) == 2
    result = compare.compare(ins, hkl, tmp_path, name='2022987', mem='2g')
    cell = insfile.read((tmp_path / 'shelxl' / '2022987.res').read_text(encoding='latin-1')).cell
    distances = _hydrogen_distances(result, cell)
    assert len(distances) > 5 and max(distances.values()) < 0.03, distances


def _keeps_point_group(tmp_path, law):
    """Whether the matrix takes the point group of the structure (shelxl's .res of the comparison) to itself."""
    from takanawa.shelx import build
    group = build.build((tmp_path / 'shelxl' / 'x.res').read_text(encoding='latin-1')).xray_structure.space_group()
    return twin_module.keeps_point_group(group, [np.array(law, dtype=float).reshape(3, 3)])


POLAR_LAW = (0, 0, 1, 0, 1, 0, 1, 0, 0)         # (l, k, h): the exchange of a and c of Pna2(1), which does not keep the metric of the cell


@pytest.mark.slow
@pytest.mark.parametrize('basf', [0.3, 0.45])
@pytest.mark.parametrize('law, disp', [(POLAR_LAW, {'all': (0.0, 0.0)}), (POLAR_LAW, {'Cu': (0.2636, 0.5)}), (HFIX_LAW, {'all': (0.0, 0.0)}),
                                       (HFIX_LAW, {'Cu': (0.2636, 1.27)}), (HFIX_LAW, {'Cu': (0.2636, 3.0)})],
                         ids=['a_c_no_dispersion', 'a_c_cu_0.5', 'monoclinic_no_dispersion', 'monoclinic_cu_1.27', 'monoclinic_cu_3'])
def test_the_torsion_angle_in_a_polar_group_is_shelxls(tmp_path, basf, law, disp):
    """COD 2243994 (Pna2(1), two CH3 and one OH) in a twin with the exchange of a and c (which does not keep the metric of the cell either)
    or with the law `1 0 1 0 -1 0 0 0 -1` (a twofold axis of a monoclinic cell): neither takes the point group mm2 to itself.  The
    hydrogen atoms are shelxl's to 0.01 A, without f' and f'' and with f'' of Cu from 0.5 to 3 (the criterion is 0.03 A).  The data are
    those that the programs take them for (`twin_inputs.hkl_for(consistent=True)`: every class under its representative, the lines with
    the form factors of the least squares).  Written under the indices of cctbx's asymmetric unit with the form factors of the lines' own
    indices, as they were, the CH3 was 0.4 A from shelxl's with the second law and BASF 0.45, with any f'': shelxl does not take the first
    FVAR for the search of the angle (it gives the same angles at 0.95 and 1.05 times it), it estimates the scale from the data (0.87 times
    the FVAR that these data were made at), and takanawa takes the FVAR (docs/findings/twin.md, 0.4.0).  (The test of this name before put
    its DISP lines after TWIN, where shelxl stops with `DISP MUST COME BETWEEN SFAC AND UNIT`: it compared nothing.)"""
    kwargs = {'no_dispersion': True} if 'all' in disp else {'disp': disp}
    ins, hkl = ti.hfix_twin(HFIX_DATA, '2243994.cif', law, 2, [1 - basf, basf], **kwargs)
    result = compare.compare(ins, hkl, tmp_path, name='x', mem='2g')
    assert 'shelxl finished' not in {row.item for row in result.failures}, compare.format_comparison(result)
    cell = insfile.read((tmp_path / 'shelxl' / 'x.res').read_text(encoding='latin-1')).cell
    distances = _hydrogen_distances(result, cell)
    assert len(distances) > 20 and max(distances.values()) < 0.03, distances
    assert not _keeps_point_group(tmp_path, law)


@pytest.mark.slow
@pytest.mark.parametrize('basf', [0.3, 0.45])
@pytest.mark.parametrize('cod, directory, law', [
    ('2244206.cif', '', (1, 1, 0, 0, -1, 0, 0, 0, -1)),
    ('2244206.cif', '', HFIX_LAW),
    ('1569406.cif', 'extra', (1, 1, 0, 0, -1, 0, 0, 0, -1)),
    ('2022851.cif', 'extra', HFIX_LAW),
    ('1570100.cif', 'extra', HFIX_LAW)])
def test_the_torsion_angle_with_a_law_that_does_not_keep_the_point_group_is_shelxls(tmp_path, cod, directory, law, basf):
    """The CH3 groups of COD 2244206, 1569406, 2022851 (P2(1)2(1)2(1)) and 1570100 (Pbca) in a twin whose matrix does not take the point group
    to itself (the class of a measurement has members whose second component differs: the index that the matrix makes of the representative
    of the class is the line): the hydrogen atoms are shelxl's to 0.02 A (0.014 A at most in the experiments)."""
    ins, hkl = ti.hfix_twin(HFIX_DATA / directory, cod, law, 2, [1 - basf, basf], no_dispersion=True)
    result = compare.compare(ins, hkl, tmp_path, name='x', mem='2g')
    assert 'shelxl finished' not in {row.item for row in result.failures}, compare.format_comparison(result)
    cell = insfile.read((tmp_path / 'shelxl' / 'x.res').read_text(encoding='latin-1')).cell
    distances = _hydrogen_distances(result, cell)
    assert len(distances) > 10 and max(distances.values()) < 0.02, distances
    assert not _keeps_point_group(tmp_path, law)


# ---- the same where the first component of a measurement is absent (centred lattices) ----------------------------------------------------

def _absent_measurements(tmp_path, hkl):
    """The number of the measurements of `hkl` whose own index the space group extinguishes (shelxl's .res of the comparison)."""
    from takanawa.shelx import build
    group = build.build((tmp_path / 'shelxl' / 'x.res').read_text(encoding='latin-1')).xray_structure.space_group()
    rows = np.array([[int(line[i:i + 4]) for i in (0, 4, 8)] for line in hkl.splitlines()[:-1]])
    return int(np.count_nonzero(twin_module.absent_real(group, rows)))


@pytest.mark.slow
@pytest.mark.parametrize('basf', [0.3, 0.45])
@pytest.mark.parametrize('cod, directory, law, keeps', [
    ('2022833.cif', 'extra', HFIX_LAW, True),                                   # I2/a: 629 of 2035 measurements have an absent first component
    ('2023221.cif', 'stage4', HFIX_LAW, True),                                  # C2/c
    ('2023221.cif', 'stage4', (1, 1, 0, 0, -1, 0, 0, 0, -1), False),
    ('2243923.cif', '', HFIX_LAW, False)])                                      # R-3 (hexagonal axes)
def test_the_torsion_angle_with_measurements_whose_first_component_is_absent_is_shelxls(tmp_path, cod, directory, law, keeps, basf):
    """The CH3 groups of COD 2022833 (I2/a), 2023221 (C2/c) and 2243923 (R-3) in a twin whose data have the measurements that the centring
    extinguishes where the second component is present (a third of them): the first component of such a measurement has F = 0, so its Fo' is
    0 and so is its Fc, and it has no coefficient in the search (SHELXL's table of the search is 0 for data made from the model without
    hydrogen atoms, as it is with these measurements; takanawa took the sum of cctbx and of the kernel, which does not vanish for a
    centring, as |Fc| and the coefficient was eps w (0 - |Fc|): the CH3 group of COD 2022833 was 0.22 A, that of COD 2023221 0.89 A from
    shelxl's).  The hydrogen atoms are shelxl's to 0.02 A (0.012 A at most), with a law that keeps the point group of the space group and
    with one that does not.  The data have no noise: with noise shelxl's own estimate of the scale of the data differs from the FVAR (COD
    2022811 in C2/m, whose FVAR is 0.19 and whose data are mostly within their sigma, is 0.2 A from shelxl's; docs/findings/twin.md, 0.4.0)."""
    ins, hkl = ti.hfix_twin(HFIX_DATA / directory, cod, law, 2, [1 - basf, basf], no_dispersion=True, absent=True, noise=False)
    result = compare.compare(ins, hkl, tmp_path, name='x', mem='2g')
    assert 'shelxl finished' not in {row.item for row in result.failures}, compare.format_comparison(result)
    cell = insfile.read((tmp_path / 'shelxl' / 'x.res').read_text(encoding='latin-1')).cell
    distances = _hydrogen_distances(result, cell)
    assert len(distances) >= 5 and max(distances.values()) < 0.02, distances
    assert _keeps_point_group(tmp_path, law) is keeps
    assert _absent_measurements(tmp_path, hkl) > 0.2 * (len(hkl.splitlines()) - 1)


@pytest.mark.slow
def test_the_torsion_angle_of_the_ch3_groups_of_a_deposited_twin_with_absent_first_components_is_shelxls(tmp_path):
    """COD 2108645 (B centring, three components, the first absent for half of the 43677 measurements; the deposit's own data, its hydrogen
    atoms taken out and HFIX put in): the six CH3 groups of the six molecules are within the criterion of the plain search, 0.10 A (the
    largest difference is 0.083 A, in two groups whose maximum is flat; four are within 0.026 A); with the coefficient of the absent
    measurements as it was, four were beyond it (up to 1.2 A)."""
    import os
    import hinputs
    folder = Path(os.environ.get('TAKANAWA_COD_DIR', '/nonexistent'))
    if not (folder / '2108645.cif').exists():
        pytest.skip('2108645 is not in $TAKANAWA_COD_DIR')
    ins, hkl, groups = hinputs.stripped('2108645', ls_cycles=0, directory=folder)
    assert sum(1 for g in groups if g[0] == 137) == 6
    result = compare.compare(ins, hkl, tmp_path, name='2108645', mem='2g')
    cell = insfile.read((tmp_path / 'shelxl' / '2108645.res').read_text(encoding='latin-1')).cell
    distances = _hydrogen_distances(result, cell)
    methyl = {name: d for name, d in distances.items() if name.startswith('H17')}
    assert len(methyl) == 18 and max(methyl.values()) < SEARCHED, methyl
