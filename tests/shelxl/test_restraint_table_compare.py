"""Compare complete native restraint listing blocks with SHELXL."""
import io
import re
import sys
from pathlib import Path

import pytest
from takanawa import job
from takanawa.dev import shelxl

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'scripts/dev'))
import probe_restraints_survey as survey

pytestmark = [pytest.mark.shelxl,
              pytest.mark.skipif(shelxl.find() is None, reason='shelxl not installed')]


def first_block(text):
    match = re.search(r'(?: Disagreeable restraints before cycle\s+1\n.*?\n\n\n)?'
                      r' Summary of restraints applied in cycle\s+1\n.*?\n\n\n', text, re.S)
    assert match is not None
    return match.group()


@pytest.mark.parametrize('cycles,polar', [(0, False), (1, False), (0, True), (1, True)])
def test_first_block_and_origin_count(tmp_path, cycles, polar):
    base = survey.micro()
    if polar:
        base = base.replace('LATT 1', 'LATT -1').replace('UNIT 12', 'UNIT 6')
    text = shelxl.edited(base, ls_cycles=cycles, add=[
        'MORE 3', 'DFIX -2 .05 C1 C2', 'DFIX 2 .04 C3 C4',
        'DANG 3 .03 C1 C3', 'SADI .02 C1 C2 C2 C3 C3 C4'])
    hkl = survey.probe.hkl_text(base, d_min=1.0, seed=14)
    survey.run_one(tmp_path/'shelxl', 'case', text, hkl)
    dest = tmp_path/'takanawa'
    dest.mkdir()
    (dest/'t.ins').write_text(text)
    (dest/'t.hkl').write_text(hkl)
    stream = io.StringIO()
    job.run(str(dest/'t'), threads=1, stream=stream)
    reference = (tmp_path/'shelxl'/'case'/'t.lst').read_text(encoding='latin-1')
    actual = (dest/'t.lst').read_text(encoding='latin-1')
    assert first_block(reference) == first_block(actual)
    numbers = re.search(r'^\s*Number\s+([\d\s]+)$', first_block(actual), re.M)
    goof = re.search(r'Restrained GooF =\s*[\d.]+ for\s+(\d+) restraints', actual)
    assert numbers and goof
    origin = 3 if polar and cycles else 0
    assert sum(map(int, numbers.group(1).split())) + origin == int(goof.group(1))
    assert 'Disagreeable restraints' not in stream.getvalue()


@pytest.mark.parametrize('more,extra', [
    (-1, ['CHIV .290 .1 C3', 'CHIV .188 .1 C3']),
    (0, ['CHIV .290 .1 C3']),
    (1, ['CHIV .290 .1 C3']),
    (2, ['CHIV .290 .1 C3']),
    (3, ['CHIV 1 .1 C3', 'CHIV 0 .2 C3', 'DFIX 2 .04 C3 C4',
         'DANG 3 .03 C1 C3', 'SADI .02 C1 C2 C2 C3 C3 C4']),
])
def test_chiv_first_block(tmp_path, more, extra):
    base = survey.micro()
    text = shelxl.edited(base, ls_cycles=0, add=[f'MORE {more}', *extra])
    hkl = survey.probe.hkl_text(base, d_min=1.0, seed=14)
    survey.run_one(tmp_path/'shelxl', 'case', text, hkl)
    dest = tmp_path/'takanawa'
    dest.mkdir()
    (dest/'t.ins').write_text(text)
    (dest/'t.hkl').write_text(hkl)
    job.run(str(dest/'t'), threads=1, stream=io.StringIO())
    assert first_block((tmp_path/'shelxl'/'case'/'t.lst').read_text(encoding='latin-1')) == first_block((dest/'t.lst').read_text(encoding='latin-1'))


@pytest.mark.parametrize(('scale', 'positive'), [(3, False), (5.5, False), (5.5, True)])
def test_chiv_large_fixed_width(tmp_path, scale, positive):
    base = survey.micro()
    base = base.replace('CELL .71073 14 15 16 90 90 90',
                        'CELL .71073 %s %s %s 90 90 90' % (14*scale, 15*scale, 16*scale))
    coords = [('C2 1 0.246428571 0.133333333 0.125000000',
               'C2 1 0.018 0.213333333 0.136250000'),
              ('C4 1 0.392857143 0.206666667 0.125000000',
               'C4 1 0.303571429 0.480 0.136250000'),
              ('C5 1 0.303571429 0.306666667 0.156250000',
               'C5 1 0.303571429 0.213333333 0.38625')]
    if positive:
        coords[0] = (coords[0][0], 'C2 1 0.303571429 0.480 0.136250000')
        coords[1] = (coords[1][0], 'C4 1 0.018 0.213333333 0.136250000')
    for old, new in coords:
        base = base.replace(old, new)
    text = shelxl.edited(base, ls_cycles=0, add=['MORE 3', 'BIND C3 C2',
        'BIND C3 C4', 'BIND C3 C5', 'CHIV 1 .1 C3'])
    hkl = survey.probe.hkl_text(survey.micro(), d_min=1.0, seed=14)
    reference_dir = tmp_path/'shelxl'/'case'
    reference_dir.mkdir(parents=True)
    (reference_dir/'t.ins').write_text(text)
    (reference_dir/'t.hkl').write_text(hkl)
    result = shelxl.run(reference_dir, 't', flags=('-t1',), mem='2g', timeout=240)
    assert result.returncode == 0 and 'Total elapsed time:' in result.stdout
    assert (reference_dir/'t.res').read_text().strip()
    dest = tmp_path/'takanawa'
    dest.mkdir()
    (dest/'t.ins').write_text(text)
    (dest/'t.hkl').write_text(hkl)
    job.run(str(dest/'t'), threads=1, stream=io.StringIO())
    reference = first_block((reference_dir/'t.lst').read_text(encoding='latin-1'))
    actual = first_block((dest/'t.lst').read_text(encoding='latin-1'))
    # Large volumes magnify coordinate precision differences; compare the field
    # layout and overflow markers independently of the last numeric digits.
    def mask_chiv(block):
        def mask_line(line):
            if '    CHIV ' in line:
                return re.sub(r'[0-9]', '0', line[:40]) + line[40:]
            if line.startswith((' rms sigma    ', ' rms deviation')):
                return line[:14] + re.sub(r'[0-9]', '0', line[14:])
            return line
        return '\n'.join(mask_line(line) for line in block.split('\n'))
    assert mask_chiv(reference) == mask_chiv(actual)


@pytest.mark.parametrize('more', [-1, 0, 1, 2, 3])
def test_flat_first_block(tmp_path, more):
    base = survey.micro()
    text = shelxl.edited(base, ls_cycles=0, add=[f'MORE {more}',
        'FLAT .15 C1 C2 C3 C4', 'FLAT .095 C1 C2 C3 C5 C4',
        'CHIV 1 .1 C3', 'DFIX 2 .04 C3 C4'])
    hkl = survey.probe.hkl_text(base, d_min=1.0, seed=14)
    survey.run_one(tmp_path/'shelxl', 'case', text, hkl)
    dest = tmp_path/'takanawa'
    dest.mkdir()
    (dest/'t.ins').write_text(text)
    (dest/'t.hkl').write_text(hkl)
    job.run(str(dest/'t'), threads=1, stream=io.StringIO())
    reference = (tmp_path/'shelxl'/'case'/'t.lst').read_text(encoding='latin-1')
    actual = (dest/'t.lst').read_text(encoding='latin-1')
    assert first_block(reference) == first_block(actual)


def test_flat_partial_candidates_before_representative(tmp_path):
    base = survey.micro()
    text = shelxl.edited(base, ls_cycles=0, add=['FLAT .095 C1 C2 C3 C5 C4 C6'])
    hkl = survey.probe.hkl_text(base, d_min=1.0, seed=14)
    survey.run_one(tmp_path/'shelxl', 'case', text, hkl)
    dest = tmp_path/'takanawa'
    dest.mkdir()
    (dest/'t.ins').write_text(text)
    (dest/'t.hkl').write_text(hkl)
    job.run(str(dest/'t'), threads=1, stream=io.StringIO())
    reference = first_block((tmp_path/'shelxl'/'case'/'t.lst').read_text(encoding='latin-1'))
    actual = first_block((dest/'t.lst').read_text(encoding='latin-1'))
    assert 'FLAT C1 C2 C3 C6  etc.' in reference
    assert reference == actual


# None: no MORE instruction (shelxl's default MORE 1 writes the summary every cycle)
@pytest.mark.parametrize('more', [None, -1, 0, 1, 2, 3])
@pytest.mark.parametrize('cycles', [1, 2])
def test_dfix_cycle_summary_presence(tmp_path, more, cycles):
    base = survey.micro()
    more_line = [] if more is None else [f'MORE {more}']
    text = shelxl.edited(base, ls_cycles=cycles, add=more_line + ['DFIX 2 .04 C1 C2'])
    hkl = survey.probe.hkl_text(base, d_min=1.0, seed=14)
    survey.run_one(tmp_path/'shelxl', 'case', text, hkl)
    dest = tmp_path/'takanawa'
    dest.mkdir()
    (dest/'t.ins').write_text(text)
    (dest/'t.hkl').write_text(hkl)
    job.run(str(dest/'t'), threads=1, stream=io.StringIO())
    def occurrences(path):
        content = path.read_text(encoding='latin-1')
        return (re.findall(r'Disagreeable restraints before cycle\s+(\d+)', content),
                re.findall(r'Summary of restraints applied in cycle\s+(\d+)', content))
    assert occurrences(tmp_path/'shelxl'/'case'/'t.lst') == occurrences(dest/'t.lst')


@pytest.mark.parametrize('cycles,lines', [
    (0, ['MORE 3', 'SUMP 3 .01 1 2 1 3', 'SUMP -.2 .05 -2 2 1 3']),
    (1, ['SUMP 1 .01 1 2 1 3']),
])
def test_sump_first_block(tmp_path, cycles, lines):
    import probe_dfix_weights as weights
    base = weights.micro().replace('FVAR .8', 'FVAR .8 .6 .3')
    base = base.replace('11 0.025000', '21 0.025000', 1).replace('11 0.028000', '31 0.028000', 1)
    hkl = weights.data(base, dmin=1.1, seed=144)
    text = shelxl.edited(base, ls_cycles=cycles, add=lines)
    survey.run_one(tmp_path/'shelxl', 'case', text, hkl)
    dest = tmp_path/'takanawa'
    dest.mkdir()
    (dest/'t.ins').write_text(text)
    (dest/'t.hkl').write_text(hkl)
    job.run(str(dest/'t'), threads=1, stream=io.StringIO())
    assert first_block((tmp_path/'shelxl'/'case'/'t.lst').read_text(encoding='latin-1')) == first_block((dest/'t.lst').read_text(encoding='latin-1'))


@pytest.mark.parametrize('cycles', [0, 1])
def test_simu_isor_triclinic_first_block(tmp_path, cycles):
    base = survey.micro().replace('90 90 90', '75 105 80', 1)
    text = shelxl.edited(base, ls_cycles=cycles, add=[
        'MORE 3', 'ISOR .005 .01 C1 C2', 'SIMU .004 .008 2 C1 C2'])
    hkl = survey.probe.hkl_text(base, d_min=1.0, seed=14)
    survey.run_one(tmp_path/'shelxl', 'case', text, hkl)
    dest = tmp_path/'takanawa'
    dest.mkdir()
    (dest/'t.ins').write_text(text)
    (dest/'t.hkl').write_text(hkl)
    job.run(str(dest/'t'), threads=1, stream=io.StringIO())
    assert first_block((tmp_path/'shelxl'/'case'/'t.lst').read_text(encoding='latin-1')) == first_block((dest/'t.lst').read_text(encoding='latin-1'))


# ISOR rows are listed by sigma and then atom number, across commands and for
# duplicated atoms (the smaller sigma is used). C4 is left out: in this
# triclinic cell C4-C5 is a borderline bond (spec D-22), which changes
# whether C4 is terminal.
@pytest.mark.parametrize('commands', [
    ['ISOR .005 .01 C1', 'ISOR .004 .008 C2'],
    ['ISOR .004 .008 C2', 'ISOR .005 .01 C1'],
    ['ISOR .005 .01 C1 C2', 'ISOR .004 .008 C1'],
    ['ISOR .005 .01 C2 C1'],
    ['ISOR .005 .01 C3', 'ISOR .005 .01 C1'],
])
def test_isor_order_first_block(tmp_path, commands):
    base = survey.micro().replace('90 90 90', '75 105 80', 1)
    text = shelxl.edited(base, ls_cycles=0, add=['MORE 3'] + commands)
    hkl = survey.probe.hkl_text(base, d_min=1.0, seed=14)
    survey.run_one(tmp_path/'shelxl', 'case', text, hkl)
    dest = tmp_path/'takanawa'
    dest.mkdir()
    (dest/'t.ins').write_text(text)
    (dest/'t.hkl').write_text(hkl)
    job.run(str(dest/'t'), threads=1, stream=io.StringIO())
    assert first_block((tmp_path/'shelxl'/'case'/'t.lst').read_text(encoding='latin-1')) == first_block((dest/'t.lst').read_text(encoding='latin-1'))


def test_isor_part_first_block(tmp_path):
    base = survey.micro().replace('90 90 90', '75 105 80', 1)
    base = re.sub(r'(?m)^(C1 1 )', r'PART 1\n\1', base, count=1)
    base = re.sub(r'(?m)^(C2 1 )', r'PART 2\n\1', base, count=1)
    base = re.sub(r'(?m)^(C3 1 )', r'PART 0\n\1', base, count=1)
    text = shelxl.edited(base, ls_cycles=0, add=['MORE 3', 'ISOR .005 .01 C2 C3', 'ISOR .004 .008 C1'])
    hkl = survey.probe.hkl_text(base, d_min=1.0, seed=14)
    survey.run_one(tmp_path/'shelxl', 'case', text, hkl)
    dest = tmp_path/'takanawa'
    dest.mkdir()
    (dest/'t.ins').write_text(text)
    (dest/'t.hkl').write_text(hkl)
    job.run(str(dest/'t'), threads=1, stream=io.StringIO())
    reference = first_block((tmp_path/'shelxl'/'case'/'t.lst').read_text(encoding='latin-1'))
    assert 'ISOR U11 C1^a' in reference and 'ISOR U11 C2^b' in reference
    assert reference == first_block((dest/'t.lst').read_text(encoding='latin-1'))


@pytest.mark.parametrize(('kind', 'multiple'), [('DELU', False), ('RIGU', False), ('RIGU', True)])
def test_adp_pair_table_against_shelxl(tmp_path, kind, multiple):
    base = survey.micro()
    lines = base.splitlines()
    for i, line in enumerate(lines):
        fields = line.split()
        if fields and fields[0] in ('C1', 'C2'):
            fields[6] = '%.6f' % (float(fields[6]) + 10)
            fields[7] = '%.6f' % (float(fields[7]) + 10)
            lines[i+1] = ' ' + ' '.join('%.6f' % (float(x)+10) for x in lines[i+1].split())
            lines[i] = ' '.join(fields)
    base = '\n'.join(lines) + '\n'
    command = 'DELU .01 .02 C1 C2' if kind == 'DELU' else 'RIGU .001 .009 C1 C2'
    text = shelxl.edited(base, ls_cycles=0, add=['MORE 3', command] + ([command] if multiple else []))
    hkl = survey.probe.hkl_text(base, d_min=1.0, seed=14)
    survey.run_one(tmp_path/'shelxl', 'case', text, hkl)
    dest = tmp_path/'takanawa'; dest.mkdir()
    (dest/'t.ins').write_text(text); (dest/'t.hkl').write_text(hkl)
    job.run(str(dest/'t'), threads=1, stream=io.StringIO())
    ref = (tmp_path/'shelxl'/'case'/'t.lst').read_text(encoding='latin-1')
    got = (dest/'t.lst').read_text(encoding='latin-1')
    assert first_block(ref) == first_block(got)
    assert '    ' + kind + ' ' in first_block(got)
    assert ('DELU/RIGU restraint table order may differ from SHELXL' in got) == multiple


@pytest.mark.parametrize('selected', [False, True])
def test_simu_multiple_pairs_against_shelxl(tmp_path, selected):
    lines = survey.micro().splitlines()
    for i, line in enumerate(lines):
        fields = line.split()
        if fields and re.fullmatch(r'C\d+', fields[0]) and line.endswith('='):
            fields[6] = '%.6f' % (float(fields[6]) + 10)
            fields[7] = '%.6f' % (float(fields[7]) + 10)
            lines[i+1] = ' ' + ' '.join('%.6f' % (float(x)+10) for x in lines[i+1].split())
            lines[i] = ' '.join(fields)
    base = '\n'.join(lines) + '\n'
    command = 'SIMU .004 .008 2' + (' C1 C2 C3' if selected else '')
    text = shelxl.edited(base, ls_cycles=0, add=['MORE 3', command])
    hkl = survey.probe.hkl_text(base, d_min=1.0, seed=14)
    survey.run_one(tmp_path/'shelxl', 'case', text, hkl)
    dest = tmp_path/'takanawa'; dest.mkdir()
    (dest/'t.ins').write_text(text); (dest/'t.hkl').write_text(hkl)
    job.run(str(dest/'t'), threads=1, stream=io.StringIO())
    ref = (tmp_path/'shelxl'/'case'/'t.lst').read_text(encoding='latin-1')
    got = (dest/'t.lst').read_text(encoding='latin-1')
    assert first_block(ref) == first_block(got)
    assert first_block(got).count('SIMU U11') > 1
    assert ('SIMU restraint table order may differ from SHELXL' in got) == selected


def test_delu_multiple_instructions_warn_and_match_shelxl(tmp_path):
    base = survey.micro()
    text = shelxl.edited(base, ls_cycles=0, add=['MORE 3', 'DELU .01 .02 C1 C2',
                                                'DELU .01 .02 C4 C5'])
    hkl = survey.probe.hkl_text(base, d_min=1.0, seed=14)
    survey.run_one(tmp_path/'shelxl', 'case', text, hkl)
    dest = tmp_path/'takanawa'; dest.mkdir()
    (dest/'t.ins').write_text(text); (dest/'t.hkl').write_text(hkl)
    job.run(str(dest/'t'), threads=1, stream=io.StringIO())
    ref = (tmp_path/'shelxl'/'case'/'t.lst').read_text(encoding='latin-1')
    got = (dest/'t.lst').read_text(encoding='latin-1')
    assert first_block(ref) == first_block(got)
    assert 'DELU/RIGU restraint table order may differ from SHELXL' in got
