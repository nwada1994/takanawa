"""Tuning cases for the review fixes of step L-3: run SHELXL and takanawa and compare the BOND part.

usage: probe_bond_listing_fix.py CASE [CASE ...]   (see CASES; output in out/bond-listing/fix/CASE)
"""
from __future__ import annotations

import difflib
import io
import re
import sys
from pathlib import Path

from takanawa import job
from takanawa.dev import shelxl

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import eadp_synth as S                      # noqa: E402
import probe_bond_table as source           # noqa: E402

ROOT = Path.cwd()
OUT = ROOT / 'out/bond-listing/fix'
P21C = 'P 1 21/c 1'
SECTIONS = ('Covalent radii and connectivity table', 'Operators for generating equivalent atoms',
            'Final Structure Factor Calculation', 'Most Disagreeable Reflections', 'Bond lengths and angles',
            'FMAP and GRID set by program', 'R1 =', 'Highest peak')


def base(cycles=8, extra=()):
    text = (source.cases()['base'].replace('L.S. 0', 'L.S. %d' % cycles)
            .replace('DELU\n', '').replace('SIMU .004 .008 2\n', ''))
    for line in extra:
        text = text.replace('HKLF 4', line + '\nHKLF 4', 1) if line.startswith('~') is False else text
    return text, source.survey.probe.hkl_text(source.survey.micro(), d_min=1., seed=14)


def with_lines(text, *lines):
    """Add instruction lines before the first atom (after FVAR is fine for SHELXL)."""
    return text.replace('FVAR', '\n'.join(lines) + '\nFVAR', 1)


def chain(seed=3, symbol=P21C, n=6, instructions=(), ls=40, **kw):
    text, _ = S.ins(symbol, seed, n=n, chain=True, instructions=list(instructions), ls=ls, **kw)
    return text, S.hkl(text, d_min=0.9, seed=seed)


def hchain(instructions, hfix, seed=3, symbol=P21C, n=6, ls=40, **kw):
    ins = list(hfix.split('\n')) + list(instructions)
    text, _ = S.ins(symbol, seed, n=n, chain=True, instructions=ins, ls=ls,
                    elements=('C', 'N', 'O', 'H'), pool=('C', 'C', 'C', 'N', 'O'), **kw)
    return text, S.hkl(text, d_min=0.9, seed=seed)


def ochain(instructions, seed=3, symbol=P21C, n=8, ls=40, oxygen=(8,), nitrogen=(), **kw):
    """A chain of n atoms, all C but the atoms of `oxygen` and `nitrogen` (1-based), with H atoms."""
    def edit(pairs):
        result = []
        for k, (name, line) in enumerate(pairs, 1):
            words = line.split()
            if k in oxygen:
                words[1] = '3'
            elif k in nitrogen:
                words[1] = '2'
            result.append((name, ' '.join(words) + line[len(line.rstrip()):] if False else line.replace(
                ' '.join(line.split()[:2]), ' '.join(words[:2]), 1)))
        return result
    text, _ = S.ins(symbol, seed, n=n, chain=True, instructions=list(instructions), ls=ls,
                    elements=('C', 'N', 'O', 'H'), pool=('C',), edit=edit, **kw)
    return text, S.hkl(text, d_min=0.9, seed=seed)


def from_res(source, replacements, ls=40, directory=None):
    """The shelxl .res of an earlier case (its H atoms are made and refined) as a new input with
    the AFIX codes replaced: replacements maps an 'AFIX nn' line start to the new code."""
    directory = Path(directory) if directory else OUT / source / 'shelxl'
    res = (directory / 't.res').read_text(encoding='latin-1')
    lines = []
    for line in res.splitlines():
        words = line.split()
        if words and words[0].upper() == 'AFIX' and words[1] in replacements:
            line = 'AFIX %s' % replacements[words[1]]
        lines.append(line)
    text = '\n'.join(lines) + '\n'
    text = re.sub(r'^L\.S\. \d+', 'L.S. %d' % ls, text, flags=re.M)
    return text, (directory / 't.hkl').read_text(encoding='latin-1')


def cod(label, cycles=15, add=('BOND $H',), drop=()):
    from takanawa.dev import cifref
    dep = cifref.read_deposit(ROOT / 'tests/data/cod' / (label + '.cif'))
    text = shelxl.edited(dep.res_text, drop={'ACTA', 'BOND', *drop}, ls_cycles=cycles, add=list(add))
    return shelxl.with_disp(text, dep.reference.dispersion), dep.hkl_text


def special_h(symbol='C 1 2/c 1', cell=(12.0, 9.0, 10.0, 90, 105, 90), centre=(0.0, 0.3, 0.25), sof='10.5',
              element='O', direction=(0.55, 0.0, 0.62), length=0.82, extra_atoms=2, seed=5, ls=30, flat=False,
              mixed_h=False):
    """An atom on a special position with one H at a general position (the H image by the site
    symmetry is bonded to it too), and a few C atoms elsewhere."""
    import math
    from cctbx import sgtbx, uctbx
    sg = sgtbx.space_group_info(symbol).group()
    uc = uctbx.unit_cell(cell)
    c = uc.orthogonalize(centre)
    norm = math.sqrt(sum(v * v for v in direction))
    h = uc.fractionalize(tuple(a + length * v / norm for a, v in zip(c, direction)))
    elements = ['C', 'O', 'H']
    counts = {'C': extra_atoms * len(sg.all_ops()), 'O': len(sg.all_ops()) // 2 if sof == '10.5' else len(sg.all_ops()),
              'H': len(sg.all_ops())}
    lines = S.header(cell, sg, elements, ls=ls, extra=['BOND $H'], fvar='1.0', units=counts)
    lines.append(S.atom_line('O1', 2, centre, sof=sof, iso=0.05))
    lines.append(S.atom_line('H1', 3, h, sof='11', iso=0.06))
    import random
    from cctbx import crystal, xray
    rng = random.Random(seed)
    cs = crystal.symmetry(unit_cell=uc, space_group=sg)
    placed = []
    for _attempt in range(5000):
        if placed:
            break
        c1 = [rng.random() for _ in range(3)]
        direction = [rng.gauss(0, 1) for _ in range(3)]
        norm = math.sqrt(sum(v * v for v in direction))
        c2 = uc.fractionalize(tuple(a + 1.45 * v / norm for a, v in zip(uc.orthogonalize(c1), direction)))
        trial = [[round(v, 5) for v in c1], [round(v, 5) for v in c2]][:extra_atoms]
        xs = xray.structure(crystal.special_position_settings(cs, min_distance_sym_equiv=0.5))
        for k, xyz in enumerate([centre, h] + trial):
            xs.add_scatterer(xray.scatterer(label='A%d' % k, site=xyz, u=0.03, scattering_type='C'))
        if xs.special_position_indices().size() > 1:
            continue
        table = xs.pair_asu_table(distance_cutoff=2.6).extract_pair_sym_table()
        if all((i < 2 and j < 2) or (i > 1 and j > 1) for i, row in enumerate(table) for j in row):
            placed = trial
    for k, xyz in enumerate(placed):
        lines.append(S.atom_line('C%d' % (k + 1), 1, xyz, iso=0.04))
    lines += ['HKLF 4', 'END', '']
    text = '\n'.join(lines)
    return text, S.hkl(text, d_min=0.9, seed=seed)


CASES = {}


def case(name):
    def register(function):
        CASES[name] = function
        return function
    return register


@case('fmap_bond')
def _():
    text, hkl = base(8)
    return with_lines(text, 'FMAP 2'), hkl


@case('bond_only')
def _():
    return base(8)


@case('fmap_only')
def _():
    text, hkl = base(8)
    return with_lines(text.replace('BOND\n', ''), 'FMAP 2'), hkl


@case('neither')
def _():
    text, hkl = base(8)
    return text.replace('BOND\n', ''), hkl


@case('rid')
def _():
    return ochain(['BOND $H', 'HFIX 43 {2}', 'HFIX 137 {1}', 'HFIX 23 {4}', 'HFIX 147 {8}'])


@case('rid_stretch')
def _():
    return from_res('rid', {'43': '44', '137': '138', '23': '24', '147': '148'})


@case('rid_free3')
def _():
    return from_res('rid', {'43': '3', '23': '3'})


@case('rid_m0_stretch')
def _():
    return from_res('rid', {'43': '4', '137': '8', '23': '4', '147': '8'})


@case('rid_m0_rotate')
def _():
    return from_res('rid', {'43': '3', '137': '7', '23': '3', '147': '7'})


@case('rid2')
def _():
    return ochain(['BOND $H', 'HFIX 33 {1}', 'HFIX 43 {2}', 'HFIX 147 {8}'])


@case('rid2_stretch')
def _():
    return from_res('rid2', {'33': '34', '43': '44', '147': '148'})


@case('rid3')
def _():
    return ochain(['BOND $H', 'HFIX 93 {1}', 'HFIX 23 {4}'])


@case('rid3_stretch')
def _():
    return from_res('rid3', {'93': '94', '23': '24'})


@case('rid4')
def _():
    return ochain(['BOND $H', 'HFIX 163 {1}', 'HFIX 23 {4}'])


@case('rid4_stretch')
def _():
    return from_res('rid4', {'163': '164', '23': '24'})


for _label in ('2243994', '2244034', '2244206', '2023249', '2243787', '1571068'):
    CASES['cod_' + _label] = (lambda label=_label: cod(label))


@case('h_axis')
def _():
    return special_h()


@case('h_mirror')
def _():
    return special_h('P 1 21/m 1', (9.0, 6.5, 8.0, 90, 100, 90), centre=(0.3, 0.25, 0.4), direction=(0.5, 0.45, 0.6))


@case('h_inversion')
def _():
    return special_h('P -1', (8.0, 9.0, 10.0, 80, 95, 100), centre=(0.0, 0.0, 0.0), direction=(0.5, 0.45, 0.6))


def zerr_case(symbol, errors, seed=3, n=6, cycles=20):
    text, hkl = chain(seed=seed, symbol=symbol, n=n, instructions=['BOND'], ls=cycles)
    return text.replace('ZERR 4 0.001 0.001 0.001 0 0 0', 'ZERR 4 ' + ' '.join(errors)), hkl


for _name, _symbol, _errors in (
        ('zerr_mono_a', P21C, '.001 .001 .001 .2 0 0'), ('zerr_mono_b', P21C, '.001 .001 .001 0 .2 0'),
        ('zerr_mono_c', P21C, '.001 .001 .001 0 0 .2'), ('zerr_orth_a', 'P b c a', '.001 .001 .001 .2 0 0'),
        ('zerr_orth_b', 'P b c a', '.001 .001 .001 0 .2 0'), ('zerr_orth_c', 'P b c a', '.001 .001 .001 0 0 .2'),
        ('zerr_tri', 'P -1', '.001 .001 .001 .2 .2 .2'),
        ('zerr_mono_0', P21C, '.001 .001 .001 0 0 0')):
    CASES[_name] = (lambda symbol=_symbol, errors=_errors: zerr_case(symbol, errors.split()))


def d_case(bond='BOND $H', element='D', cycles=0):
    text, hkl = base(cycles)
    text = (text.replace('SFAC C', 'SFAC C %s' % element).replace('DISP C 0 0 0', 'DISP C 0 0 0\nDISP %s 0 0 0' % element)
            .replace('UNIT 12', 'UNIT 12 2').replace('BOND\n', bond + '\n'))
    # one atom of the element 0.97 A from C1 (along x: a = 14 A)
    text = text.replace('C2 1 ', '%s1 2 0.211857143 0.133333333 0.125 11 0.03\nC2 1 ' % element, 1)
    return text, hkl


@case('d_atom')
def _():
    return d_case()


@case('d_atom_bond')
def _():
    return d_case(bond='BOND')


def bond_lines_case(*lines, cycles=0):
    text, hkl = base(cycles)
    return text.replace('BOND\n', '\n'.join(lines) + '\n', 1), hkl


for _name, _lines in (('bn_a', ('BOND', 'BOND C1')), ('bn_b', ('BOND C1', 'BOND')), ('bn_c', ('BOND $H C1',)),
                      ('bn_d', ('BOND C1 C2',)), ('bn_e', ('BOND C1', 'BOND $H')), ('bn_f', ('BOND $H', 'BOND 2')),
                      ('bn_g', ('BOND 1', 'BOND C1')), ('bn_h', ('BOND C1_0',))):
    CASES[_name] = (lambda lines=_lines: bond_lines_case(*lines))


def free_h_order(source='rid', parent='C4', targets=(('H4A', 1.05), ('H4B', 0.85)), ls=40, directory=None):
    """The shelxl .res of `source` with the riding H atoms of `parent` made free and put at other
    distances from it, so that the order of the atom list and that of the distances differ."""
    import math
    from cctbx import uctbx
    text, hkl = from_res(source, {}, ls=ls, directory=directory)
    lines = text.splitlines()
    cell = [float(v) for v in next(l for l in lines if l.startswith('CELL')).split()[2:8]]
    uc = uctbx.unit_cell(cell)
    names = dict(targets)
    out, site, drop = [], None, False
    for line in lines:
        words = line.split()
        if words and words[0].upper() == parent:
            site = [float(v) for v in words[2:5]]
        if words and words[0].upper() == 'AFIX' and words[1] == '23':
            drop = True
            continue
        if drop and words and words[0].upper() == 'AFIX':
            drop = False
            continue
        if words and words[0].upper() in names:
            xyz = [float(v) for v in words[2:5]]
            d = [a - b for a, b in zip(uc.orthogonalize(xyz), uc.orthogonalize(site))]
            norm = math.sqrt(sum(v * v for v in d))
            new = uc.fractionalize([b + names[words[0].upper()] * v / norm
                                    for b, v in zip(uc.orthogonalize(site), d)])
            line = '%s 4 %.6f %.6f %.6f 11.00000 0.05' % (words[0], *new)
        out.append(line)
    return '\n'.join(out) + '\n', hkl


@case('h_order')
def _():
    return free_h_order()


@case('h_order_rev')
def _():
    return free_h_order(targets=(('H4A', 0.85), ('H4B', 1.05)))


@case('tiny_su')
def _():
    text, hkl = base(8)
    for old in ('0.142857143 0.133333333 0.125000000', '0.246428571 0.133333333 0.125000000'):
        new = ' '.join('%.9f' % (10 + float(v)) for v in old.split())
        text = text.replace(old, new)
    return text.replace('ZERR 2 .001 .001 .001 0 0 0', 'ZERR 2 .0001 .0001 .0001 0 0 0'), hkl


def rigid_external(m=5, n=6, seed=31, distortion=.1, cycles=60, symbol='P -1', substituent=1.52):
    """A rigid ring (AFIX 56/59) with a substituent atom bonded to its first atom."""
    import math
    import random
    from cctbx import sgtbx, uctbx
    cell = (18, 20, 22, 90, 101, 90)
    rng = random.Random(seed)
    sg = sgtbx.space_group_info(symbol).group()
    uc = uctbx.unit_cell(cell)
    length = 1.42
    radius = length / (2 * math.sin(math.pi / m))
    points = [(7 + radius * math.cos(2 * math.pi * i / m), 8 + radius * math.sin(2 * math.pi * i / m), 10)
              for i in range(m)]
    out = (points[0][0] - 7, points[0][1] - 8)
    scale = (radius + substituent) / radius
    extra = [(7 + out[0] * scale, 8 + out[1] * scale, 10.3), (12.2, 15.7, 14.8), (6.1, 14.4, 5.3),
             (13.6, 5.9, 16.2), (3.6, 12.3, 17.9)]
    count = len(points)
    ideal = [uc.fractionalize(x) for x in points + extra]
    perturbed = [uc.fractionalize(tuple(x + rng.uniform(-distortion, distortion) for x in p))
                 for p in points] + ideal[count:]
    header = S.header(cell, sg, ['C'], ls=cycles, extra=['BOND'], units={'C': len(ideal) * len(sg.all_ops())})

    def atom(k, xyz):
        return S.atom_line('C%d' % (k + 1), 1, xyz, iso=.04)
    plain = '\n'.join(header + [atom(k, xyz) for k, xyz in enumerate(ideal)] + ['HKLF 4', 'END', ''])
    text = '\n'.join(header + ['AFIX %d' % (10 * m + n)] + [atom(k, xyz) for k, xyz in enumerate(perturbed[:count])]
                     + ['AFIX 0'] + [atom(k, xyz) for k, xyz in enumerate(perturbed[count:], count)]
                     + ['HKLF 4', 'END', ''])
    return text, S.hkl(plain, d_min=1.0, seed=seed)


@case('rigid_ext')
def _():
    return rigid_external()


@case('rigid_ext59')
def _():
    return rigid_external(m=5, n=9)


@case('no_bonds')
def _():
    text, hkl = base(0)
    # move C3..C6 away from each other and C1, C2 (a 14 x 15 x 16 cell): no pair within a bond
    text = text.replace('0.246428571 0.133333333 0.125000000', '0.60 0.60 0.60')
    text = text.replace('0.303571429 0.213333333 0.136250000', '0.85 0.20 0.50')
    text = text.replace('0.392857143 0.206666667 0.125000000', '0.30 0.80 0.90')
    text = text.replace('0.303571429 0.306666667 0.156250000', '0.45 0.45 0.20')
    text = text.replace('0.428571429 0.333333333 0.312500000', '0.70 0.35 0.75')
    return text, hkl


@case('h_only')
def _():
    text, hkl = special_h(extra_atoms=2)
    # the two C atoms of special_h are bonded; move C2 away so that no heavy-heavy bond is left
    lines = text.splitlines()
    for k, line in enumerate(lines):
        if line.startswith('C2 '):
            words = line.split()
            words[2:5] = ['%.5f' % ((float(words[2]) + 0.5) % 1), '%.5f' % ((float(words[3]) + 0.37) % 1), '%.5f' % ((float(words[4]) + 0.3) % 1)]
            lines[k] = ' '.join(words)
    return '\n'.join(lines) + '\n', hkl


@case('fmap_bond_grid')
def _():
    text, hkl = base(8)
    return with_lines(text, 'FMAP 2', 'GRID'), hkl


def run(name, text, hkl):
    dirs = [OUT / name / program for program in ('shelxl', 'takanawa')]
    for directory in dirs:
        directory.mkdir(parents=True, exist_ok=True)
        for old in directory.glob('t.*'):
            old.unlink()
        (directory / 't.ins').write_text(text, encoding='latin-1')
        (directory / 't.hkl').write_text(hkl, encoding='latin-1')
    proc = shelxl.run(dirs[0], 't', flags=('-t1',), mem='2g', timeout=600)
    stream = io.StringIO()
    rc = job.run(dirs[1] / 't', threads=1, stream=stream)
    (dirs[1] / 'stdout.txt').write_text(stream.getvalue(), encoding='latin-1')
    return dirs, proc.returncode, rc


def order(lst):
    result = []
    for number, line in enumerate(lst.splitlines(), 1):
        for key in SECTIONS:
            if key in line:
                result.append((number, key))
    return result


def bond_section(text):
    if ' Bond lengths and angles\n' not in text:
        return ''
    section = text.split(' Bond lengths and angles\n', 1)[1]
    return re.split(r'\n(?: R1 =| Selected torsion angles| Specified hydrogen bonds| Hydrogen bonds with'
                    r'| FMAP and GRID)', section, maxsplit=1)[0]


def compare(name, text, hkl):
    dirs, src, rc = run(name, text, hkl)
    lsts = [(d / 't.lst').read_text(encoding='latin-1') for d in dirs]
    print('==', name, 'rc', src, rc)
    for label, lst in zip(('shelxl', 'takanawa'), lsts):
        print(label, [(n, k.split()[0] + ('...' if len(k.split()) > 1 else '')) for n, k in order(lst)
                      if k in ('Bond lengths and angles', 'FMAP and GRID set by program', 'R1 =')])
    a, b = (bond_section(x).splitlines() for x in lsts)
    diff = list(difflib.unified_diff(a, b, 'shelxl', 'takanawa', lineterm='', n=0))
    print('BOND lines', len(a), len(b), 'diff lines', len(diff))
    print('\n'.join(diff[:60]))
    for label, lst in zip(('shelxl', 'takanawa'), lsts):
        shifts = re.findall(r'Mean shift/esd =\s+([-\d.]+)\s+Maximum =\s+([-\d.]+)', lst)
        print(label, 'last shift/esd (mean, max):', shifts[-1] if shifts else None)
    warn = [l for l in (dirs[1] / 'stdout.txt').read_text().splitlines() if 'Warning' in l]
    print('warnings:', *warn, sep='\n  ')


if __name__ == '__main__':
    for name in sys.argv[1:]:
        t, h = CASES[name]()
        compare(name, t, h)
