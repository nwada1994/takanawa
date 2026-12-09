"""Reproducible, bounded SHELXL differential cases for stage 2.

Run from the repository root with PYTHONPATH=src:scripts/dev.  All output is
kept under out/; individual programs always receive separate directories.
"""
from __future__ import annotations

import argparse
import json
import random
import shutil
import re
from pathlib import Path

import probe_dfix_weights as p
import probe_dfix_final as final
from takanawa.dev import shelxl
from takanawa import job
from takanawa.shelx.policy import Refused

OUT = Path('out/differential-stage2')

# LATT 1 supplies inversion. These are generators of the listed point groups.
SYSTEMS = (
    ('triclinic', '14 15 16 75 105 80', ()),
    ('monoclinic', '14 15 16 90 110 90', ('-X,Y,-Z',)),
    ('orthorhombic', '14 15 16 90 90 90', ('-X,Y,-Z', 'X,-Y,-Z')),
    ('tetragonal', '15 15 16 90 90 90', ('-Y,X,Z',)),
    ('hexagonal', '15 15 16 90 90 120', ('X-Y,X,Z',)),
    ('cubic', '16 16 16 90 90 90', ('-Y,X,Z', 'Z,X,Y')),
)
RESTRAINTS = {
    'DFIX': 'DFIX 1.6 .04 C1 C2',
    'DANG': 'DANG 2.5 .08 C1 C3',
    'SADI': 'SADI .04 C1 C2 C2 C3',
    'FLAT': 'FLAT .1 C1 C2 C3 C4',
    'SIMU': 'SIMU .01 .02 2 C1 C2',
    'ISOR': 'ISOR .02 .04 C5',
    'DELU': 'DELU .01 .02 C1 C2',
    'RIGU': 'RIGU .004 .008 C1 C2',
    'CHIV': 'CHIV 0 .1 C3',
    'SAME': 'SAME C1 > C6\nSAME C7 > C12',
}
# Stage 3/4 and explicitly unsupported forms in spec section 5.
UNSUPPORTED = ('SPEC .2', 'MOVE 0 0 0',
               'EXTI .01', 'SWAT .1 2', 'TWIN -1 0 0 0 -1 0 0 0 1',
               'BASF .2', 'HKLF 5', 'MERG 0', 'MERG 1', 'MERG 4',
               'OMIT 1 50', 'WGHT .1 .2 .3', 'BUMP', 'ACTA',
               'AFIX 12', 'LIST 3', 'L.S. -1', 'SFAC C 1 2 3 4 5 6 7 8 9 10 11')


def generate(seed: int, unsupported: bool = False):
    rng = random.Random(seed)
    if seed >= 200 and not unsupported:
        # Isolated tetrahedral, methylene, planar and rotating methyl groups.
        # HFIX and explicit bond-table edits cannot be combined at this stage.
        import hinputs
        text, _ = hinputs.synthetic(['C13', 'C23', 'C43', 'C137'])
        text = text.replace('UNIT ', 'DISP C 0 0 0\nDISP H 0 0 0\nUNIT ', 1)
        commands = ['DFIX 1.53 .05 C1 Z001', 'DANG 2.5 .1 Z001 Z002']
        if seed % 2:
            commands.append('SADI .04 C1 Z001 C2 Z004')
        text = shelxl.edited(text, add=commands)
        hkl = p.data(text, dmin=2.0, seed=10000 + seed)
        return text, hkl, dict(seed=seed, system='triclinic P1',
                               restraints=[c.split()[0] for c in commands],
                               unsupported=None, variant='HFIX 13/23/43/137',
                               expected='supported', known='I-9')
    system, cell, sym = SYSTEMS[0 if unsupported else seed % len(SYSTEMS)]
    text = p.micro()
    text = re.sub(r'(?m)^CELL .*$', 'CELL .71073 ' + cell, text)
    # Each supplied symmetry operation must explicitly list every non-inversion
    # operation; complete the group using cctbx instead of assuming closure.
    from cctbx import sgtbx
    group = sgtbx.space_group()
    for op in sym:
        group.expand_smx(sgtbx.rt_mx(op))
    ops = [str(op).upper() for op in group if str(op).lower() != 'x,y,z']
    noncentric = seed >= 160 and seed % 6 == 2 and not unsupported
    latt = 'LATT -1' if noncentric else 'LATT 1'
    text = text.replace('LATT 1', latt + ''.join('\nSYMM ' + op for op in ops))
    text = re.sub(r'(?m)^UNIT .*$', 'UNIT %d' % ((12 if noncentric else 24) * len(group)), text)
    lines = text.splitlines()
    for i, line in enumerate(lines):
        if re.match(r'^C[1-6] 1 ', line):
            fields = line.split()
            for axis in (2, 3, 4):
                fields[axis] = '%.9f' % (float(fields[axis]) + rng.uniform(-.012, .012) + ((.14, .22, .32)[axis - 2] if system == 'cubic' else 0))
            lines[i] = ' '.join(fields)
    copies = []
    for i, line in enumerate(lines):
        if re.match(r'^C[1-6] 1 ', line):
            fields = line.split()
            fields[0] = 'C%d' % (int(fields[0][1:]) + 6)
            for axis, delta in zip((2, 3, 4), (.42, .35, .31)):
                fields[axis] = '%.9f' % ((float(fields[axis]) + delta) % 1)
            copies += [' '.join(fields), lines[i + 1]]
    lines[lines.index('HKLF 4'):lines.index('HKLF 4')] = copies
    if system == 'cubic' and seed >= 120:
        # Reposition the molecule, with modest per-atom jitter, away from
        # symmetry axes and very short contacts.
        import numpy as np
        full_group = sgtbx.space_group(group)
        full_group.expand_smx(sgtbx.rt_mx('-x,-y,-z'))
        indices = [i for i, line in enumerate(lines) if re.match(r'^C[0-9]+ 1 ', line)]
        positions = np.array([[float(x) for x in lines[i].split()[2:5]] for i in indices])
        transforms = []
        for op in full_group:
            rotation = np.asarray(op.r().as_double()).reshape(3, 3)
            translation = np.asarray(op.t().as_double())
            transforms.append((rotation, translation))
        for _ in range(3000):
            shift = np.array([rng.random() for _ in range(3)])
            jitter = np.array([[rng.uniform(-.025, .025) for _ in range(3)]
                               for _ in indices])
            sites = (positions + shift + jitter) % 1
            closest = 1e9
            for rotation, translation in transforms:
                images = (sites @ rotation.T + translation) % 1
                delta = sites[:, None, :] - images[None, :, :]
                delta -= np.round(delta)
                distances = np.linalg.norm(delta * 16, axis=2)
                distances[distances < 1e-8] = 1e9
                closest = min(closest, float(distances.min()))
            if closest > .5:
                for i, site in zip(indices, sites):
                    fields = lines[i].split()
                    fields[2:5] = ['%.9f' % v for v in site]
                    lines[i] = ' '.join(fields)
                break
        else:
            raise ValueError('Could not place cubic structure away from symmetry contacts')
    special = seed >= 160 and seed % 12 == 7 and not unsupported
    if special:
        for i, line in enumerate(lines):
            if line.startswith('C1 1 '):
                fields = line.split()
                fields[2], fields[4], fields[5] = '0', '0', '10.5'
                lines[i] = ' '.join(fields)
                break
    text = '\n'.join(lines) + '\n'
    chosen = (['DFIX', 'SIMU'] if unsupported else
              rng.sample(list(RESTRAINTS), rng.randint(2, 5)))
    if special:
        chosen = ['DFIX', 'DANG']
    commands = [RESTRAINTS[name] for name in chosen]
    commands += ['BIND C4 C5', 'BIND C10 C11']
    if seed % 3 == 0:
        commands += ['XNPD .001']
    if seed % 4 == 0:
        commands += ['OMIT 1 0 0']
    text = shelxl.edited(text, add=commands)
    variant = 'special position' if special else ('noncentrosymmetric 222' if noncentric else 'base')
    if 100 <= seed < 160 and seed % 3 == 0 and not unsupported:
        # Disordered copies have independent populations constrained to sum to 1.
        # CHIV with PART is explicitly rejected by the current implementation.
        # SAME ranges cover both disorder parts and are outside the supported
        # subset; do not accidentally generate them as supported cases.
        text = shelxl.edited(text, drop={'CHIV', 'SAME'}, add=['SUMP 1 .01 1 2 1 3'])
        chosen = [name for name in chosen if name not in ('CHIV', 'SAME')] + ['SUMP']
        text = re.sub(r'(?m)^(FVAR \S+)$', r'\1 .6 .4', text)
        text = text.replace('C7 1 ', 'PART 1 21\nC7 1 ', 1)
        text = text.replace('C8 1 ', 'PART 2 31\nC8 1 ', 1)
        text = text.replace('C9 1 ', 'PART 0\nC9 1 ', 1)
        variant = 'PART/FVAR/SUMP'
    if 100 <= seed < 160 and seed % 3 == 1 and not unsupported:
        text = text.replace('C1 1 ', 'RESI 1 LIG\nC1 1 ', 1)
        text = text.replace('C7 1 ', 'RESI 0\nC7 1 ', 1)
        # Explicitly identify every atom from the first residue in commands.
        for name in ('C1', 'C2', 'C3', 'C4', 'C5', 'C6'):
            pattern = r'(?m)^(DFIX|DANG|SADI|FLAT|CHIV|SIMU|ISOR|DELU|RIGU|SAME|BIND)( .*)$'
            text = re.sub(pattern, lambda m: m.group(1) + re.sub(
                r'\b' + name + r'\b(?!_)', name + '_1', m.group(2)), text)
        variant = 'RESI'
    if seed % 12 == 1:
        text = text.replace('WGHT .03 .5', 'WGHT 3.0D-2 .50')
    if seed % 5 == 0:
        text = text.replace('L.S. 1', 'CGLS 1')
    hkl = p.data(text, dmin=1.1, seed=10000 + seed)
    feature = None
    if unsupported:
        feature = UNSUPPORTED[seed % len(UNSUPPORTED)]
        if feature.startswith(('HKLF ', 'L.S. ', 'SFAC ')):
            keyword = feature.split()[0]
            text = re.sub(r'(?m)^' + re.escape(keyword) + r' .*$', feature, text, count=1)
        else:
            text = shelxl.edited(text, add=[feature])
    return text, hkl, dict(seed=seed, system=system, restraints=chosen,
                           unsupported=feature, variant=variant, expected='error' if unsupported else 'supported')


def run(seed, cycles, output=OUT):
    text, hkl, metadata = generate(seed)
    # edited replaces CGLS too; restore it to exercise the requested solver.
    text = shelxl.edited(text, ls_cycles=cycles)
    if seed % 5 == 0:
        text = text.replace('L.S. %d' % cycles, 'CGLS %d' % cycles)
    result = final.run_case(output, '%03d-%d' % (seed, cycles), text, hkl,
                            statistics_only=cycles == 0)
    compared = sum(row.get('ok') is True and (cycles == 0 or not row.get('summary')) for row in result['rows'])
    good = (metadata.get('known') != 'I-9' and not result['failures'] and compared > 0 and
            result['n_restraints'] == result['shelxl']['n_restraints'] and
            (cycles == 0 or result['converged']))
    return dict(metadata=metadata, cycles=cycles, passed=good, compared=compared,
                result=result)



def run_unsupported(seed, output=OUT):
    text, hkl, metadata = generate(seed, unsupported=True)
    name = 'unsupported-%03d' % seed
    sd, td = (output / program / name for program in ('shelxl', 'takanawa'))
    for directory in (sd, td):
        if directory.exists():
            shutil.rmtree(directory)
        directory.mkdir(parents=True)
        (directory / 't.ins').write_text(text, encoding='latin-1')
        (directory / 't.hkl').write_text(hkl, encoding='latin-1')
    reference = shelxl.run(sd.resolve(), 't', flags=('-t1',), mem='2g', timeout=120)
    (sd / 'stdout.txt').write_text(reference.stdout + reference.stderr)
    if reference.returncode:
        raise RuntimeError('SHELXL launcher exit %d' % reference.returncode)
    listing = shelxl.read_listing((sd / 't.lst').read_text(encoding='latin-1'))
    try:
        job.refine_files(td / 't.ins', strict=True)
    except Exception as exc:
        rejection = '%s: %s' % (type(exc).__name__, exc)
        refused = isinstance(exc, Refused)
    else:
        rejection = None
        refused = False
    accepted = bool((sd / 't.res').exists() and (sd / 't.res').stat().st_size
                    and listing.goof is not None)
    return dict(metadata=metadata, passed=refused,
                takanawa_error=rejection, shelxl_accepted=accepted,
                shelxl_messages=listing.errors)

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--seeds', type=int, nargs='+', required=True)
    parser.add_argument('--unsupported', action='store_true')
    parser.add_argument('--cycles', type=int, default=100)
    parser.add_argument('--output', type=Path, default=OUT)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    failed = False
    for seed in args.seeds:
        try:
            result = (run_unsupported(seed, args.output) if args.unsupported
                      else run(seed, args.cycles, args.output))
        except Exception as exc:
            result = dict(seed=seed, cycles=args.cycles, passed=False,
                          error='%s: %s' % (type(exc).__name__, exc))
        (args.output / (('unsupported-%03d.json' % seed) if args.unsupported else ('%03d-%d.json' % (seed, args.cycles)))).write_text(
            json.dumps(result, indent=2) + '\n')
        print(json.dumps({k: v for k, v in result.items() if k != 'result'}), flush=True)
        failed |= not result['passed']
    raise SystemExit(int(failed))


if __name__ == '__main__':
    main()
