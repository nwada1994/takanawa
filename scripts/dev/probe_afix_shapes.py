"""Probe SHELXL AFIX fitting with synthetic coordinates (step 23)."""
import math
import random
from pathlib import Path

from smtbx.refinement.constraints.rigid import idealised_fragment
from takanawa.dev import shelxl
from takanawa.shelx import insfile
import sys
sys.path.insert(0, "scripts/dev")
import eadp_synth

ROOT = Path('out/afix-shapes')
SHAPES = {5: 'Cp', 6: 'Ph', 10: 'Cp*', 11: 'Naphthalene'}


def run(m, n, seed=1, distortion=.015):
    fragment = idealised_fragment()
    shape = fragment.generate_fragment(SHAPES[m], (1.42, 1.42 * 1.063) if m == 10 else None)
    rng = random.Random(seed)
    coords = [(0.4 + p.x / 15 + rng.uniform(-distortion, distortion),
               0.4 + p.y / 15 + rng.uniform(-distortion, distortion),
               0.4 + rng.uniform(-distortion, distortion)) for p in shape]
    head = ['TITL AFIX shape probe', 'CELL 0.71073 15 15 15 90 90 90',
            'ZERR 2 0 0 0 0 0 0', 'LATT 1', 'SFAC C', 'DISP $C .0033 .0016 0',
            f'UNIT {2*len(shape)}', 'L.S. 0', 'WGHT .05 .5', 'FVAR 1', f'AFIX {m*10+n}']
    atoms = ['C%d 1 %.7f %.7f %.7f 11 .04' % (i+1, *site)
             for i, site in enumerate(coords)]
    path = ROOT / ('probe_%d_%d_%d_%g' % (m, n, seed, distortion))
    path.mkdir(parents=True, exist_ok=True)
    (path / 'job.ins').write_text('\n'.join(head + atoms + ['AFIX 0', 'HKLF 4', 'END', '']))
    plain = [line for line in head if not line.startswith('AFIX ')] + atoms + ['HKLF 4', 'END', '']
    (path / 'job.hkl').write_text(eadp_synth.hkl('\n'.join(plain), d_min=1.0))
    proc = shelxl.run(path, 'job', flags=('-t1',), mem='2g', timeout=60)
    if not (path / 'job.res').exists():
        print(m, n, 'no res', proc.stdout[-1000:], flush=True)
        return
    parsed = insfile.read((path / 'job.res').read_text())
    fitted = fragment.fit(shape, [(15*x, 15*y, 15*z) for x, y, z in coords])
    differences = [math.dist(tuple(15*c.written for c in a.site), site)
                   for a, site in zip(parsed.atoms, fitted)]
    print(m, n, 'max difference', max(differences), 'atoms', len(parsed.atoms), flush=True)


if __name__ == '__main__':
    for m in SHAPES:
        for n in (6, 9):
            run(m, n)
