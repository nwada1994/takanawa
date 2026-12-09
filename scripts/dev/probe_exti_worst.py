"""Most Disagreeable Reflections of an extinction run: shelxl against takanawa.

The seed-14 tuning input with the intensity of the strongest reflections changed, so that
extinguished reflections reach the table.  Usage: probe_exti_worst.py NAME [FACTOR ...]
"""
import os
import re
import subprocess
import sys
from pathlib import Path

from takanawa.dev import shelxl

name = sys.argv[1]
factors = [float(v) for v in sys.argv[2:]] or [0.5, 2.0, 0.6, 1.8, 0.7, 1.5]
root = Path('out/exti/worst').resolve() / name
src = Path('out/exti/compare')
ins = (src / 't.ins').read_text()
rows = []
for line in (src / 't.hkl').read_text().splitlines():
    try:
        rows.append([int(line[0:4]), int(line[4:8]), int(line[8:12]),
                     float(line[12:20]), float(line[20:28])])
    except ValueError:
        rows.append(line)
data = [r for r in rows if isinstance(r, list) and not (r[0] == r[1] == r[2] == 0)]
strongest = sorted(data, key=lambda r: -r[3])[:len(factors)]
for r, f in zip(strongest, factors):
    r[3] *= f
hkl = '\n'.join(line if isinstance(line, str) else '%4d%4d%4d%8.2f%8.2f' % tuple(line)
                for line in rows) + '\n'
for who in ('shelxl', 'takanawa'):
    d = root / who
    d.mkdir(parents=True, exist_ok=True)
    (d / 't.ins').write_text(ins)
    (d / 't.hkl').write_text(hkl)
shelxl.run(root / 'shelxl', 't', flags=('-t1',), mem='2g', timeout=300)
env = os.environ | {'PYTHONPATH': str(Path('src').resolve()),
                    'OMP_NUM_THREADS': '1', 'OPENBLAS_NUM_THREADS': '1'}
subprocess.run([sys.executable, '-c', "from takanawa import job; job.run('t', threads=1)"],
               cwd=root / 'takanawa', env=env, stdout=subprocess.DEVNULL, check=True)


def table(path):
    lines = path.read_text(encoding='latin-1').splitlines()
    start = next(i for i, l in enumerate(lines) if 'Most Disagreeable' in l)
    out = []
    for l in lines[start:]:
        t = l.split()
        if len(t) == 8 and re.fullmatch(r'-?\d+', t[0]):
            out.append((tuple(int(v) for v in t[:3]), [float(v) for v in t[3:]]))
    return out


a, b = table(root / 'shelxl' / 't.lst'), table(root / 'takanawa' / 't.lst')
print('rows', len(a), len(b))
bad = 0
for (ha, va), (hb, vb) in zip(a, b):
    ok = ha == hb and all(abs(x - y) < 1.5e-2 + 1e-9 for x, y in zip(va, vb))
    bad += not ok
    if not ok:
        print('DIFF', ha, va, hb, vb)
print('rows differing', bad, 'of', min(len(a), len(b)))
