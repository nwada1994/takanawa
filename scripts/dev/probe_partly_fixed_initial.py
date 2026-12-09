"""Observe SHELXL partial coordinate fixes on the tuning microstructure."""
from pathlib import Path
import re
import sys

from takanawa.dev import shelxl

sys.path.insert(0, 'scripts/dev')
import probe_restraints_survey as survey

root = Path('out/partly-fixed/initial')
root.mkdir(parents=True, exist_ok=True)
base = survey.micro()
hkl = survey.probe.hkl_text(base, d_min=1.0, seed=14)
for case, axes in [('x', (0,)), ('xy', (0, 1)), ('z', (2,))]:
    lines = base.splitlines()
    i = next(i for i, line in enumerate(lines) if line.startswith('C1 1 '))
    parts = lines[i].split()
    for axis in axes:
        parts[2 + axis] = str(float(parts[2 + axis]) + 10)
    lines[i] = ' '.join(parts)
    folder = root / case
    folder.mkdir(exist_ok=True)
    (folder / 'cmp.ins').write_text('\n'.join(lines) + '\n')
    (folder / 'cmp.hkl').write_text(hkl)
    proc = shelxl.run(folder, 'cmp', flags=('-t1',), mem='2g', timeout=120)
    print(case, proc.returncode, flush=True)
    print('\n'.join(line for line in proc.stdout.splitlines() if 'parameters' in line or '**' in line), flush=True)
