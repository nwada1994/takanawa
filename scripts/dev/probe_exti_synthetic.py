"""Converged synthetic extinction comparisons, with separate seeds."""
from pathlib import Path
import math
import sys
from takanawa.dev import compare
import probe_restraints_survey as survey

kind, seed = sys.argv[1], int(sys.argv[2])
base = survey.micro().replace('L.S. 1', 'L.S. 80')
if kind == 'p1':
    base = base.replace('LATT 1', 'LATT -1').replace('SFAC C\nDISP C 0 0 0\nUNIT 12',
           'SFAC C S\nDISP C 0 0 0\nDISP S .3 .8 0\nUNIT 5 1').replace('C1 1 ', 'C1 2 ')
hkl = survey.probe.hkl_text(base, d_min=1.0, seed=seed)
lines = []
for line in hkl.splitlines():
    try:
        h, k, l = (int(line[i:i+4]) for i in (0, 4, 8))
        intensity, sigma = float(line[12:20]), float(line[20:28])
        s = .71073 * math.sqrt((h/14)**2 + (k/15)**2 + (l/16)**2) / 2
        sin2 = 2 * s * math.sqrt(max(0, 1-s*s))
        intensity /= math.sqrt(1 + .00001 * max(intensity, 0) / sin2) if sin2 else 1
        lines.append(f'{h:4d}{k:4d}{l:4d}{intensity:8.2f}{sigma:8.2f}')
    except ValueError:
        lines.append(line)
ins = base.replace('FVAR .8', 'EXTI .02\nFVAR .8')
result = compare.compare(ins, '\n'.join(lines)+'\n', Path('out/exti/synthetic') / (kind+str(seed)), name='t', mem='2g')
print(compare.format_comparison(result, all_rows=True), flush=True)
