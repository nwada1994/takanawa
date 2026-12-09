"""Probe EXTI output and negative refinement using synthetic reflections."""
from pathlib import Path
import math
from takanawa.dev import shelxl
import probe_restraints_survey as survey

root = Path('out/exti/boundaries').resolve()
base = survey.micro().replace('L.S. 1', 'L.S. 0')
hkl = survey.probe.hkl_text(survey.micro(), d_min=1.0, seed=14)


def amplify(text):
    lines = []
    for line in text.splitlines():
        try:
            h, k, l = (int(line[i:i+4]) for i in (0, 4, 8))
            value, sigma = float(line[12:20]), float(line[20:28])
            dsq = (h/14)**2 + (k/15)**2 + (l/16)**2
            s = .71073 * math.sqrt(dsq) / 2
            sin2 = 2 * s * math.sqrt(max(0, 1-s*s))
            value *= math.sqrt(1 + .0005 * max(value, 0) / sin2) if sin2 else 1
            lines.append(f'{h:4d}{k:4d}{l:4d}{value:8.2f}{sigma:8.2f}')
        except ValueError:
            lines.append(line)
    return '\n'.join(lines) + '\n'


for name, instruction, data in (
    ('list4_plain', 'LIST 4', hkl),
    ('list4_exti', 'LIST 4\nEXTI .1', hkl),
    ('list6_plain', 'LIST 6', hkl),
    ('list6_exti', 'LIST 6\nEXTI .1', hkl),
    ('negative_shift', 'EXTI 0', amplify(hkl)),
    ('p1_list4_plain', 'LIST 4', hkl),
    ('p1_list4_exti', 'LIST 4\nEXTI .1', hkl),
    ('p1_list6_plain', 'LIST 6', hkl),
    ('p1_list6_exti', 'LIST 6\nEXTI .1', hkl),
):
    ins = base.replace('FVAR .8', instruction + '\nFVAR .8')
    if name.startswith('p1_'):
        ins = ins.replace('LATT 1', 'LATT -1').replace(
            'SFAC C\nDISP C 0 0 0\nUNIT 12',
            'SFAC C S\nDISP C 0 0 0\nDISP S .3 .8 0\nUNIT 5 1').replace('C1 1 ', 'C1 2 ')
    if name == 'negative_shift':
        ins = ins.replace('L.S. 0', 'L.S. 3')
    folder = root / name
    folder.mkdir(parents=True, exist_ok=True)
    (folder / 't.ins').write_text(ins, encoding='latin-1')
    (folder / 't.hkl').write_text(data, encoding='latin-1')
    result = shelxl.run(folder, 't', flags=('-t1',), mem='2g', timeout=180)
    (folder / 'stdout.txt').write_text(result.stdout + result.stderr)
    print(name, result.returncode, flush=True)
