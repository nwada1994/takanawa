"""Probe SIMU distance selection across a unit-cell boundary."""
from pathlib import Path
import probe_restraints_survey as survey
from takanawa.dev import shelxl

base = survey.micro()
lines = base.splitlines()
for i, line in enumerate(lines):
    if line.startswith('C1 1 '):
        parts = line.split(); parts[2:5] = ['.98', '.3', '.3']; lines[i] = ' '.join(parts)
    if line.startswith('C2 1 '):
        parts = line.split(); parts[2:5] = ['.02', '.3', '.3']; lines[i] = ' '.join(parts)
base = '\n'.join(lines)+'\n'
hkl = survey.probe.hkl_text(base, d_min=1.0, seed=14)
for name, commands in [('ordinary', ['SIMU .004 .008 2 C1 C2']), ('explicit', ['EQIV $1 X-1,Y,Z', 'SIMU .004 .008 2 C1 C2_$1']), ('all', ['SIMU .004 .008 2'])]:
    survey.run_one(Path('out/simu-isor/symmetry'), name, shelxl.edited(base, ls_cycles=0, add=['MORE 3']+commands), hkl)
