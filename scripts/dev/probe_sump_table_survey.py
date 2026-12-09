"""Observe SUMP table presentation in bounded SHELXL micro inputs."""
from pathlib import Path
import re
import probe_restraints_survey as survey
from takanawa.dev import shelxl

OUT = Path('out/restraint-table-2/sump/shelxl')
base = survey.micro().replace('FVAR .8', 'FVAR .8 .6 .3')
hkl = survey.probe.hkl_text(base, d_min=1.0, seed=14)
cases = {
    'more3': (0, ['MORE 3', 'SUMP 1 .01 1 2 1 3']),
    'more0': (0, ['MORE 0', 'SUMP 1 .01 1 2 1 3']),
    'negative': (0, ['MORE 3', 'SUMP -.2 .05 -2 2 1 3']),
    'multiple': (0, ['MORE 3', 'SUMP 1 .01 1 2 1 3', 'SUMP .8 .02 1 2 1 3']),
    'effective': (0, ['MORE 3', 'SUMP 3 .01 1 2 1 3']),
    'mixed': (0, ['MORE 3', 'SUMP 1 .01 1 2 1 3', 'DFIX 2 .04 C1 C2', 'CHIV 1 .1 C3']),
    'more0cycle': (1, ['MORE 0', 'SUMP 1 .01 1 2 1 3']),
}
for name, (cycles, instructions) in cases.items():
    text = shelxl.edited(base, ls_cycles=cycles, add=instructions)
    survey.run_one(OUT, name, text, hkl)
    listing = (OUT / name / 't.lst').read_text(encoding='latin-1')
    print('\nCASE', name, flush=True)
    for line in listing.splitlines():
        if re.search(r'before cycle|Summary of restraints|SUMP\s*$|^\s*Number|^ rms sigma|^ rms deviation|Restrained GooF', line):
            print(line, flush=True)
