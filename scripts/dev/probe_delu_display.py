"""Observe DELU display thresholds and MORE using one synthetic pair."""
from pathlib import Path
import re
import probe_restraints_survey as p

base = p.micro()
hkl = p.probe.hkl_text(base, d_min=1.0, seed=14)
for more in (-1, 0, 1, 2, 3):
    for u in ('.0279', '.0280', '.0281'):
        text = base.replace('11 0.028000 0.037000', '11 '+u+' 0.037000')
        text = p.shelxl.edited(text, ls_cycles=0, add=['MORE '+str(more), 'DELU .001 C1 C2'])
        name = 'more%s-u%s' % (more, u[1:])
        output = Path('out/delu/display')
        p.run_one(output, name, text, hkl, reuse=True)
        listing = (output/name/'t.lst').read_text(encoding='latin-1')
        rows = re.findall(r'^\s+(-?\d+\.\d+)\s+(\d+\.\d+)\s+DELU\s+(\S+)\s+(\S+)', listing, re.M)
        print(name, rows, flush=True)
