"""Measure DELU sigma for pairs connected by paths of different lengths."""
from pathlib import Path
import re
import probe_restraints_survey as p

base = p.micro()
hkl = p.probe.hkl_text(base, d_min=1.0, seed=14)
out = Path('out/delu/overlap-sigma')
for name, commands in [
    ('small_first', ['DELU .01 .02 C1 > C5']),
    ('small_second', ['DELU .02 .01 C1 > C5']),
    ('zero_second', ['DELU .01 0 C1 > C5']),
    ('zero_first', ['DELU 0 .01 C1 > C5']),
    ('square', ['FREE C3 C5', 'BIND C2 C5', 'DELU .01 .02 C2 > C5']),
    ('negative_first', ['DELU -.02 .01 C1 > C5']),
    ('negative_second', ['DELU .01 -.02 C1 > C5']),
]:
    text = p.shelxl.edited(base, ls_cycles=0, add=['MORE 3'] + commands)
    summary = p.run_one(out, name, text, hkl)
    listing = (out/name/'t.lst').read_text(encoding='latin-1')
    rows = re.findall(r'^\s+(-?\d+\.\d+)\s+(\d+\.\d+)\s+DELU\s+(C\d+)\s+(C\d+)', listing, re.M)
    print(name, rows, summary, flush=True)
