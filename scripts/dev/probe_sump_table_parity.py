"""Compare complete SUMP-free listings with the current main source tree."""
from pathlib import Path
import re
from restraint_table_parity_runner import run
import probe_dfix_weights as p
from takanawa.dev import shelxl

root = Path.cwd()
out = root/'out/restraint-table-2/sump/parity'
baseline = out/'main-source/src'
base = p.micro()
hkl = p.data(base, dmin=1.1, seed=144)
cases = {'none': [], 'dfix': ['DFIX 1.6 .02 C1 C2'],
         'mixed': ['MORE 3', 'DFIX -2 .05 C1 C2', 'DANG 3 .03 C1 C3',
                   'SADI .02 C1 C2 C2 C3 C3 C4', 'CHIV 1 .1 C3', 'FLAT .15 C1 C2 C3 C4'],
         'delu': ['DELU C1 C2 C3']}
for name, instructions in cases.items():
    text = shelxl.edited(base, ls_cycles=1, add=instructions)
    for variant, src in [('main', baseline), ('branch', root/'src')]:
        directory = out/name/variant
        directory.mkdir(parents=True, exist_ok=True)
        (directory/'t.ins').write_text(text, encoding='latin-1')
        (directory/'t.hkl').write_text(hkl, encoding='latin-1')
        run(src, directory, fixed_time=True)
    a, b = [(out/name/variant/'t.lst').read_bytes() for variant in ('main', 'branch')]
    if a != b:
        raise SystemExit(name + ': listing differs')
    print(name, 'listing byte-identical', flush=True)
