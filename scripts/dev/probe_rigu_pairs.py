"""Observe RIGU pair selection, defaults, and overlaps."""
from pathlib import Path
import re
import probe_restraint_weight_rule as p
from takanawa.dev import shelxl

out = Path('out/rigu/pairs')
text, hkl = p.micro_inputs(p.SITES, None, 1)
cases = {
    'chain': ['RIGU .003 .009 C1 C2 C3'],
    'endpoints': ['RIGU .003 .009 C1 C3'],
    'default': ['RIGU C1 C2 C3'],
    'defs': ['DEFS .02 .04 .008 .06', 'RIGU C1 C2 C3'],
    'global': ['RIGU'],
    'overlap': ['RIGU .003 .009 C1 C2 C3', 'RIGU .002 .01 C1 C2 C3'],
    'free': ['FREE C1 C2', 'RIGU .003 .009 C1 C2 C3'],
    'bind': ['BIND C1 C3', 'RIGU .003 .009 C1 C2 C3'],
    'conn': ['CONN 0 C2', 'RIGU .003 .009 C1 C2 C3'],
    'with_simu': ['RIGU', 'SIMU'],
}
for name, commands in cases.items():
    p.survey.run_one(out, name, shelxl.edited(text, ls_cycles=0, add=['MORE 3', *commands]), hkl, reuse=True)
    lst = (out/name/'t.lst').read_text(encoding='latin-1')
    for line in lst.splitlines():
        if re.search(r'\bRIGU\s+(?:zz|xz|yz)\b', line):
            print(name, line.strip(), flush=True)
