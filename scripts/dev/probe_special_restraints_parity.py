"""Compare unchanged cases to the step 22a base revision."""
from pathlib import Path
import re
from restraint_table_parity_runner import run
import probe_dfix_weights as p

root = Path.cwd()
out = root/'out/special-restraints/parity'
base = p.micro()
hkl = p.data(base, dmin=1.1)
cases = {'none': [], 'isor': ['ISOR .01 .02 C1 C2', 'MORE 3'],
         'simu': ['SIMU .01 .02 2 C1 C2', 'MORE 3'],
         'delu': ['DELU C1 C2', 'MORE 3'], 'flat': ['FLAT C1 C2 C3 C4', 'MORE 3']}
for name, commands in cases.items():
    text = p.shelxl.edited(base, ls_cycles=5, add=commands)
    for tag, src in [('base', root/'out/special-restraints/main/src'), ('current', root/'src')]:
        directory = out/name/tag
        directory.mkdir(parents=True, exist_ok=True)
        (directory/'t.ins').write_text(text, encoding='latin-1')
        (directory/'t.hkl').write_text(hkl, encoding='latin-1')
        run(src, directory, fixed_time=True)
    a, b = out/name/'base', out/name/'current'
    for ext in ('res', 'fcf', 'lst'):
        def normalized(path):
            lines = path.read_bytes().splitlines(keepends=True)
            return b''.join(line for line in lines if not re.search(
                rb'(Memory required|Maximum memory for data reduction|Total elapsed time|seconds|secs|finished at)', line, re.I))
        assert normalized(a/('t.'+ext)) == normalized(b/('t.'+ext)), (name, ext)
    print(name, 'res/fcf/lst identical after volatile lines removed', flush=True)
