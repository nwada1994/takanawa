"""Compare FLAT-free product output with the merged main source tree."""
import re
import sys
from pathlib import Path
from restraint_table_parity_runner import run
from restraint_table_completion import completed
import probe_dfix_weights as p
from takanawa.dev import cifref

root = Path.cwd()
baseline = root / 'out/flat-table/baseline/src'
out = root / 'out/flat-table/main-parity'
base = p.micro()
hkl = p.data(base, dmin=1.1)
cases = {'none': [], 'dfix': ['MORE 3', 'DFIX 1.6 .02 C1 C2'],
         'dang': ['MORE 3', 'DANG 2.6 .07 C1 C3'],
         'sadi': ['MORE 3', 'SADI .02 C1 C2 C3 C4'],
         'chiv': ['MORE 3', 'CHIV .05 .1 C3']}
inputs = [(case, p.shelxl.edited(base, ls_cycles=5, add=commands), hkl)
          for case, commands in cases.items()]
for number in (() if '--saved' in sys.argv else ('2333601', '2506278')):
    deposit = cifref.read_deposit(root/'tests/data'/(number+'.cif'))
    inputs.append((number, p.shelxl.edited(deposit.res_text, ls_cycles=1,
                    drop={'ACTA', 'SAME', 'FLAT'}), deposit.hkl_text))
if '--saved' in sys.argv:
    inputs += [(number, None, None) for number in ('2333601', '2506278')]
pattern = re.compile(r'(?: Disagreeable restraints before cycle\s+\d+\n.*?\n\n\n)?'
                     r' Summary of restraints applied in cycle\s+\d+\n.*?\n\n\n', re.S)
for name, text, hkl in inputs:
    for version, src in [('main', baseline), ('flat', root/'src')]:
        directory = out/name/version
        if '--saved' not in sys.argv:
            directory.mkdir(parents=True, exist_ok=True)
            (directory/'t.ins').write_text(text, encoding='latin-1')
            (directory/'t.hkl').write_text(hkl, encoding='latin-1')
            for ext in ('res', 'fcf', 'lst'):
                (directory/('t.'+ext)).unlink(missing_ok=True)
            run(src, directory)
        completed(directory, takanawa=True)
    a, b = out/name/'main', out/name/'flat'
    for ext in ('res', 'fcf'):
        assert (a/('t.'+ext)).stat().st_size > 0
        assert (a/('t.'+ext)).read_bytes() == (b/('t.'+ext)).read_bytes(), (name, ext)
    la, lb = ((d/'t.lst').read_text(encoding='latin-1') for d in (a, b))
    blocks_a, blocks_b = pattern.findall(la), pattern.findall(lb)
    assert blocks_a == blocks_b, (name, 'table')
    if name in ('dfix', 'dang', 'sadi', 'chiv'):
        assert blocks_a, (name, 'missing tables')
    if name in ('2333601', '2506278'):
        assert not blocks_a and 'restraint tables omitted' in la and 'restraint tables omitted' in lb
    print(name, 'res/fcf identical, tables identical', len(blocks_a), flush=True)
