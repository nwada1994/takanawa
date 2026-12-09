"""Compare SUMP-free product output of this branch with the merged main source tree.

Run from the worktree root:
    mkdir -p out/sump/main-source && git archive origin/main src | tar -x -C out/sump/main-source
    PYTHONPATH=src:scripts/dev <main env>/bin/python scripts/dev/probe_sump_parity.py
The .res, the .fcf and the restraint tables of the .lst must be byte-identical.
"""
import re
from pathlib import Path
from restraint_table_parity_runner import run
import probe_dfix_weights as p
from takanawa.dev import cifref

root = Path.cwd()
baseline = root / 'out/sump/main-source/src'
out = root / 'out/sump/parity'
base = p.micro()
hkl = p.data(base, dmin=1.1)
cases = {'none': [], 'dfix': ['MORE 3', 'DFIX 1.6 .02 C1 C2'],
         'dang': ['MORE 3', 'DANG 2.6 .07 C1 C3'],
         'sadi': ['MORE 3', 'SADI .02 C1 C2 C3 C4'],
         'chiv': ['MORE 3', 'CHIV .05 .1 C3'],
         'flat': ['MORE 3', 'FLAT .1 C1 C2 C3 C4'],
         'delu': ['MORE 3', 'DELU C1 C2 C3'],
         'free_variables': ['MORE 3', 'DFIX 1.6 .02 C1 C2'],
         # the target-only free variable that _undetermined_scalars looks at: fv2 is used by no atom
         'free_target_dfix': ['MORE 3', 'DFIX 21.5 .02 C1 C2'],
         'free_target_chiv': ['MORE 3', 'CHIV 21.5 .1 C3']}
inputs = []
for case, commands in cases.items():
    text = p.shelxl.edited(base, ls_cycles=5, add=commands)
    if case == 'free_variables':
        # free variables used by occupancies but no SUMP
        text = text.replace('FVAR .8', 'FVAR .8 .6 .3')
        text = text.replace('11 0.025000', '21 0.025000', 1)
        text = text.replace('11 0.028000', '31 0.028000', 1)
    if case.startswith('free_target'):
        text = text.replace('FVAR .8', 'FVAR .8 .7')
    inputs.append((case, text, hkl))
for number in ('2333601', '2506278'):
    deposit = cifref.read_deposit(root/'tests/data'/(number+'.cif'))
    inputs.append((number, p.shelxl.edited(deposit.res_text, ls_cycles=1,
                    drop={'ACTA', 'SAME', 'FLAT', 'DELU'}), deposit.hkl_text))
pattern = re.compile(r'(?: Disagreeable restraints before cycle\s+\d+\n.*?\n\n\n)?'
                     r' Summary of restraints applied in cycle\s+\d+\n.*?\n\n\n', re.S)
for name, text, hkl_text in inputs:
    for version, src in [('main', baseline), ('sump', root/'src')]:
        directory = out/name/version
        directory.mkdir(parents=True, exist_ok=True)
        (directory/'t.ins').write_text(text, encoding='latin-1')
        (directory/'t.hkl').write_text(hkl_text, encoding='latin-1')
        for ext in ('res', 'fcf', 'lst'):
            (directory/('t.'+ext)).unlink(missing_ok=True)
        run(src, directory)
    a, b = out/name/'main', out/name/'sump'
    for ext in ('res', 'fcf'):
        assert (a/('t.'+ext)).stat().st_size > 0
        assert (a/('t.'+ext)).read_bytes() == (b/('t.'+ext)).read_bytes(), (name, ext)
    la, lb = ((d/'t.lst').read_text(encoding='latin-1') for d in (a, b))
    blocks_a, blocks_b = pattern.findall(la), pattern.findall(lb)
    assert blocks_a == blocks_b, (name, 'table')
    if name in ('dfix', 'dang', 'sadi', 'chiv', 'flat', 'free_target_dfix', 'free_target_chiv'):
        assert blocks_a, (name, 'missing tables')
    if name in ('2333601', '2506278', 'delu'):
        assert not blocks_a and 'restraint tables omitted' in la and 'restraint tables omitted' in lb
    print(name, 'res/fcf identical, tables identical', len(blocks_a), flush=True)
