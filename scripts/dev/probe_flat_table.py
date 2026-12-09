"""Sequential SHELXL observations of FLAT listing rules."""
from pathlib import Path
import re
import sys
import probe_restraints_survey as survey
from takanawa.dev import shelxl

out = Path('out/flat-table/micro/shelxl')
base = survey.micro()
hkl = survey.probe.hkl_text(base, d_min=1.0, seed=14)
cases = {}
for more in (-1, 0, 1, 2, 3):
    cases[f'more{more}'] = (base, [f'MORE {more}', 'FLAT .15 C1 C2 C3 C4', 'FLAT .095 C1 C2 C3 C4', 'FLAT .07 C1 C2 C3 C4'])
cases.update({
    'first': (base, ['MORE 3', 'FLAT C1 C2 C3 C4 C5']),
    'second': (base, ['MORE 3', 'FLAT C1 C2 C3 C5 C4']),
    'partial_before': (base, ['FLAT .095 C1 C2 C3 C5 C4 C6']),
    'third': (base, ['MORE 3', 'FLAT C1 C2 C3 C4 C5 C6']),
    'tie': (base, ['MORE 3', 'FLAT C1 C2 C3 C4 C4']),
    'negative': (base, ['MORE 3', 'FLAT C1 C3 C2 C4']),
    'default_second_one': (base, ['FLAT .095 C1 C2 C3 C5 C4']),
    'default_second_two': (base, ['FLAT .05 C1 C2 C3 C5 C4']),
    'default_first_two': (base, ['FLAT .05 C1 C2 C3 C4 C5']),
    'n7': (base.replace('HKLF 4', 'C7 1 .18 .26 .2 11 .04\nHKLF 4'), ['MORE 3', 'FLAT C1 C2 C3 C4 C5 C6 C7']),
    'mixed': (base, ['MORE 3', 'FLAT C1 C2 C3 C4 C5 C6', 'CHIV 1 .1 C3', 'DFIX -2 .05 C1 C2', 'DFIX 2 .04 C3 C4', 'DANG 3 .03 C1 C3', 'SADI .02 C1 C2 C2 C3 C3 C4', 'FLAT C1 C2 C3 C4']),
    'large': (base.replace('CELL .71073 14 15 16', 'CELL .71073 42 45 48').replace('C2 1 0.246428571 0.133333333 0.125000000', 'C2 1 0.018 0.213333333 0.136250000').replace('C4 1 0.392857143 0.206666667 0.125000000', 'C4 1 0.303571429 0.480 0.136250000').replace('C5 1 0.303571429 0.306666667 0.156250000', 'C5 1 0.303571429 0.213333333 0.38625'), ['MORE 3', 'FLAT C3 C2 C4 C5']),
})
for name, (text, instructions) in cases.items():
    if len(sys.argv) > 1 and name not in sys.argv[1:]:
        continue
    if name == 'large':
        directory = out / name
        directory.mkdir(parents=True, exist_ok=True)
        (directory/'t.ins').write_text(shelxl.edited(text, ls_cycles=0, add=instructions))
        (directory/'t.hkl').write_text(hkl)
        result = shelxl.run(directory.resolve(), 't', flags=('-t1',), mem='2g', timeout=240)
        (directory/'stdout.txt').write_text(result.stdout + result.stderr)
        if result.returncode or 'Total elapsed time:' not in result.stdout:
            raise RuntimeError('SHELXL did not finish large case')
    else:
        survey.run_one(out, name, shelxl.edited(text, ls_cycles=0, add=instructions), hkl)
    lst = (out / name / 't.lst').read_text(encoding='latin-1')
    match = re.search(r'(?: Disagreeable restraints before cycle\s+1\n.*?\n\n\n)? Summary of restraints applied in cycle\s+1\n.*?\n\n\n', lst, re.S)
    print(name, '\n', match.group() if match else 'NO TABLE', flush=True)
