"""Adjustment-only combinations with an inversion twin."""
import argparse
from pathlib import Path
from probe_twin_synth import case
from takanawa.dev import compare
from takanawa.shelx import policy

parser = argparse.ArgumentParser()
parser.add_argument('kind', choices=('DANG', 'SADI', 'FLAT', 'SIMU', 'DELU', 'RIGU', 'ISOR', 'DAMP', 'EADP', 'FVAR'))
args = parser.parse_args()
ins, hkl = case(80 if args.kind == "DAMP" else 79, .3)
commands = {
    'DANG': 'DANG 2.0 0.1 S1 O2',
    'SADI': 'SADI 0.1 S1 O2 C3 C4',
    'FLAT': 'FLAT 100 S1 O2 C3 C4',
    'SIMU': 'SIMU 0.04 0.08 5.0 S1 O2 C3 C4 S5 C6 O7',
    'DELU': 'BIND S1 O2\nDELU 0.04 0.08 S1 O2',
    'RIGU': 'BIND S1 O2\nRIGU 0.04 0.08 S1 O2',
    'ISOR': 'ISOR 0.1 0.2 S1 O2',
    'DAMP': 'DAMP 5 10',
    'EADP': 'EADP S1 S5',
    'FVAR': '',
}
if args.kind in ('SIMU', 'DELU', 'RIGU', 'ISOR'):
    import re
    ins = re.sub(r'(\b(?:S1|O2|C3|C4|S5|C6|O7)\s+\d+\s+\S+\s+\S+\s+\S+\s+\S+)\s+0\.03', r'\1 0.03 0.03 0.03 0 0 0', ins)
if args.kind == 'FVAR':
    ins = ins.replace('FVAR 1.0', 'FVAR 1.0 0.6').replace('S1 3 0.02974 0.10990 0.72576 11.00000', 'S1 3 0.02974 0.10990 0.72576 21.00000').replace('S5 3 0.74956 0.90260 0.45763 11.00000', 'S5 3 0.74956 0.90260 0.45763 -21.00000')
ins = ins.replace('TWIN\n', commands[args.kind] + '\nTWIN\n')
# Probe the existing calculation path before widening the product guard.
policy._check_twin = lambda *args: None
result = compare.compare(ins, hkl, Path('out/inversion-twin/combinations') / args.kind, mem='2g')
print(compare.format_comparison(result), flush=True)
