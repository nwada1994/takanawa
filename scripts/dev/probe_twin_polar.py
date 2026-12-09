"""Adjustment-only polar and small-fraction inversion twin comparisons."""
import argparse
from pathlib import Path
from probe_twin_synth import case
from takanawa.dev import compare

parser = argparse.ArgumentParser()
parser.add_argument('kind', choices=('polar', 'polar-untwinned', 'nonpolar'))
args = parser.parse_args()
symbol = 'P 21 21 21' if args.kind == 'nonpolar' else 'P 21'
ins, hkl = case(79, 0.0 if args.kind == 'polar-untwinned' else 0.01, symbol=symbol)
if args.kind == 'polar-untwinned':
    ins = ins.replace('TWIN\nBASF 0.2\n', '')
result = compare.compare(ins, hkl, Path('out/inversion-twin') / args.kind, mem='2g')
print(compare.format_comparison(result), flush=True)
