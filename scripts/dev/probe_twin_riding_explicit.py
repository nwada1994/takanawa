"""Repeat adjustment cases with SHELXL's explicit AFIX output as input."""
import argparse
from pathlib import Path
from takanawa.dev import compare
from takanawa.shelx import policy

parser = argparse.ArgumentParser()
parser.add_argument('group', choices=('C13', 'C23', 'C33', 'C137', 'O147', 'C43', 'C93'))
args = parser.parse_args()
base = Path('out/inversion-twin/riding') / args.group / 'shelxl'
policy._check_twin = lambda *args: None
result = compare.compare((base / 'cmp.res').read_text(), (base / 'cmp.hkl').read_text(), Path('out/inversion-twin/riding-explicit') / args.group, mem='2g')
print(compare.format_comparison(result), flush=True)
