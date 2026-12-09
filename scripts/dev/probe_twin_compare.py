"""Compare the guarded product path using the pre-registered synthetic cases."""
import argparse
from pathlib import Path
from probe_twin_synth import case
from takanawa.dev import compare

parser = argparse.ArgumentParser()
parser.add_argument('--fixed', action='store_true')
parser.add_argument('--dfix', action='store_true')
parser.add_argument('--sump', action='store_true')
parser.add_argument('--matrix', action='store_true')
parser.add_argument('--matrix9', action='store_true')
args = parser.parse_args()
ins, hkl = case(79, .3)
if args.matrix or args.matrix9:
    ins = ins.replace('TWIN\n', 'TWIN -1 0 0 0 -1 0 0 0 -1%s\n' % ('' if args.matrix9 else ' 2'))
if args.sump:
    ins = ins.replace('TWIN\n', 'SUMP 0.3 0.05 1 2\nTWIN\n')
if args.dfix:
    ins = ins.replace('TWIN\n', 'DFIX 1.6 0.02 S1 O2\nTWIN\n')
if args.fixed:
    ins = ins.replace('BASF 0.2\n', '')
result = compare.compare(ins, hkl, Path('out/inversion-twin/compare-matrix' if args.matrix or args.matrix9 else 'out/inversion-twin/compare-sump' if args.sump else ('out/inversion-twin/compare-dfix' if args.dfix else ('out/inversion-twin/compare-fixed' if args.fixed else 'out/inversion-twin/compare-refined'))), mem='2g')
print('notes', result.notes)
print(compare.format_comparison(result))
