"""Pre-registered twin holdouts; results are not used for implementation tuning."""
import argparse
from pathlib import Path
from probe_twin_synth import case
from takanawa.dev import cifref, compare, shelxl

parser = argparse.ArgumentParser()
parser.add_argument('case', choices=('181', '193', '2020017', '2023184', '2023137'))
args = parser.parse_args()
if args.case in ('181', '193'):
    fraction = {'181': .2, '193': .35}[args.case]
    ins, hkl = case(int(args.case), fraction)
else:
    path = Path('tests/data/cod/stage4') / (args.case + '.cif')
    deposit = cifref.read_deposit(path)
    hkl = deposit.hkl_text
    if not hkl:
        raise RuntimeError('No embedded reflection data')
    ins = shelxl.edited(deposit.res_text, drop={'ACTA'})
report = compare.compare(ins, hkl, Path('out/inversion-twin/holdout') / args.case, mem='2g')
print(compare.format_comparison(report), flush=True)
