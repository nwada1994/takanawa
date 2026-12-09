"""Compare converged XNPD runs with SHELXL and matching XNPD-free controls.

Run with PYTHONPATH=src:scripts/dev:tests/shelxl and the project Python.
"""
from collections import Counter
import argparse
import json
from pathlib import Path

import npd_scenarios as npd
import probe_dfix_final as final


def check(result):
    if not result['converged'] or not any(row['ok'] is True for row in result['rows']):
        raise RuntimeError('Comparison did not converge or had no passing rows: ' + result['name'])


def failures(result):
    return Counter(json.dumps(row, sort_keys=True) for row in result['failures'])


out = Path('out/xnpd/converged')
out.mkdir(parents=True, exist_ok=True)
parser = argparse.ArgumentParser()
parser.add_argument('--cases', nargs='*')
args = parser.parse_args()
CASES = [('2023085', 'XNPD'), ('2244034', 'XNPD .002'), ('2244157', 'XNPD .002')]
if args.cases is not None and (not args.cases or set(args.cases) - {c for c, _ in CASES}):
    parser.error('--cases must name one or more of ' + ', '.join(c for c, _ in CASES))
for cif, command in CASES:
    if args.cases is not None and cif not in args.cases:
        continue
    ins, hkl = npd.base(cif, ls_cycles=40)
    control = final.run_case(out, cif + '_control', ins, hkl)
    result = final.run_case(out, cif, ins.replace('HKLF', command + '\nHKLF', 1), hkl)
    check(control)
    check(result)
    extra = failures(result) - failures(control)
    print(cif, 'control failures', len(control['failures']), 'XNPD failures',
          len(result['failures']), 'new failures', sum(extra.values()), flush=True)
    if extra:
        raise RuntimeError('XNPD comparison has failures absent from control: ' + cif)
