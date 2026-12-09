"""Compare deposited structures with their original restraint instructions."""
import argparse
import json
from pathlib import Path

import probe_dfix_final as final
from takanawa.dev import cifref, shelxl

OUT = Path('out/restraint-combinations')


def run(number, cycles):
    paths = list(Path('tests/data').rglob(number + '.cif'))
    if len(paths) != 1:
        raise RuntimeError(f'Expected one CIF for {number}, found {len(paths)}')
    dep = cifref.read_deposit(paths[0])
    text = shelxl.edited(dep.res_text, drop={'ACTA'}, ls_cycles=cycles)
    text = shelxl.with_disp(text, dep.reference.dispersion)
    name = f'{number}-{cycles}'
    original_run = shelxl.run
    def long_run(*args, **kwargs):
        kwargs['timeout'] = 1800
        return original_run(*args, **kwargs)
    shelxl.run = long_run
    try:
        result = final.run_case(OUT, name, text, dep.hkl_text, statistics_only=cycles < 2)
    finally:
        shelxl.run = original_run
    compared = sum(row.get('ok') is True and not row.get('summary') for row in result['rows'])
    report = {key: result[key] for key in ('converged', 'last_shift', 'shelxl_last_shift',
              'n_restraints', 'restrained_goof', 'failures')}
    report.update(shelxl_n_restraints=result['shelxl']['n_restraints'],
                  shelxl_restrained_goof=result['shelxl']['restrained_goof'], compared=compared)
    report['passed'] = bool(report['converged'] and compared and not report['failures'] and
                            report['n_restraints'] == report['shelxl_n_restraints'])
    (OUT / (name + '.json')).write_text(json.dumps(report, indent=2) + '\n')
    print(name, json.dumps(report), flush=True)
    return report['passed']


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('number')
    parser.add_argument('--cycles', type=int, default=100)
    args = parser.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    raise SystemExit(0 if run(args.number, args.cycles) else 1)
