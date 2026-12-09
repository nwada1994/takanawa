"""L.S. 0 statistics (Restrained GooF, restraint count, the restraint table) against shelxl for the inputs of
probe_restraint_weight_rule, after the sigma_eff rule (step 18-1f).

The rule changes only the normal equations: at L.S. 0 R, the restrained GooF and the table must still be those of
shelxl.  A case counts only when the comparison has at least one row, no failure, and both programs report the same
number of restraints (at least 1); anything else is listed as NOT PASSED.

PYTHONPATH=src:scripts/dev <main env>/bin/python scripts/dev/probe_restraint_weight_ls0.py [--reuse]
Output: out/rwrule/ls0/, summary.json
"""
import argparse
import json
from pathlib import Path

import probe_dfix_final as final
import probe_restraint_weight_rule as rule
from takanawa.dev import shelxl

OUT = Path('out/rwrule/ls0')


def passed(result):
    """A comparison that counts: rows compared, no failure, equal restraint numbers >= 1."""
    return (len(result['rows']) >= 1 and not result['failures']
            and result['n_restraints'] == result['shelxl']['n_restraints'] >= 1)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--reuse', action='store_true')
    args = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    runs = [('micro', 20, rule.micro_cases()), ('micro', 1, rule.micro_cases()),
            ('cod2023204', 10, rule.cod_cases('2023204')), ('cod2023204', 1, rule.cod_cases('2023204'))]
    summary = []
    for template, noise, cases in runs:
        for case in cases:
            text, hkl = case['inputs'](noise)
            for factor in (1, 2):
                sigma = case['s1'] * factor
                name = '%s_n%g_%s_%s_%s_s%g' % (template, noise, case['cmd'], case['set'], case['kind'], sigma)
                ins = shelxl.edited(text, ls_cycles=0, add=['MORE 3', case['line'](sigma)])
                result = final.run_case(OUT, name, ins, hkl, args.reuse, statistics_only=True)
                ok = passed(result)
                summary.append(dict(name=name, passed=ok, n_restraints=result['n_restraints'],
                                    shelxl_n=result['shelxl']['n_restraints'], rows=len(result['rows']),
                                    failures=[f['item'] for f in result['failures']],
                                    restrained_goof=result['restrained_goof'],
                                    shelxl_restrained_goof=result['shelxl']['restrained_goof']))
                print(name, 'passed' if ok else 'NOT PASSED', flush=True)
                (OUT/'summary.json').write_text(json.dumps(summary, indent=1)+'\n')
    bad = [s for s in summary if not s['passed']]
    print('cases', len(summary), 'not passed', len(bad))
    for s in bad:
        print(s)


if __name__ == '__main__':
    main()
