"""Held-out check of the SUMP weight rule, sigma_eff = max(sigma', |delta| f), f = 1/100, from saved shelxl output.

Not a new shelxl run.  The inputs are the saved split runs of probe_sump_match_conv.py
(out/sump/match/conv/split/shelxl/<COD>_s.0001 and _s.001: the same start FVAR .5 .4, delta .1, SUMP sigma
.0001 and .001).  These structures were not used to find the rule.

What tests the rule, and what does not:
  * the start has delta = .1 = 100 sigma' for sigma .001, so sigma_eff = sigma' there and the rule never acts
    in the .001 run; and the converged FVARs do not depend on the rule.  Only the first two cycles of
    the .0001 run depend on it.
  (a) first cycle: sigma_eff(sigma' .0001, delta .1) = sigma_eff(sigma' .001, delta .1) = .001, so the FVAR 2, 3 values and
      esd of the two runs agree, and the Restrained GooF differs (R uses 1/sigma'^2).  Read from the shelxl .lst.
  (b) second cycle: both runs start the cycle from the same FVARs (delta .025 to .036).  The ratio of the
      shelxl esd (s.0001 / s.001) is compared with the ratio of the takanawa L.S. 0 su, made from the
      converged s.001 model with FVAR 1-3 set to shelxl's cycle-1 values, SUMP sigma .0001 or .001, and the
      normal-equation weights replaced by 1/max(sigma', |delta| f)^2 for f = 0 (sigma' only), 1/120, 1/100, 1/80.
      Approximation: everything but FVAR in that start is the converged value.
  (c) first cycle, takanawa L.S. 0 from the real start (delta .1): the su ratio s.0001/s.001 with the rule and with sigma'.

PYTHONPATH=src:scripts/dev <main env>/bin/python scripts/dev/probe_sump_heldout_rule.py [--structures ...]
Output: out/sump/match/heldout/<COD>/..., summary.json, summary.md.  Exit 1 if (a) or the f = 1/100 comparison of (b) fails.
"""
import argparse
import json
from pathlib import Path
import re
import shutil
import sys

import numpy as np

from takanawa import job, restraints

SRC = Path('out/sump/match/conv/split/shelxl')
OUT = Path('out/sump/match/heldout')
STRUCTURES = ['1566848', '1572657', '2022833', '2022851', '2023294', '2244206']
FACTORS = (('sigma_prime', 0.0), ('1/120', 1 / 120), ('1/100', 1 / 100), ('1/80', 1 / 80))
TOLERANCE_B = .015        # |ratio(takanawa, f = 1/100) - ratio(shelxl)| (the largest seen is .012)
original = restraints.evaluate_sump


def variant(f):
    def evaluate(compiled, variables, gradients, n):
        rows = original(compiled, variables, gradients, n)
        if f is not None:
            sigma = 1 / np.sqrt(rows.reporting_weights)
            rows.weights = 1 / np.maximum(sigma, np.abs(rows.delta) * f) ** 2
        return rows
    return evaluate


def cycle(lst, n):
    m = re.search(r'Least-squares cycle +%d (.*?)(?:Least-squares cycle|\Z)' % n, lst, re.S)
    table = {int(k): (float(v), float(e)) for v, e, k in
             re.findall(r'^\s+\d+\s+(\S+)\s+(\S+)\s+\S+\s+FVAR\s+(\d+)', m.group(1), re.M)}
    osf = re.search(r'^\s+1\s+(\S+)\s+(\S+)\s+\S+\s+OSF', m.group(1), re.M)
    goof = re.search(r'Restrained GooF =\s*(\S+)', m.group(1))
    return table, float(osf.group(1)), float(goof.group(1))


def takanawa_su(directory, ins_text, hkl, f):
    directory.mkdir(parents=True, exist_ok=True)
    (directory / 't.ins').write_text(ins_text, encoding='latin-1')
    shutil.copy(hkl, directory / 't.hkl')
    (directory / 't.lst').unlink(missing_ok=True)
    restraints.evaluate_sump = variant(f)
    try:
        job.run(str(directory / 't'), threads=1)
    finally:
        restraints.evaluate_sump = original
    lst = (directory / 't.lst').read_text(encoding='latin-1')
    return {int(n): float(s) for n, v, s in re.findall(r'^ FVAR (\d+)\s+(\S+)\s+(\S+)', lst, re.M)}


def one(number):
    a_lst = (SRC / (number + '_s.0001') / 't.lst').read_text(encoding='latin-1')
    b_lst = (SRC / (number + '_s.001') / 't.lst').read_text(encoding='latin-1')
    hkl = SRC / (number + '_s.001') / 't.hkl'
    c1a, osf, goof_a = cycle(a_lst, 1)
    c1b, _, goof_b = cycle(b_lst, 1)
    c2a, _, _ = cycle(a_lst, 2)
    c2b, _, _ = cycle(b_lst, 2)
    row = dict(number=number,
               first=dict(fv2=[c1a[2], c1b[2]], fv3=[c1a[3], c1b[3]], goof=[goof_a, goof_b]),
               second_shelxl=[c2a[k][1] / c2b[k][1] for k in (2, 3)])
    fv2, fv3 = c1a[2][0], c1a[3][0]
    row['delta2'] = 1 - fv2 - fv3
    res = (SRC / (number + '_s.001') / 't.res').read_text(encoding='latin-1')
    res = re.sub(r'^L\.S\. \d+', 'L.S. 0', res, flags=re.M)
    res = re.sub(r'^FVAR .*$', 'FVAR %.5f %.5f %.5f' % (osf, fv2, fv3), res, count=1, flags=re.M)
    row['second_takanawa'] = {}
    for tag, f in FACTORS:
        su = {}
        for s in ('.0001', '.001'):
            text = re.sub(r'^SUMP .*$', 'SUMP 1 %s 1 2 1 3' % s, res, count=1, flags=re.M)
            su[s] = takanawa_su(OUT / number / 'cycle2' / ('%s_%s' % (tag.replace('/', '_'), s)), text, hkl, f)
        row['second_takanawa'][tag] = [su['.0001'][k] / su['.001'][k] for k in (2, 3)]
    start = {}
    for s in ('.0001', '.001'):
        text = (SRC / (number + '_s' + s) / 't.ins').read_text(encoding='latin-1')
        text = re.sub(r'^L\.S\. \d+', 'L.S. 0', text, flags=re.M)
        start[s] = text
    row['first_takanawa'] = {}
    for tag, f in (('rule', None), ('sigma_prime', 0.0)):
        su = {s: takanawa_su(OUT / number / 'start' / ('%s_%s' % (tag, s)), start[s], hkl, f) for s in start}
        row['first_takanawa'][tag] = [su['.0001'][k] / su['.001'][k] for k in (2, 3)]
    row['first_shelxl'] = [c1a[k][1] / c1b[k][1] for k in (2, 3)]
    return row


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--structures', nargs='*', default=STRUCTURES)
    args = parser.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    rows = []
    for number in args.structures:
        rows.append(one(number))
        print(json.dumps(rows[-1]), flush=True)
    (OUT / 'summary.json').write_text(json.dumps(rows, indent=2) + '\n')
    lines = ['(a) first cycle (shelxl .lst): the values and the esd of fv2 / fv3 (s.0001 | s.001), Restrained GooF (s.0001 / s.001)', '',
             '| structure | fv2 | fv3 | match | Restrained GooF |', '|---|---|---|---|---|']
    bad = []
    for r in rows:
        f = r['first']
        same = all(abs(f[k][0][i] - f[k][1][i]) <= 6e-5 * max(1, abs(f[k][0][i])) for k in ('fv2', 'fv3') for i in (0, 1))
        if not same or not f['goof'][0] > 2 * f['goof'][1]:
            bad.append((r['number'], 'a'))
        lines.append('| %s | %.5f (%.5f) | %.5f (%.5f) | %s | %.3f / %.3f |' % (
            r['number'], f['fv2'][0][0], f['fv2'][0][1], f['fv3'][0][0], f['fv3'][0][1],
            'yes' if same else 'no', *f['goof']))
    lines += ['', '(b) the esd ratio s.0001 / s.001 of the second cycle (fv2 / fv3)', '',
              '| structure | Δ | shelxl | ' + ' | '.join(t for t, _ in FACTORS) + ' |', '|---|---|---|' + '---|' * len(FACTORS)]
    for r in rows:
        cells = ['/'.join('%.3f' % x for x in r['second_takanawa'][t]) for t, _ in FACTORS]
        diff = max(abs(a - b) for a, b in zip(r['second_takanawa']['1/100'], r['second_shelxl']))
        r['diff_1_100'] = diff
        if diff > TOLERANCE_B:
            bad.append((r['number'], 'b', diff))
        lines.append('| %s | %.4f | %s | %s |' % (r['number'], r['delta2'], '/'.join('%.3f' % x for x in r['second_shelxl']),
                                                 ' | '.join(cells)))
    lines += ['', '(c) first cycle, the su ratio s.0001 / s.001 of the L.S. 0 of takanawa (starting Δ .1) (fv2 / fv3)', '',
              '| structure | the shelxl esd ratio | rule | σ′ as is |', '|---|---|---|---|']
    for r in rows:
        lines.append('| %s | %s | %s | %s |' % (r['number'], '/'.join('%.3f' % x for x in r['first_shelxl']),
                                               '/'.join('%.3f' % x for x in r['first_takanawa']['rule']),
                                               '/'.join('%.3f' % x for x in r['first_takanawa']['sigma_prime'])))
    (OUT / 'summary.md').write_text('\n'.join(lines) + '\n')
    print('\n'.join(lines))
    print('not matched:', bad)
    if bad:
        sys.exit(1)


if __name__ == '__main__':
    main()
