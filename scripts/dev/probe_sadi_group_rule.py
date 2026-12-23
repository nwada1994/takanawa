"""SADI with three or four distances: does the sigma_eff = max(sigma', |delta|/100) rule act per pair, or per group?

A research probe (no product code; step 18-1f, part 1).  The shelxl L.S. 1 cycle-1 esds of an input (micro template of
probe_restraint_weight_rule, data sigma x --noise) are compared with takanawa's su at the start of the same input, where
the SADI normal-equation weights are replaced by one of the hypotheses below (the rows of the group are all pairs
(i, j), delta_ij = d_j - d_i, weight lambda (2/m) / sigma_eff^2 in the normal equations):

  none      : sigma_eff = sigma' (takanawa today)
  pair      : sigma_eff,ij = max(sigma', |delta_ij| / 100); the factor 2/m stays outside
  pair_in   : weight 1 / max(sigma' sqrt(m/2), |delta_ij| / 100)^2  (2/m inside the max)
  group_max : sigma_eff = max(sigma', max_ij |delta_ij| / 100) for every row
  group_rms : sigma_eff = max(sigma', rms_ij |delta_ij| / 100) for every row
  dev       : sigma_eff,ij = max(sigma', (|d_i - mean| + |d_j - mean|) / 100)

The hypothesis that fits has tk/shelxl = 1.00 for every parameter (the control, no rule, gives .98 .. 1.01).

PYTHONPATH=src:scripts/dev <main env>/bin/python scripts/dev/probe_sadi_group_rule.py [--noise 20] [--reuse]
Output: out/restraint-weight-rule/sadi_group_noise<k>/, summary.json
"""
import argparse
import json
from itertools import combinations
from pathlib import Path

import numpy as np

import probe_restraint_weight_rule as rule
from takanawa import restraints

ROOT = Path('out/restraint-weight-rule')
S = rule.SITES

# name: (pairs, sigma' list).  Distances of the six micro atoms (A): 12 1.450, 23 1.453, 35 1.436, 34 1.267, 13 2.556, 45 2.016
GROUPS = {
    # one distance far from two nearly equal ones: pair deltas 0.003, 1.106, 1.103
    'g3_outlier': ([(1, 2), (2, 3), (1, 3)], (.0001, .02)),
    # all three a little different: deltas 0.014, 0.169, 0.183
    'g3_graded': ([(1, 2), (3, 5), (3, 4)], (.0001, .0012, .0017, .0025)),
    # four: three nearly equal, one 0.18 shorter: deltas 0.003 0.014 0.183 0.017 0.186 0.169
    'g4_one_short': ([(1, 2), (2, 3), (3, 5), (3, 4)], (.0001, .0012, .0017, .0025)),
    # four with one far outlier (4,5 = 2.016): deltas up to 0.75
    'g4_outlier': ([(1, 2), (2, 3), (3, 5), (4, 5)], (.0001, .002, .006)),
    # control: ordinary deltas below 100 sigma' (no rule)
    'g3_ctrl': ([(1, 2), (2, 3), (3, 5)], (.02,)),
}


def distances(pairs):
    return np.array([np.linalg.norm(S[a-1] - S[b-1]) for a, b in pairs])


def line(pairs):
    return lambda sg: 'SADI %g ' % sg + ' '.join('C%d C%d' % p for p in pairs)


def weights(hypothesis, m, sigma, delta, dists):
    """Normal-equation weights of the m(m-1)/2 rows (combinations order) under a hypothesis."""
    pairs = list(combinations(range(m), 2))
    lam = 2 / m
    if hypothesis == 'none':
        return np.full(len(delta), lam / sigma**2)
    if hypothesis == 'pair':
        return np.array([lam / max(sigma, abs(x) / 100)**2 for x in delta])
    if hypothesis == 'pair_in':
        return np.array([1 / max(sigma * np.sqrt(m / 2), abs(x) / 100)**2 for x in delta])
    if hypothesis == 'group_max':
        return np.full(len(delta), lam / max(sigma, np.max(np.abs(delta)) / 100)**2)
    if hypothesis == 'group_rms':
        return np.full(len(delta), lam / max(sigma, np.sqrt(np.mean(delta**2)) / 100)**2)
    if hypothesis == 'dev':
        dev = np.abs(dists - dists.mean())
        return np.array([lam / max(sigma, (dev[i] + dev[j]) / 100)**2 for i, j in pairs])
    raise ValueError(hypothesis)


HYPOTHESES = ('none', 'pair', 'pair_in', 'group_max', 'group_rms', 'dev')


def tk_su(directory, hypothesis, dists, sigma):
    original = restraints.evaluate_equivalent_distances

    def patched(groups, xs, rp, *more):
        rows = original(groups, xs, rp, *more)
        m = len(groups[0].pairs)
        rows.weights = weights(hypothesis, m, groups[0].sigma, rows.delta, dists)
        return rows
    restraints.evaluate_equivalent_distances = patched
    try:
        return rule.takanawa_su(directory)
    finally:
        restraints.evaluate_equivalent_distances = original


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--noise', type=float, default=20.)
    ap.add_argument('--reuse', action='store_true')
    ap.add_argument('--only', nargs='*')
    args = ap.parse_args()
    outdir = ROOT / ('sadi_group_noise%g' % args.noise)
    outdir.mkdir(parents=True, exist_ok=True)
    text, hkl = rule.micro_inputs(S, None, args.noise)
    results = []
    for name, (pairs, sigmas) in GROUPS.items():
        if args.only and name not in args.only:
            continue
        dists = distances(pairs)
        m = len(pairs)
        delta = np.array([dists[j] - dists[i] for i, j in combinations(range(m), 2)])
        atoms = sorted({'C%d' % k for p in pairs for k in p})
        for sigma in sigmas:
            tag = '%s_s%g' % (name, sigma)
            row, sh = rule.run(outdir, tag, text, hkl, line(pairs), sigma, args.reuse)
            keys_all = [k for k in sh if k != 'OSF' and sh[k][1] > 0]
            keys_grp = [k for k in keys_all if k.split()[-1] in atoms]
            info = dict(group=name, sigma=sigma, m=m, deltas=[round(float(x), 5) for x in delta],
                        delta_over_100=[round(abs(float(x)) / 100, 6) for x in delta],
                        goof=row['restrained_goof'], n_restraints=row['n_restraints'], hypotheses={})
            for h in HYPOTHESES:
                tk = tk_su(outdir / tag, h, dists, sigma)
                r_grp = [tk[k] / sh[k][1] for k in keys_grp if k in tk]
                r_all = [tk[k] / sh[k][1] for k in keys_all if k in tk]
                info['hypotheses'][h] = dict(grp_min=min(r_grp), grp_max=max(r_grp), all_min=min(r_all), all_max=max(r_all))
            results.append(info)
            print(json.dumps(dict(group=name, sigma=sigma, deltas_over_100=info['delta_over_100'],
                                  **{h: '%.3f-%.3f' % (v['grp_min'], v['grp_max']) for h, v in info['hypotheses'].items()})), flush=True)
            (outdir / 'summary.json').write_text(json.dumps(results, indent=1) + '\n')


if __name__ == '__main__':
    main()
