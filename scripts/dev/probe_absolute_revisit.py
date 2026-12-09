"""Bounded post-refinement hypotheses, using synthetic inputs only (L-5).

No parameter is searched or fitted to SHELXL output. Hypotheses are declared in
absolute-structure.md before evaluation. Output files stay under out/absolute.
"""
import argparse
import json
from pathlib import Path
from statistics import NormalDist

import numpy as np

from takanawa import job, reflections
from takanawa.dev import shelxl


def paired(path):
    refinement = job.refine_files(path).refinement
    ls = refinement.ls
    fo = ls.observations.fo_sq
    _, matches = fo.match_bijvoet_mates()
    i, j = np.asarray(matches.pairs(), dtype=int).T
    y = np.asarray(fo.data())
    sigma = np.asarray(fo.sigmas())
    f = np.asarray(ls.fc_sq.data()) * ls.scale_factor()
    a, b, s, t = y[i], y[j], sigma[i], sigma[j]
    q = (a-b)/(a+b)
    model = (f[i]-f[j])/(f[i]+f[j])
    variance = 4*(b*b*s*s+a*a*t*t)/(a+b)**4
    return refinement, (i, j), (a, b, s, t), q, model, variance


def fit(q, model, variance, mask, intercept=False):
    y, x, w = q[mask], model[mask], 1/variance[mask]
    design = np.column_stack((x, np.ones(len(x)))) if intercept else x[:, None]
    inverse = np.linalg.inv(design.T @ (w[:, None]*design))
    estimate = inverse @ (design.T @ (w*y))
    residual = (y-design@estimate)*np.sqrt(w)
    su = .5*np.sqrt(inverse[0, 0])
    return {'n': int(len(y)), 'x': float((1-estimate[0])/2), 'su': float(su),
            'residual_scale': float(np.sqrt(residual@residual/(len(y)-len(estimate)))),
            'intercept': float(estimate[1]) if intercept else 0.0}, residual


def quotient_hypothesis(path, hypothesis):
    refinement, (i, j), (a, b, s, t), q, model, variance = paired(path)
    mask = (a > 3*s) & (b > 3*t)
    if hypothesis == 2:
        mask = (a+b) > 3*np.sqrt(s*s+t*t)
    if hypothesis == 3:
        # Propagate the input WGHT intensity variances, retaining Q's observed
        # derivatives. These are variances on the scale of observed intensities.
        v = 1/np.asarray(refinement.ls.weights)
        variance = 4*(b*b*v[i]+a*a*v[j])/(a+b)**4
    if hypothesis == 4:
        variance = (s*s+t*t)/(a+b)**2
    result, residual = fit(q, model, variance, mask, intercept=hypothesis == 5)
    if hypothesis == 6:
        theoretical = np.array([NormalDist().inv_cdf((k+.5)/len(residual)) for k in range(len(residual))])
        empirical = np.sort(residual)
        central = np.abs(theoretical) < NormalDist().inv_cdf(.9)
        slope, offset = np.polyfit(theoretical[central], empirical[central], 1)
        result['npp_slope'] = float(slope)
        result['npp_su'] = float(result['su']*slope)
        selected = mask.copy()
        selected[mask] = np.abs(residual-offset) < 3*slope
        result['after_npp_outlier_diagnostic'], _ = fit(q, model, variance, selected)
    return result


def merge_probe(path):
    root = Path('out/absolute/reinvestigation/unequal_sigma_duplicates')
    root.mkdir(parents=True, exist_ok=True)
    rows = []
    for row in path.with_suffix('.hkl').read_text().splitlines():
        if tuple(int(row[k:k+4]) for k in (0, 4, 8)) == (0, 0, 0):
            continue
        sigma = float(row[20:28])
        rows.extend(row[:20] + '%8.2f' % (sigma*factor) for factor in (np.sqrt(1.25), np.sqrt(5)))
    rows.append('   0   0   0    0.00    0.00')
    (root/'x.ins').write_text(path.read_text())
    (root/'x.hkl').write_text('\n'.join(rows)+'\n')
    r = job.refine_files(root/'x.ins').refinement
    fo = r.ls.observations.fo_sq
    raw = reflections.read_hklf4((root/'x.hkl').read_text(), fo.crystal_symmetry())
    result = shelxl.run(root, 'x', flags=('-t1',), mem='2g', timeout=180)
    if result.returncode:
        raise RuntimeError(result.stderr)
    lines = [row for row in (root/'x.lst').read_text(encoding='latin-1').splitlines()
             if 'selected quotients' in row]
    return {'raw': raw.size(), 'merged': fo.size(), 'pairs': fo.n_bijvoet_pairs(), 'shelxl': lines}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('hypothesis', type=int, choices=range(1, 7))
    parser.add_argument('paths', nargs='+', type=Path)
    args = parser.parse_args()
    for path in args.paths:
        result = merge_probe(path) if args.hypothesis == 1 else quotient_hypothesis(path, args.hypothesis)
        print(json.dumps({'path': str(path), 'hypothesis': args.hypothesis, **result}), flush=True)


if __name__ == '__main__':
    main()
