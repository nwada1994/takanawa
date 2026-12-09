"""Measure RIGU and DELU rows in non-orthogonal cells (step 16-3, triclinic).

A central C1 with a large anisotropic U and up to 12 neighbours at 1.5 A in
chosen Cartesian directions.  `measure()` runs SHELXL (L.S. 0, MORE 3) for a
base input and, optionally, for inputs in which one Ucif component of C1 is
changed, and returns the printed RIGU and DELU rows.  SHELXL is run through
probe_restraints_survey.run_one (project lock, -t1, 2 GB), one at a time.

Run from the worktree:
  PYTHONPATH=src:scripts/dev ~/claude/takanawa/env/bin/python \
      scripts/dev/probe_rigu_triclinic.py smoke
Output below out/rigu-triclinic/ (not in git).
"""
from __future__ import annotations

import json
import re
import sys
from pathlib import Path

import numpy as np
from cctbx import uctbx

import probe_restraints_survey as survey

OUT = Path('out/rigu-triclinic')
ROW = re.compile(r'^\s+(-?\d*\.\d+)\s+(\d*\.\d+)\s+(RIGU (?:zz|xz|yz)|DELU)\s+(\S+)\s+(\S+)\s*$', re.M)
DIRECTIONS = np.array([(1, 0, 0), (0, 1, 0), (0, 0, 1), (1, 1, 0), (1, 0, 1), (0, 1, 1),
                       (-1, 1, 0), (-1, 0, 1), (0, -1, 1), (2, -1, 1), (-1, 2, 1), (1, -1, 2)], float)
SHELX_ORDER = ('U11', 'U22', 'U33', 'U23', 'U13', 'U12')


def unit(v):
    v = np.asarray(v, float)
    return v / np.linalg.norm(v)


def cell_matrices(params):
    cell = uctbx.unit_cell(tuple(params))
    O = np.array(cell.orthogonalization_matrix()).reshape(3, 3)
    N = np.diag(cell.reciprocal().parameters()[:3])
    return cell, O, N


def u_matrix(u):
    """SHELX order U11 U22 U33 U23 U13 U12 -> symmetric 3x3."""
    a, b, c, d, e, f = u
    return np.array([[a, f, e], [f, b, d], [e, d, c]], float)


def structure_text(params, directions, u_center, u_other=(.05, .05, .05, 0, 0, 0),
                   distance=1.5, center=(.4, .4, .4), extra=None):
    """Return (.ins text, fractional sites, Ucif list).  `extra` maps atom index -> Ucif."""
    cell, O, N = cell_matrices(params)
    center = np.asarray(center, float)
    sites = [center] + [center + np.linalg.solve(O, distance * unit(d)) for d in directions]
    us = [np.asarray(u_center, float)] + [np.asarray(u_other, float) for _ in directions]
    for i, u in (extra or {}).items():
        us[i] = np.asarray(u, float)
    lines = ['TITL rigu triclinic',
             'CELL .71073 %s' % ' '.join('%.6f' % x for x in params),
             'ZERR 2 .001 .001 .001 0 0 0', 'LATT 1', 'SFAC C', 'DISP C 0 0 0',
             'UNIT %d' % (2 * len(sites)), 'L.S. 0', 'WGHT .03 .5', 'FVAR .8']
    for i, (site, u) in enumerate(zip(sites, us)):
        lines.append('C%d 1 %s 11 %s =\n %s' % (
            i + 1, ' '.join('%.9f' % x for x in site),
            ' '.join('%.6f' % x for x in u[:2]), ' '.join('%.6f' % x for x in u[2:])))
    return '\n'.join(lines + ['HKLF 4', 'END', '']), np.array(sites), [u.copy() for u in us]


def parse_rows(lst):
    rows = []
    for value, sigma, kind, a, b in ROW.findall(lst):
        rows.append(dict(kind=kind.replace('RIGU ', ''), value=float(value), sigma=float(sigma),
                         first=a, second=b))
    return rows


def measure(tag, params, directions=DIRECTIONS, u_center=(2.5, 2.5, 2.5, 0, 0, 0), delta=None,
            u_other=(.05, .05, .05, 0, 0, 0), restraints=('RIGU C1 > C13', 'DELU C1 > C13'),
            extra=None, seed=14, reuse=True):
    """Run the base input and, if delta is given, 6 inputs with one C1 Ucif component + delta.

    Returns a JSON-able dict with the inputs (sites, Ucif) and the printed rows of each run."""
    n = len(directions)
    restraints = [r.replace('C13', 'C%d' % (n + 1)) for r in restraints]
    base_text, sites, us = structure_text(params, directions, u_center, u_other, extra=extra)
    hkl = survey.probe.hkl_text(base_text, d_min=1.2, seed=seed)
    runs = []
    variants = [None] + (list(range(6)) if delta is not None else [])
    for k in variants:
        uc = np.asarray(u_center, float).copy()
        if k is not None:
            uc[k] += delta
        text, sites, us = structure_text(params, directions, uc, u_other, extra=extra)
        ins = survey.shelxl.edited(text, add=['MORE 3', *restraints], ls_cycles=0)
        case = '%s_%s' % (tag, 'base' if k is None else SHELX_ORDER[k])
        survey.run_one(OUT / tag, case, ins, hkl, reuse=reuse)
        lst = (OUT / tag / case / 't.lst').read_text(encoding='latin-1')
        runs.append(dict(case=case, changed=None if k is None else SHELX_ORDER[k],
                         ucif=[u.tolist() for u in us], rows=parse_rows(lst)))
    record = dict(tag=tag, cell=list(params), directions=np.asarray(directions).tolist(),
                  sites=sites.tolist(), delta=delta, runs=runs)
    (OUT / tag / 'record.json').write_text(json.dumps(record, indent=1) + '\n')
    return record


def smoke():
    rec = measure('smoke', (14, 15, 16, 75, 105, 80), u_center=(2.5, 2.5, 2.5, 0, 0, 0))
    for row in rec['runs'][0]['rows'][:40]:
        print(row)
    print(len(rec['runs'][0]['rows']), 'rows')



# ------------------------------------------------------------------ model

V_REF = np.array([23., 37., 41.]) / 23.   # candidate for the fitted (1, 1.60869208, 1.78260373)


def sigma_formula_t2(params):
    """Hypothesis: t^2 = 3 v^2 / (s (s - 2)), s = sum of sin(angles), v^2 = 1 - sum cos^2 + 2 prod cos."""
    ang = np.radians(np.asarray(params[3:6], float))
    c, s = np.cos(ang), np.sin(ang)
    v2 = 1 - np.sum(c * c) + 2 * np.prod(c)
    return 3 * v2 / (np.sum(s) * (np.sum(s) - 2))


def sine_volume_t2(params):
    """Hypothesis H6: t^2 = 3 v^2 / (1 - sum cos^2 + 2 prod sin), v^2 = 1 - sum cos^2 + 2 prod cos."""
    ang = np.radians(np.asarray(params[3:6], float))
    c, s = np.cos(ang), np.sin(ang)
    v2 = 1 - np.sum(c * c) + 2 * np.prod(c)
    return 3 * v2 / (1 - np.sum(c * c) + 2 * np.prod(s))


def formula_D(params):
    t = np.sqrt(sine_volume_t2(params))
    return np.diag([t, t, 1.0])


def mean_aastar_t2(params):
    """Monoclinic rule of findings/delu.md: 1/t^2 = mean(a_i a*_i)."""
    cell, O, N = cell_matrices(params)
    lengths = np.array(params[:3], float)
    return 1 / np.mean(lengths * np.diag(N))


def predictions(record, D, v=V_REF):
    """Predicted (kind, first, second, run index) -> value, with value = (D k)^T dUcart (D z)."""
    cell, O, N = cell_matrices(record['cell'])
    M = O @ N
    sites = np.array(record['sites'])
    out = []
    for r, run in enumerate(record['runs']):
        ucart = [M @ u_matrix(u) @ M.T for u in run['ucif']]
        for row in run['rows']:
            i, j = int(row['first'][1:]) - 1, int(row['second'][1:]) - 1
            z = unit(O @ (sites[j] - sites[i]))
            x = unit(np.cross(z, v))
            y = np.cross(x, z)
            du = ucart[i] - ucart[j]
            axis = dict(zz=z, xz=x, yz=y, DELU=z)[row['kind']]
            out.append(((D @ axis) @ du @ (D @ z), row['value'], row, r))
    return out


def residuals(record, D, v=V_REF):
    return np.array([p - o for p, o, _, _ in predictions(record, D, v)])


# ------------------------------------------------------------------ experiments

CELLS_A = {   # used to look at the structure of D and the cell dependence of t
    'tri_75_105_80': (14, 15, 16, 75, 105, 80),
    'tri_70_100_110': (14, 15, 16, 70, 100, 110),
    'tri_60_70_80': (14, 15, 16, 60, 70, 80),
    'tri_110_120_100': (14, 15, 16, 110, 120, 100),
    'tri_65_115_95_len': (10, 20, 30, 65, 115, 95),
    'two_90_105_80': (14, 15, 16, 90, 105, 80),
    'mono_90_90_120': (14, 15, 16, 90, 90, 120),
    'tri_85_95_92': (14, 15, 16, 85, 95, 92),
}


def fit_cell(record, v=V_REF):
    from scipy.optimize import least_squares
    t0 = np.sqrt(sigma_formula_t2(record['cell']))
    res = {}
    r = least_squares(lambda p: residuals(record, np.diag([p[0], p[0], 1]), v), [t0])
    res['t2_fit'] = float(r.x[0] ** 2)
    res['max_t_fit'] = float(np.abs(r.fun).max())
    r = least_squares(lambda p: residuals(record, p.reshape(3, 3), v), np.diag([t0, t0, 1]).ravel())
    res['D_fit'] = r.x.reshape(3, 3).tolist()
    res['max_D_fit'] = float(np.abs(r.fun).max())
    for name, t2 in [('sigma', sigma_formula_t2(record['cell'])), ('aastar', mean_aastar_t2(record['cell']))]:
        t = np.sqrt(t2)
        res['t2_' + name] = float(t2)
        res['max_' + name] = float(np.abs(residuals(record, np.diag([t, t, 1]), v)).max())
    res['n_values'] = len(predictions(record, np.eye(3), v))
    return res


def coefficients(cells=CELLS_A):
    out = {}
    for tag, params in cells.items():
        rec = measure(tag, params, delta=2.0)
        out[tag] = fit_cell(rec)
        print(tag, json.dumps(out[tag]), flush=True)
    (OUT / 'coefficients.json').write_text(json.dumps(out, indent=1) + '\n')


SURVEY_ANGLES = [
    (60, 70, 80), (70, 80, 60), (80, 60, 70), (70, 60, 80),          # permutations
    (120, 110, 100), (60, 110, 100), (120, 70, 100),                 # cosine signs
    (50, 60, 70), (125, 115, 105), (65, 65, 65), (110, 110, 110),
    (90, 100, 120), (90, 75, 110), (80, 90, 115), (90, 90, 105),
    (95, 85, 100), (105, 95, 85), (88, 92, 96), (72, 84, 108), (115, 95, 70),
    (100, 100, 60), (75, 75, 120), (100, 80, 110), (80, 80, 80), (100, 100, 100),
]


def survey_t(angles=SURVEY_ANGLES, lengths=(14, 15, 16), prefix='survey'):
    """Base run only; least-squares t with D = diag(t, t, 1) and V_REF."""
    from scipy.optimize import least_squares
    out = []
    for ang in angles:
        params = (*lengths, *ang)
        tag = '%s_%s' % (prefix, '_'.join(str(a) for a in ang))
        rec = measure(tag, params, u_center=(4.0, 4.4, 4.8, .3, -.2, .5))
        t0 = np.sqrt(sigma_formula_t2(params))
        r = least_squares(lambda p: residuals(rec, np.diag([p[0], p[0], 1])), [t0])
        J = r.jac
        cov = np.linalg.inv(J.T @ J) * np.mean(r.fun ** 2)
        row = dict(cell=list(params), t2=float(r.x[0] ** 2), t2_err=float(2 * r.x[0] * np.sqrt(cov[0, 0])),
                   max_res=float(np.abs(r.fun).max()), n=len(r.fun),
                   t2_sigma=float(sigma_formula_t2(params)))
        out.append(row)
        print(json.dumps(row), flush=True)
    (OUT / ('%s.json' % prefix)).write_text(json.dumps(out, indent=1) + '\n')
    return out


VERIFY_CELLS = {   # not used in deriving the formula
    'verify_a': (8.7, 21.3, 12.1, 58, 77, 101),
    'verify_b': (17.9, 6.8, 13.4, 104, 117, 63),
    'verify_c': (11.0, 12.0, 30.0, 95, 63, 118),
    'verify_d': (9.5, 9.5, 9.5, 108, 108, 108),
}


def random_directions(rng, n=12, min_angle=40., v=V_REF, min_v_angle=10.):
    out = []
    while len(out) < n:
        d = unit(rng.normal(size=3))
        if np.degrees(np.arccos(min(1, abs(d @ unit(v))))) < min_v_angle:
            continue
        if all(np.degrees(np.arccos(np.clip(d @ e, -1, 1))) >= min_angle for e in out):
            out.append(d)
    return np.array(out)


def random_ucif(rng, diag, off):
    while True:
        u = np.r_[rng.uniform(*diag, size=3), rng.uniform(-off, off, size=3)]
        if np.linalg.eigvalsh(u_matrix(u)).min() > .2 * diag[0]:
            return u


def verify(cells=VERIFY_CELLS, seed=2026):
    """Formula D (no fitting) against every printed RIGU and DELU row."""
    rng = np.random.default_rng(seed)
    summary = {}
    for tag, params in cells.items():
        directions = random_directions(rng)
        u_center = random_ucif(rng, (2.0, 4.5), .6)
        extra = {i: random_ucif(rng, (.03, .3), .03) for i in range(1, len(directions) + 1)}
        rec = measure(tag, params, directions=directions, u_center=u_center, extra=extra)
        D = formula_D(params)
        preds = predictions(rec, D)
        sites = np.array(rec['sites'])
        cell, O, N = cell_matrices(params)
        stats = {}
        for p_, o, row, _ in preds:
            pair = 'C1' if 'C1' in (row['first'], row['second']) else 'other'
            key = '%s_%s' % (row['kind'], pair)
            st = stats.setdefault(key, dict(n=0, max=0., n_over=0, max_value=0.))
            st['n'] += 1
            st['max'] = float(max(st['max'], abs(p_ - o)))
            st['n_over'] += int(abs(p_ - o) > 5e-5 + 1e-9)
            st['max_value'] = float(max(st['max_value'], abs(o)))
        plain = np.abs(residuals(rec, np.eye(3))).max()
        summary[tag] = dict(cell=list(params), t2=float(sine_volume_t2(params)),
                            directions=directions.tolist(), stats=stats, max_identity=float(plain),
                            max_all=float(max(abs(p_ - o) for p_, o, _, _ in preds)), n=len(preds))
        print(tag, json.dumps({k: summary[tag][k] for k in ('t2', 'max_all', 'n', 'max_identity')}),
              json.dumps(stats), flush=True)
    (OUT / 'verify.json').write_text(json.dumps(summary, indent=1) + '\n')


if __name__ == '__main__':
    {'smoke': smoke, 'coefficients': coefficients, 'survey': survey_t, 'verify': verify}[sys.argv[1]]()
