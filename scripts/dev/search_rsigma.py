"""Candidate definitions of R(sigma) against the SHELXL listings that earlier work left under out/ (a
development tool; shelxl is not run, nothing here analyses the shelxl binary).  Step L-6s
(docs/findings/listing-reflections.md, section 11) used it to find out which definition reproduces the
`R(int) = ... R(sigma) = ...` line (four decimals) of those listings.

usage: search_rsigma.py search RESULT.csv [--show N] [--json OUT.json]
           RESULT.csv is the `--csv` of `survey_listing_reflections.py compare` (the rows give the
           directory of t.ins and t.hkl, SHELXL's R(sigma) as printed and the shape of the input).  For every
           row takanawa reads, the measurements that go into the merging (read, rejected, mapped to the
           asymmetric unit, the systematic absences out) are merged with SHELXL's rules and each candidate
           builds R(sigma) from them.  Prints, for each candidate, the number of inputs whose value is
           within 0.00005 (the rounding of four decimals), 0.0001, 0.001 of SHELXL's and beyond; for the
           first candidate that is within the rounding for nearly all, the inputs that are not.
           --show N lists up to N of those inputs; --json writes the values of every input.
       search_rsigma.py make NAME SCALE SHIFT OMIT FRACTION NOISE
           out/l6s/runs/NAME: the saved COD 1573263 input of the listing survey with its intensities
           I' = SCALE I - SHIFT sigma (for the classes picked with the probability FRACTION, the same
           for the measurements of a class) + NOISE sigma N(0, 1), the sigmas as they are, L.S. 0, MORE 1
           and `OMIT OMIT` (none for OMIT = none).  The step's two shelxl runs are rs1 (0.05 1.5 -4 0.4 2)
           and rs2 (0.05 3 none 0.9 2): data with many negative measurements, and with a negative
           sum of the clipped intensities.
       search_rsigma.py predict NAME
           The candidates' R(sigma) of out/l6s/runs/NAME, and takanawa's.
       search_rsigma.py shelxl NAME
           Run shelxl in out/l6s/runs/NAME (the lock, -t1, 2g; counted in out/l6s/runs/shelxl_runs.log).

The candidates (a combination is one candidate):
  control   sum sigma / sum I of the merged values (what takanawa printed before L-6s)
  A  clip   the merged I clipped as OMIT s does it (I < s sigma / 2 becomes s sigma / 2), then sum sigma / sum I
  B  clip0  each measurement clipped before merging, then merged, then sum sigma / sum I
  C  ext    sigma = the external sigma only (n > 1), with A's clipping
  D  abs    sum sigma / sum |I|
  E  pos    sum sigma / sum max(I, 0)
  F  f32    A in single precision (single precision values, merging and sequential sums)
  G  meas   sum sigma_i / sum I_i over the measurements, not the merged reflections (clipped as A)

Run with PYTHONPATH=src: env/bin/python scripts/dev/search_rsigma.py search out/l6b/survey_result.csv
"""
from __future__ import annotations

import argparse
import csv
import json
import re
import sys
import time
from collections import Counter
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
BASE = Path(str(Path.home()) + '/claude/takanawa/out/listing-survey/more3/shelxl')
RUNS = ROOT / 'out/l6s/runs'
ROUNDING = 0.00005 + 1e-9
CANDIDATES = ('control', 'A_clip', 'B_clip_first', 'C_external_sigma', 'D_abs', 'E_positive', 'F_single',
              'G_measurements')


def merge_input(d):
    """(hkl, I, sigma, keep, omit_s, twin) of the input in directory `d`: the measurements as takanawa
    hands them to the merging (sorted by index), `keep` the classes that stay after it (the absent
    reflections of a twin law other than the inversion go after the merging), None for all."""
    from cctbx import miller
    from cctbx.array_family import flex
    from takanawa import reflections
    from takanawa.shelx import build, insfile
    d = Path(d)
    ins = insfile.read((d / 't.ins').read_text(encoding='latin-1'))
    cs = build.crystal_symmetry(ins)
    raw = reflections.read_hklf4((d / 't.hkl').read_text(encoding='latin-1'), cs)
    options = reflections.Options(
        merg=ins.merg, omit_s=ins.omit_s, omit_two_theta=ins.omit_two_theta, omit_hkl=list(ins.omit_hkl),
        shel=ins.shel, hklf_scale=ins.hklf_scale, hklf_sigma_scale=ins.hklf_sigma_scale,
        twin_composite=reflections.twin_composite_of(ins))
    seen = {}
    original = reflections.shelx_merge

    def capture(array, inconsistent=None):
        seen['array'] = array
        return original(array, inconsistent=inconsistent)

    reflections.shelx_merge = capture
    try:
        reflections.prepare(raw, ins.wavelength, options)
    finally:
        reflections.shelx_merge = original
    array = seen['array']
    array = array.select(array.sort_permutation(by_value="packed_indices"))
    hkl = np.array(list(array.indices()), dtype=np.int64).reshape(-1, 3)
    keep = None
    if options.twin_composite:
        first = np.flatnonzero(np.r_[True, np.any(hkl[1:] != hkl[:-1], axis=1)])
        classes = miller.set(array.crystal_symmetry(), array.indices().select(flex.size_t(first.tolist())),
                             anomalous_flag=array.anomalous_flag())
        keep = ~np.asarray(classes.sys_absent_flags().data().as_numpy_array(), dtype=bool)
    return hkl, np.array(array.data()), np.array(array.sigmas()), keep, ins.omit_s, bool(ins.by_keyword('TWIN'))


def merged(hkl, intensity, sigma, keep=None, dtype=np.float64):
    """SHELXL's merging (reflections.shelx_merge) of the sorted measurements: the mean, the sigma, the
    internal and the external sigma and the multiplicity of every class."""
    intensity, sigma = intensity.astype(dtype), sigma.astype(dtype)
    starts = np.flatnonzero(np.r_[True, np.any(hkl[1:] != hkl[:-1], axis=1)])
    n = np.diff(np.r_[starts, len(intensity)])
    w = np.where(intensity > 3 * sigma, intensity / sigma ** 2, 3 / sigma)
    mean = np.add.reduceat(w * intensity, starts) / np.add.reduceat(w, starts)
    deviation = np.add.reduceat(np.abs(intensity - np.repeat(mean, n)), starts)
    external = np.sqrt(1 / np.add.reduceat(1 / sigma ** 2, starts))
    multiple = n > 1
    internal = np.zeros_like(mean)
    internal[multiple] = deviation[multiple] / (n[multiple] * np.sqrt(n[multiple] - 1))
    both = np.maximum(internal, external)
    single = ~multiple
    mean[single] = intensity[starts[single]]
    both[single] = sigma[starts[single]]
    external[single] = sigma[starts[single]]
    out = {'mean': mean, 'sigma': both, 'external': external}
    if keep is not None:
        out = {k: v[keep] for k, v in out.items()}
    return out


def _clip(value, sigma, s, dtype=np.float64):
    return np.maximum(value, dtype(0.5 * s) * sigma) if s <= 0 else value


def candidates(hkl, intensity, sigma, keep, s):
    """{candidate: R(sigma)} of one input."""
    m = merged(hkl, intensity, sigma, keep)
    values = {}
    values['control'] = m['sigma'].sum() / m['mean'].sum()
    clipped = _clip(m['mean'], m['sigma'], s)
    values['A_clip'] = m['sigma'].sum() / clipped.sum()
    first = merged(hkl, _clip(intensity, sigma, s), sigma, keep)
    values['B_clip_first'] = first['sigma'].sum() / first['mean'].sum()
    values['C_external_sigma'] = m['external'].sum() / clipped.sum()
    values['D_abs'] = m['sigma'].sum() / np.abs(m['mean']).sum()
    values['E_positive'] = m['sigma'].sum() / np.maximum(m['mean'], 0).sum()
    f = merged(hkl, intensity, sigma, keep, np.float32)
    f_clipped = _clip(f['mean'], f['sigma'], s, np.float32)
    values['F_single'] = float(np.add.accumulate(f['sigma'])[-1] / np.add.accumulate(f_clipped)[-1])
    values['G_measurements'] = sigma.sum() / _clip(intensity, sigma, s).sum()
    return {k: float(v) for k, v in values.items()}


def band(difference):
    a = abs(difference)
    return 0 if a <= ROUNDING else 1 if a <= 0.0001 else 2 if a <= 0.001 else 3


BANDS = ('<= 0.00005', '<= 0.0001', '<= 0.001', '> 0.001')


def run(csv_path):
    rows = []
    for row in csv.DictReader(open(csv_path)):
        if row['error'] or not row['shelxl_rsigma']:
            continue
        hkl, intensity, sigma, keep, s, twin = merge_input(row['dir'])
        c = candidates(hkl, intensity, sigma, keep, s)
        rows.append({'dir': row['dir'], 'top': row['top'], 'shelxl': float(row['shelxl_rsigma']),
                     'omit_s': s, 'merg': row['merg'], 'friedel': row['friedel'], 'twin': twin,
                     'negative': float(np.mean(intensity < 0)), 'n_measurements': len(intensity),
                     'shelxl_rejected': row['shelxl_rejected'], 'takanawa_rejected': row['takanawa_rejected'],
                     'values': c})
    return rows


def report(rows, show):
    print('inputs: %d (the ones with a R(sigma) in the SHELXL listing and that takanawa reads)' % len(rows))
    print('%-18s' % 'candidate' + ''.join('%12s' % b for b in BANDS))
    for name in CANDIDATES:
        count = Counter(band(r['values'][name] - r['shelxl']) for r in rows)
        print('%-18s' % name + ''.join('%12d' % count[i] for i in range(4)))
    best = 'A_clip'
    # the inputs that tell the candidates apart: where A and the control differ by more than the rounding
    apart = [r for r in rows if abs(r['values'][best] - r['values']['control']) > 2 * ROUNDING]
    print('\ninputs where %s and the control differ by more than 0.0001: %d' % (best, len(apart)))
    for key in ('omit_s', 'merg', 'friedel', 'twin'):
        print('  by %-8s %s' % (key, dict(sorted(Counter(str(r[key]) for r in apart).items()))))
    print('  fraction of negative measurements: from %.3f to %.3f, in %d inputs above 0.1'
          % (min(r['negative'] for r in apart), max(r['negative'] for r in apart),
             sum(r['negative'] > 0.1 for r in apart)) if apart else '')
    inside = [r for r in apart if band(r['values'][best] - r['shelxl']) == 0]
    print('  of them within the rounding for %s: %d; for the control: %d'
          % (best, len(inside), sum(band(r['values']['control'] - r['shelxl']) == 0 for r in apart)))
    bad = [r for r in rows if band(r['values'][best] - r['shelxl']) != 0]
    print('\ninputs not within the rounding for %s: %d' % (best, len(bad)))
    for r in bad[:show]:
        print('  %s  shelxl %.4f  %s %.7f  control %.7f  rejected shelxl %s takanawa %s  omit_s %s'
              % (r['dir'], r['shelxl'], best, r['values'][best], r['values']['control'], r['shelxl_rejected'],
                 r['takanawa_rejected'], r['omit_s']))


def make(name, scale, shift, omit_s, fraction, noise, seed=1):
    """out/l6s/runs/NAME: the saved input 1573263 with the intensities scaled, shifted below zero and
    noised (the docstring); the reflections of the .hkl in the order of the file."""
    from takanawa.dev import listing_reflections_check as check
    out = RUNS / name
    out.mkdir(parents=True, exist_ok=True)
    (out / 't.hkl').write_text(check.shifted_hkl((BASE / 't.hkl').read_text(encoding='latin-1'), scale, shift,
                                                 fraction, noise, seed), encoding='latin-1')
    ins = (BASE / 't.ins').read_text(encoding='latin-1')
    ins = re.sub(r'^L\.S\. .*$', 'L.S. 0', ins, flags=re.M)
    more = 'MORE 1' + ('\nOMIT %g' % omit_s if omit_s is not None else '')
    ins = re.sub(r'^MORE .*$', more, ins, flags=re.M)
    (out / 't.ins').write_text(ins, encoding='latin-1')
    print(out)


def predict(name):
    from takanawa import reflections
    hkl, intensity, sigma, keep, s, twin = merge_input(RUNS / name)
    for key, value in candidates(hkl, intensity, sigma, keep, s).items():
        print('%-18s %.5f' % (key, value))
    m = merged(hkl, intensity, sigma, keep)
    print('measurements %d, merged %d, omit_s %g, negative measurements %.3f, merged classes below -sigma %d'
          % (len(intensity), len(m['mean']), s, np.mean(intensity < 0), np.count_nonzero(m['mean'] < -m['sigma'])))
    print('sum of the clipped merged I / sum sigma: %.4f' % (_clip(m['mean'], m['sigma'], s).sum() / m['sigma'].sum()))


def shelxl(name):
    from takanawa.dev import shelxl as sx
    out = RUNS / name
    for suffix in ('lst', 'res', 'fcf', 'cif'):
        (out / ('t.' + suffix)).unlink(missing_ok=True)
    started = time.time()
    p = sx.run(str(out), 't', flags=('-t1',), mem='2g', timeout=3600)
    (out / 'stdout.txt').write_text(p.stdout)
    with open(RUNS / 'shelxl_runs.log', 'a') as log:
        log.write('%s %s rc=%s %.0fs\n' % (time.strftime('%Y-%m-%d %H:%M:%S'), name, p.returncode,
                                           time.time() - started))
    print(name, 'rc', p.returncode)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    sub = parser.add_subparsers(dest='command', required=True)
    p = sub.add_parser('search')
    p.add_argument('csv')
    p.add_argument('--show', type=int, default=10)
    p.add_argument('--json')
    p = sub.add_parser('make')
    p.add_argument('name')
    p.add_argument('scale', type=float)
    p.add_argument('shift', type=float)
    p.add_argument('omit')
    p.add_argument('fraction', type=float)
    p.add_argument('noise', type=float)
    sub.add_parser('predict').add_argument('name')
    sub.add_parser('shelxl').add_argument('name')
    args = parser.parse_args(argv)
    if args.command == 'make':
        make(args.name, args.scale, args.shift, None if args.omit == 'none' else float(args.omit),
             args.fraction, args.noise)
    elif args.command == 'predict':
        predict(args.name)
    elif args.command == 'shelxl':
        shelxl(args.name)
    else:
        rows = run(args.csv)
        report(rows, args.show)
        if args.json:
            Path(args.json).write_text(json.dumps(rows, indent=1))
    return 0


if __name__ == '__main__':
    sys.exit(main())
