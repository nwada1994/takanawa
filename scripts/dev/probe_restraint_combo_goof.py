"""Isolate reporting residuals and amplified data noise at L.S. 0."""
import argparse
import json
from pathlib import Path
import re

import numpy as np
import probe_restraint_combo_extra as extra
import probe_dfix_final as final
from takanawa import job
from takanawa.dev import shelxl

OUT = Path('out/restraint-combinations/goof')
KINDS = {'DFIX', 'DANG', 'SADI', 'FLAT', 'CHIV', 'SIMU', 'ISOR'}


def cases():
    text, hkl = extra.case('strong_defs', 0)
    yield 'mixed', text, hkl
    yield 'dfix_only', shelxl.edited(text, drop=KINDS - {'DFIX'}), hkl
    yield 'no_defs_change', text.replace('DEFS .05 .12 .03 .06\n', ''), hkl
    yield 'explicit_dang', text.replace('DANG 2.1 C4 C5', 'DANG 2.1 .1 C4 C5'), hkl
    yield 'dang_overlap', text.replace('DANG 2.1 C4 C5', 'DANG 2.1 C1 C2'), hkl
    yield 'no_dang', shelxl.edited(text, drop={'DANG'}), hkl
    yield 'no_dfix', shelxl.edited(text, drop={'DFIX'}), hkl
    yield 'sigma_double', text.replace('DFIX 1.65 .0001', 'DFIX 1.65 .0002'), hkl
    yield 'sigma_uncapped', text.replace('DFIX 1.65 .0001', 'DFIX 1.65 .004'), hkl
    # Change only the observations: the physical restraint R stays identical.
    hkl2 = extra.base.p.data(text, dmin=1.1, seed=312)
    yield 'independent_noise', text, hkl2


def run(name, text, hkl, reuse=False):
    result = final.run_case(OUT, name, text, hkl, reuse=reuse, statistics_only=True)
    tk = job.refine_files(OUT / 'takanawa' / name / 't.ins', strict=True)
    r, s = tk.refinement, tk.final
    contributions = {}
    for key in ('native_rows', 'sadi_rows', 'flat_rows', 'chiv_rows', 'similar_adp_rows'):
        rows = getattr(r.ls, key)
        weights = rows.reporting_weights if rows.reporting_weights is not None else rows.weights
        contributions[key] = [dict(delta=float(d), sigma=float(1 / np.sqrt(w)),
                                   z2=float(w*d*d), normal_z2=float(nw*d*d))
                              for d, w, nw in zip(rows.delta, weights, rows.weights)]
    sg = result['shelxl']['goof']
    sr = result['shelxl']['restrained_goof']
    n, p, nr = s.n_all, s.n_parameters, r.n_restraints
    # SHELXL's GooF is printed to 3 decimals; propagate that entire interval.
    rinferred = [n*((sr+dr)**2*(n+nr-p)/((sg+dg)**2*(n-p))-1)
                 for dr in (-.0005,.0005) for dg in (-.0005,.0005)]
    from takanawa.dev import compare
    a = compare.sum_w_fo4(s.goof, s.wr2, n-p)
    amplification = 1+r.ls.restraint_R/n
    report = dict(name=name, n=n, p=p, count=nr, R=r.ls.restraint_R,
                  contributions=contributions, goof=s.goof, restrained_goof=r.restrained_goof(s),
                  shelxl_goof=sg, shelxl_restrained_goof=sr,
                  shelxl_implied_goof=sr / np.sqrt((n-p)*amplification/(n+nr-p)),
                  shelxl_R_interval=[min(rinferred),max(rinferred)],
                  A=a, amplification=amplification,
                  amplified_interval=compare.printed_range(sr,3,n+nr-p,a*amplification),
                  failures=result['failures'])
    (OUT / (name+'.json')).write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps({k:v for k,v in report.items() if k not in ('contributions','failures')}),flush=True)
    return report


if __name__ == '__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--reuse',action='store_true')
    parser.add_argument('--cases',nargs='*')
    args=parser.parse_args()
    OUT.mkdir(parents=True,exist_ok=True)
    results=[run(n,t,h,args.reuse) for n,t,h in cases() if not args.cases or n in args.cases]
    (OUT/'results.json').write_text(json.dumps(results,indent=2)+'\n')
    # This is a diagnostic, not an acceptance suite: retain every failed row.
