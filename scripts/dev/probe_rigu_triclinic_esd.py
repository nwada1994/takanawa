"""First-cycle values and esds of RIGU and DELU in a triclinic cell (step 16-3).

An independent normal-equation prediction (data from the initial model, the
restraint rows added with weight (Q/n)/sigma^2) is compared with the SHELXL
L.S. 1 table for D = diag(t, t, 1) with t^2 = 3 v^2 / (1 - sum cos^2 + 2 prod sin)
and for D = I (the plain Ucart projection).  Values use 0.75 * step with
DAMP .7 1000000, esds the data scale Q/(nf - p), as in probe_dfix_weights and
probe_rigu_matrix.  The RIGU sigmas are .004 f^k, f = d sqrt(1 + (Ueq_A + Ueq_B)/.16).

  PYTHONPATH=src:scripts/dev ~/claude/takanawa/env/bin/python \
      scripts/dev/probe_rigu_triclinic_esd.py
Output in out/rigu-triclinic/esd/ (not in git); SHELXL runs one at a time.
"""
from pathlib import Path
import json
import re
import numpy as np
from cctbx import adptbx
from cctbx.array_family import flex

import probe_dfix_weights as p
import probe_restraint_weight_rule as rule
import probe_rigu_triclinic as tri
from takanawa import restraints
from takanawa.shelx import insfile, restraints as source

OUT = Path('out/rigu-triclinic/esd')
CELL = (12.5, 16.5, 14.2, 71, 98, 113)     # not used in deriving the formula


def build_text():
    sites = rule.SITES.copy()
    sites[1] = sites[0] + 1.45 * tri.unit((1, 2, 3))
    u = {0: (.30, .25, .20, .04, .05, .06), 1: (.06, .05, .07, -.01, .005, -.008)}
    text = rule.micro_text(sites, u)
    return text.replace('CELL .71073 14 15 16 90 90 90',
                        'CELL .71073 %s' % ' '.join('%g' % x for x in CELL), 1)


def rows_for(r, keyword, D):
    xs = r.model.xray_structure
    ins = insfile.read(r_text[0])
    refs = source.Resolver(ins).resolve(next(i for i in source.read_instructions(ins)
                                              if i.keyword == keyword))[0].atoms
    sites = np.array(xs.sites_cart())
    delta = sites[refs[1].index] - sites[refs[0].index]
    d = np.linalg.norm(delta)
    z = delta / d
    x = tri.unit(np.cross(z, tri.V_REF))
    y = np.cross(x, z)
    jac = r.reparametrisation.jacobian_transpose_matching_grad_fc()
    cell = xs.unit_cell()
    axes = (z,) if keyword == 'DELU' else (z, x, y)
    rows = []
    for a in axes:
        coeff = (restraints.adp_u_star_coefficients(cell, D @ a + D @ z)
                 - restraints.adp_u_star_coefficients(cell, D @ a - D @ z)) / 4
        value, full = restraints.adp_pair_value_and_gradient(xs, refs, coeff)
        rows.append((np.r_[0., (jac * flex.double(full)).as_numpy_array()], -value))
    if keyword == 'DELU':
        sigmas = [.01]
    else:
        ueq = [adptbx.u_star_as_u_iso(cell, xs.scatterers()[ref.index].u_star) for ref in refs]
        f = d * np.sqrt(1 + sum(ueq) / .16)
        sigmas = [.004 * f ** k for k in (1, 2, 3)]
    return rows, sigmas


r_text = [None]


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    text = build_text()
    hkl = p.data(text, dmin=1.1)
    r, eq = p.state(text, hkl)
    text = p.base.scenarios.with_osf(text, np.sqrt(eq['k']))
    k0 = float(re.search(r'^FVAR\s+(\S+)', text, re.M)[1]) ** 2
    results = {}
    for keyword, line in [('RIGU', 'RIGU C1 C2'), ('DELU', 'DELU .01 C1 C2')]:
        current = p.shelxl.edited(text, ls_cycles=1, add=['MORE 3', 'DAMP .7 1000000', line])
        r_text[0] = current
        r, eq = p.state(current, hkl, k0)
        args = type('Args', (), {'output': OUT, 'reuse': True})()
        summary, lst = p.observe(args, keyword.lower(), current, hkl)
        printed = p.base.printed_shifts(lst)
        initial = p.base.initial_values(r, np.sqrt(k0))
        table = re.findall(r'^\s+(-?\d*\.\d+)\s+(\d*\.\d+)\s+(%s.*?)\s*$' % keyword,
                           (OUT / keyword.lower() / 't.lst').read_text(encoding='latin-1')
                           .split('Disagreeable restraints before cycle')[1].split('Summary')[0], re.M)
        out = dict(printed_rows=table)
        for name, D in [('formula', tri.formula_D(CELL)), ('identity', np.eye(3))]:
            rows, sigmas = rows_for(r, keyword, D)
            inputs = [(row, delta, s) for (row, delta), s in zip(rows, sigmas)]
            step, inverse = p.restrained(eq, inputs, eq['Q'] / eq['n'])
            values = p.value_errors(r, .75 * step, printed, initial)
            su = p.su_errors(r, inverse, eq['Q'] / (eq['nf'] - eq['p']), printed)
            su_abs = max(abs((ratio - 1) * printed[k.upper()][1]) for k, ratio in su['ratios'].items())
            out[name] = dict(restraint_values=[-dl for _, dl in rows], sigmas=sigmas,
                             max_value_error=values['max_error'], n_values=values['n'],
                             su_n=su['n'], su_median=su['median_ratio'],
                             su_max_relative=su['max_relative_error'], su_max_abs=su_abs)
        results[keyword] = out
        print(keyword, json.dumps(out, indent=1), flush=True)
    (OUT / 'esd.json').write_text(json.dumps(results, indent=1) + '\n')


if __name__ == '__main__':
    main()
