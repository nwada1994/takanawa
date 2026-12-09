"""Bounded ISOR diagnostics, with isolated outputs and no import-time patches."""
import argparse
import json
from pathlib import Path
import re

import numpy as np
from cctbx import adptbx
from cctbx.array_family import flex

import probe_dfix_weights as p
import probe_dfix_final as final
from takanawa.dev import shelxl

OUT = Path('out/restraint-combinations/isor-triclinic')
ANGLES = {'orthogonal': '90 90 90', 'alpha': '75 90 90',
          'beta': '90 105 90', 'gamma': '90 90 80', 'triclinic': '75 105 80'}


def case(angles, cycles, command='ISOR .005 .01 C1', extra=()):
    text = p.micro().replace('90 90 90', angles, 1)
    hkl = p.data(text, dmin=1.1)
    _, eq = p.state(text, hkl)
    text = p.base.scenarios.with_osf(text, np.sqrt(eq['k']))
    return shelxl.edited(text, ls_cycles=cycles,
                         add=['MORE 3', 'DAMP .7 1000000', command, *extra]), hkl


def diagnostic(text, hkl, listing):
    k0 = float(re.search(r'^FVAR\s+(\S+)', text, re.M)[1])**2
    r, eq = p.state(text, hkl, k0)
    xs = r.model.xray_structure
    cell, pm = xs.unit_cell(), xs.parameter_map()
    item, = p.base.build.build(text).similar_adp_restraints
    atom_index, sigma = item.atoms[0].index, item.sigma
    jac = r.reparametrisation.jacobian_transpose_matching_grad_fc()
    cif = np.array([adptbx.u_star_as_u_cif(cell, tuple(v)) for v in np.eye(6)]).T
    cart = np.array([adptbx.u_star_as_u_cart(cell, tuple(v)) for v in np.eye(6)]).T
    ueq = np.array([adptbx.u_star_as_u_iso(cell, tuple(v)) for v in np.eye(6)])
    iso = np.array(adptbx.u_star_as_u_cif(cell, adptbx.u_iso_as_u_star(cell, 1.)))
    current = np.array(xs.scatterers()[atom_index].u_star)
    matrix = cif - np.outer(iso, ueq)
    candidates = {'cif_full': (matrix, matrix, sigma),
                  'cif_full_half_sigma': (matrix, matrix, sigma/2),
                  'cif_fixed_target': (matrix, cif, sigma),
                  'cart_full': (cart-np.outer([1, 1, 1, 0, 0, 0], ueq),
                                cart-np.outer([1, 1, 1, 0, 0, 0], ueq), sigma)}
    predictions = {}
    printed = p.base.printed_shifts(listing)
    initial = p.base.initial_values(r, np.sqrt(k0))
    for key, (values, derivatives, row_sigma) in candidates.items():
        rows = []
        for delta, coeff in zip(-values @ current, derivatives):
            full = np.zeros(pm.n_parameters)
            start = pm[atom_index].u_aniso
            full[start:start+6] = coeff
            rows.append((np.r_[0, (jac * flex.double(full)).as_numpy_array()], delta, row_sigma))
        step, inverse = p.restrained(eq, rows, eq['Q']/eq['n'])
        errors = p.value_errors(r, .75*step, printed, initial)
        predictions[key] = {'max_value_error': errors['max_error'],
                            'outside_rounding': sum(abs(v) > .0000051 for v in errors['errors'].values()),
                            'errors': errors['errors'],
                            'su': p.su_errors(r, inverse, eq['Q']/(eq['n']-eq['p']), printed)}
    return {'predictions': predictions, 'initial_delta': (-matrix @ current).tolist(),
            'isotropic_cif': iso.tolist(), 'ueq': float(ueq @ current), 'sigma': sigma}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--output', type=Path, default=OUT/'baseline')
    ap.add_argument('--angles', nargs='*', default=list(ANGLES))
    ap.add_argument('--cycles', nargs='*', type=int, default=[0, 1, 100])
    ap.add_argument('--reuse', action='store_true')
    ap.add_argument('--command', default='ISOR .005 .01 C1')
    ap.add_argument('--add', action='append', default=[])
    ap.add_argument('--diagnostic', action='store_true')
    args = ap.parse_args()
    results = []
    failed = False
    for angle in args.angles:
        for cycles in args.cycles:
            name = f'{angle}-{cycles}'
            text, hkl = case(ANGLES[angle], cycles, args.command, args.add)
            result = final.run_case(args.output, name, text, hkl, reuse=args.reuse,
                                    statistics_only=cycles < 2)
            listing = (args.output/'shelxl'/name/'t.lst').read_text(encoding='latin-1')
            if cycles == 1 and args.diagnostic:
                result['diagnostic'] = diagnostic(text, hkl, listing)
            result['table_rows'] = [line.strip() for line in listing.splitlines()
                                    if re.search(r'\s(?:ISOR|SIMU) U\d\d\b', line)]
            result['compared'] = sum(row.get('ok') is True and not row.get('summary')
                                     for row in result['rows'])
            results.append(result)
            (args.output/'results.json').write_text(json.dumps(results, indent=2)+'\n')
            print(json.dumps({k: result[k] for k in ('name', 'n_restraints', 'last_shift',
                             'shelxl_last_shift', 'converged', 'compared')}), flush=True)
            if result['n_restraints'] != result['shelxl']['n_restraints']:
                failed = True
            if cycles != 1 and (result['failures'] or
                    (cycles >= 2 and (not result['converged'] or not result['compared']))):
                failed = True
    raise SystemExit(1 if failed else 0)


if __name__ == '__main__':
    main()
