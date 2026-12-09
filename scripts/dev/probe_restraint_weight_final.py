"""Converged comparisons with shelxl for tightly restrained inputs, after the sigma_eff rule (step 18-1f).

Structures the rule was not tuned on: COD 2023204 (own geometry), COD 2022795 and 2023085 (converging ones of the
DFIX study), and CCDC 2333601 (the deposited DFIX / DANG kept; shelxl does not converge on it, so it is only run on
request: --cases ccdc2333601_dfix).
Restraints with a sigma so tight that the start |delta| exceeds 100 sigma: DFIX (sigma .001, delta .15 A), CHIV
(sigma .001, delta .15 A^3), FLAT (sigma .0002), DELU (sigma .001, a U of .45 on one atom).  And the SADI input of
18-1e whose |delta| > 100 sigma survives convergence (shelxl did not converge in 150 cycles there).

A case counts only when both programs converge (spec section 2), nothing fails, at least one parameter is compared, and
the restraint numbers agree (at least 1).  After the run takanawa's final |delta| and sigma_eff of the tight rows are
listed.

PYTHONPATH=src:scripts/dev <main env>/bin/python scripts/dev/probe_restraint_weight_final.py [--cases ...] [--cycles N]
Output: out/rwrule/final/, results.json
"""
import argparse
import json
from pathlib import Path

import numpy as np

import probe_dfix_final as final
import probe_dfix_weights as probe
import probe_restraint_weight_rule as rule
from takanawa import job
from takanawa.shelx import insfile

OUT = Path('out/rwrule/final')


def passed(payload):
    return bool(payload['converged'] and len(payload['rows']) >= 1 and not payload['failures']
                and payload['n_restraints'] == payload['shelxl']['n_restraints'] >= 1)


def cod_template(number):
    path = next(Path('tests/data/cod').rglob(number + '.cif'))
    dep = rule.cifref.read_deposit(path)
    text = rule.shelxl.edited(dep.res_text, drop=rule.RESTRAINTS | rule.base.scenarios.OUTPUT_ONLY | {'MORE', 'EXTI', 'TWIN', 'BASF'},
                              ls_cycles=1)
    text = rule.shelxl.with_disp(text, {el: (0., 0.) for el in insfile.read(text).sfac})
    return text, dep.hkl_text


def cod_inputs(number='2023204'):
    text, hkl = cod_template(number)
    labels, p, heavy, ucart = rule.cod_geometry(text)
    d = lambda i, j: float(np.linalg.norm(p[i] - p[j]))
    bonds = [(i, j) for a, i in enumerate(heavy) for j in heavy[a+1:] if d(i, j) < 1.65]
    near = lambda i, j: d(i, j) < 1.75
    nb = {i: [j for j in heavy if j != i and near(i, j)] for i in heavy}
    centre = next(i for i in heavy if len(nb[i]) == 3)
    paths = [(a, b, c) for (a, b) in bonds for c in nb[b] if c != a and (b, c) in set(bonds) | {(y, x) for x, y in bonds}]
    chains = [(a, b, c, e) for (a, b, c) in paths for e in nb[c] if e not in (a, b)]
    flat = max(chains, key=lambda ch: abs(rule.flat_volume(*[p[i] for i in ch])))
    lab = lambda *ix: ' '.join(labels[i] for i in ix)
    b0 = bonds[0]
    volume = rule.vol4(p[centre], *[p[j] for j in nb[centre]])
    tag = 'cod' if number == '2023204' else 'cod' + number
    yield tag + '_dfix', text, hkl, ['DFIX %.6f .001 %s' % (d(*b0) + .15, lab(*b0))]
    yield tag + '_chiv', text, hkl, ['CHIV %.6f .001 %s' % (volume + .15, lab(centre))]
    if number != '2023204':
        return
    yield 'cod_flat', text, hkl, ['FLAT .0002 %s' % lab(*flat)]
    big = rule.set_big_u(text, labels[b0[0]], .45)
    yield 'cod_delu', big, hkl, ['DELU .001 .001 %s' % lab(*b0)]
    # the SADI of 18-1e that leaves |delta| > 100 sigma at the end
    a, b, c = next(x for x in paths)
    yield 'cod_sadi_conflict', text, hkl, ['SADI .0005 %s %s' % (lab(a, b), lab(a, c))]


def ccdc_inputs():
    deposit = probe.base.scenarios.cifref.read_deposit(Path('tests/data/2333601.cif'))
    text = probe.shelxl.edited(deposit.res_text, drop=probe.base.scenarios.OUTPUT_ONLY | (probe.DROP - {'DFIX', 'DANG'})
                               | {'EXTI', 'TWIN', 'BASF'})
    text = probe.shelxl.with_disp(text, {el: (0., 0.) for el in insfile.read(text).sfac})
    r = probe.base.refinement(text, deposit.hkl_text)
    xs = r.model.xray_structure
    heavy = [i for i, a in enumerate(r.model.ins.atoms) if a.element.upper() not in ('H', 'D')]
    sites = np.array(xs.sites_cart())
    d = lambda i, j: float(np.linalg.norm(sites[i] - sites[j]))
    labels = [a.label for a in xs.scatterers()]
    bond = next((i, j) for k, i in enumerate(heavy) for j in heavy[k+1:] if d(i, j) < 1.6)
    centre = next(i for i in heavy if sum(d(i, j) < 1.75 for j in heavy if j != i) == 3)
    neighbours = [j for j in heavy if j != centre and d(centre, j) < 1.75]
    volume = rule.vol4(sites[centre], *[sites[j] for j in neighbours])
    lab = lambda *ix: ' '.join(labels[i] for i in ix)
    yield 'ccdc2333601_dfix', text, deposit.hkl_text, ['DFIX %.6f .001 %s' % (d(*bond) + .15, lab(*bond))]
    yield 'ccdc2333601_chiv', text, deposit.hkl_text, ['CHIV %.6f .001 %s' % (volume + .15, lab(centre))]


def run_case(name, text, hkl, lines, cycles):
    ins = probe.shelxl.edited(text, ls_cycles=cycles, add=['MORE 3', *lines])
    payload = final.run_case(OUT, name, ins, hkl)
    tk = job.refine_files(OUT / 'takanawa' / name / 't.ins', strict=True)
    rows = []
    for row in tk.refinement.display_rows():
        delta = abs(row.target - row.value)
        # SADI rows hold tuples of atoms; flatten before reading .index (a tuple's .index is a method)
        flat = [x for a in row.atoms for x in (a if isinstance(a, tuple) else (a,))]
        rows.append(dict(kind=row.kind, atoms=[str(getattr(a, 'index', a)) for a in flat][:4], delta=delta,
                         sigma=row.sigma, sigma_eff=max(row.sigma, delta / 100)))
    tight = [r for r in rows if r['sigma'] <= .001 and r['kind'] in ('DFIX', 'DANG', 'SADI', 'CHIV', 'FLAT', 'DELU')]
    return dict(name=name, passed=passed(payload), converged=payload['converged'], failures=[f['item'] for f in payload['failures']],
                compared=len(payload['rows']), n_restraints=payload['n_restraints'],
                shelxl_n_restraints=payload['shelxl']['n_restraints'], last_shift=payload['last_shift'],
                shelxl_last_shift=payload['shelxl_last_shift'], cycles=len(tk.cycles), tight_rows=tight[:6])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--cases', nargs='*')
    ap.add_argument('--cycles', type=int, default=60)
    args = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    results = []
    for name, text, hkl, lines in [*cod_inputs(), *cod_inputs('2022795'), *cod_inputs('2023085'), *ccdc_inputs()]:
        if (args.cases and name not in args.cases) or (not args.cases and name.startswith('ccdc')):
            continue
        try:
            info = run_case(name, text, hkl, lines, args.cycles)
        except insfile.ShelxError as error:       # an unsupported form is not a pass
            info = dict(name=name, passed=False, not_run=str(error))
        results.append(info)
        print(json.dumps(info), flush=True)
        (OUT / 'results.json').write_text(json.dumps(results, indent=1) + '\n')


if __name__ == '__main__':
    main()
