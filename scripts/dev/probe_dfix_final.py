"""Converged native-distance comparisons with cached, audited SHELXL runs."""
from __future__ import annotations

import argparse
from dataclasses import asdict
import json
from pathlib import Path
import re

import numpy as np
import probe_dfix_weights as probe
from takanawa import job
from takanawa.dev import compare
from takanawa.shelx import insfile


def chain_inputs(n_cycles):
    riding = probe.survey.probe.ins_text(1)
    riding = '\n'.join(line for line in riding.splitlines() if not line.startswith(('O2', 'PART')))
    riding = riding.replace('FVAR 1.0 0.6', 'FVAR .8')+'\n'
    special = probe.shelxl.edited(probe.survey.probe.npd_axis_ins_text(physical=True).replace(
        'UNIT 8', 'DISP C 0 0 0\nUNIT 8'), drop={'DAMP'})
    simple = probe.micro().replace('LATT 1', 'LATT 1\nSYMM -x,y,-z')
    simple = re.sub(r'^(C1 1) \S+ (\S+) \S+', r'\1 0 \2 0', simple, flags=re.M)
    for name, text, labels, op in [
        ('riding_external', riding, ('O1', 'H3A'), 'x,y,z'),
        ('riding_parent', riding, ('C3', 'H3A'), 'x,y,z'),
        ('special', special, ('C1', 'SP5'), 'x,y,z'),
        ('special_simple', simple, ('C1', 'C2'), 'x,y,z'),
        ('eqiv', probe.micro(), ('C1', 'C2'), '-x,-y,-z')]:
        hkl = (probe.survey.probe.hkl_text(text, d_min=.7, seed=143) if name == 'special'
               else probe.data(text, dmin=1.1, seed=143))
        r, eq = probe.state(text, hkl)
        text = probe.base.scenarios.with_osf(text, np.sqrt(eq['k']))
        target = round(probe.bond(r, labels, op)[0]+.1, 6)
        extra = ['EQIV $1 '+op] if op != 'x,y,z' else []
        extra += ['DFIX %.6f .002 %s %s%s' %
                  (target, *labels, '_$1' if op != 'x,y,z' else ''), 'MORE 3', 'DAMP .7 15']
        yield name, probe.shelxl.edited(text, ls_cycles=n_cycles, drop={'DAMP', 'MORE'}, add=extra), hkl


def calibration_inputs(n_cycles, dense=False):
    for group, merg in [('centric', 2), ('nonpolar', 2), ('nonpolar', 3)]:
        text = probe.micro(group, merg)
        hkl = probe.data(text, dmin=1.1 if dense else 1.7)
        r, eq = probe.state(text, hkl)
        text = probe.base.scenarios.with_osf(text, np.sqrt(eq['k']))
        for sigma in (.002, .02, .2):
            yield '%s_m%d_s%g' % (group, merg, sigma), probe.shelxl.edited(
                text, ls_cycles=n_cycles, add=['DFIX 1.6 %g C1 C2' % sigma, 'MORE 3']), hkl
    for linked in (False, True):
        text = probe.micro().replace('FVAR .8', 'FVAR .8 .7')
        if linked:
            text = text.replace('11 0.025000', '21 0.025000')
        hkl = probe.data(text, dmin=1.1 if dense else 1.7)
        r, eq = probe.state(text, hkl)
        text = probe.base.scenarios.with_osf(text, np.sqrt(eq['k']))
        yield 'fv_'+('linked' if linked else 'only'), probe.shelxl.edited(
            text, ls_cycles=n_cycles, add=['DFIX 21.5 .02 C1 C2', 'MORE 3']), hkl


def heldout_inputs(n_cycles):
    for number in ('2023085', '1573263', '1569852', '1569231', '2022795', '2023082', '2333601'):
        paths = list(Path('tests/data').rglob(number+'.cif'))
        if len(paths) != 1:
            raise RuntimeError('Expected one CIF for '+number)
        deposit = probe.base.scenarios.cifref.read_deposit(paths[0])
        text = probe.shelxl.edited(deposit.res_text,
            drop=probe.base.scenarios.OUTPUT_ONLY | (probe.DROP-{'DFIX', 'DANG'}) |
                 {'EXTI', 'TWIN', 'BASF'}, ls_cycles=n_cycles)
        text = probe.shelxl.with_disp(text, {el: (0., 0.) for el in insfile.read(text).sfac})
        if number not in ('1569852', '2333601'):
            text = probe.shelxl.edited(text, drop=probe.DROP)
            r = probe.base.refinement(text, deposit.hkl_text)
            xs = r.model.xray_structure
            if number == '2023085':
                labels = ('AU1', 'CL1')
                positions = [next(i for i, sc in enumerate(xs.scatterers())
                                  if sc.label.upper() == label) for label in labels]
            else:
                positions = [i for i, a in enumerate(r.model.ins.atoms)
                             if a.element.upper() not in ('H', 'D')][:2]
                labels = tuple(xs.scatterers()[i].label for i in positions)
            distance = probe.bond(r, labels)[0]
            selectors = tuple(r.model.ins.atoms[i].label for i in positions)
            text = probe.shelxl.edited(text, add=[
                'DFIX %.6f .002 %s %s' % (distance+.15, *selectors),
                'DANG %.6f .07 %s %s' % (distance+.05, *selectors)])
        yield number, text, deposit.hkl_text


# A final value is compared only when both programs have converged (spec §2, D-41).
# takanawa's last shift/su is read exactly. The .lst prints shift/su to three
# decimals, so 1e-4 cannot be read from it: SHELXL's printed maximum must be
# at most 0.001, the first printed value that is not 0.000 (a true value of
# at most about 0.0015). A missing value on either side is not converged.
TAKANAWA_SHIFT_LIMIT = 1e-4
SHELXL_PRINTED_SHIFT_LIMIT = 0.001


def converged(takanawa_shift, shelxl_shift):
    return (takanawa_shift is not None and takanawa_shift < TAKANAWA_SHIFT_LIMIT
            and shelxl_shift is not None and shelxl_shift <= SHELXL_PRINTED_SHIFT_LIMIT)


def run_case(output, name, text, hkl, reuse=False, statistics_only=False):
    summary = probe.survey.run_one(output/'shelxl', name, text, hkl, reuse)
    sd = output/'shelxl'/name
    td = output/'takanawa'/name
    td.mkdir(parents=True, exist_ok=True)
    (td/'t.ins').write_text(text, encoding='latin-1')
    (td/'t.hkl').write_text(hkl, encoding='latin-1')
    result = compare.Comparison(name)
    lst = probe.shelxl.read_listing((sd/'t.lst').read_text(encoding='latin-1'))
    tk = job.refine_files(td/'t.ins', strict=True)
    compare._statistics(result, lst, tk)
    if not statistics_only:
        compare._parameters(result, lst, insfile.read((sd/'t.res').read_text(encoding='latin-1')),
                            insfile.read((td/'t.res').read_text(encoding='latin-1')), tk)
    (td/'comparison.md').write_text(compare.format_comparison(result, all_rows=True))
    last_shift = tk.cycles[-1].max_shift_over_su if tk.cycles else None
    payload = dict(name=name, shelxl=summary, rows=[asdict(row) for row in result.rows],
                   failures=[asdict(row) for row in result.failures],
                   n_restraints=tk.refinement.n_restraints,
                   restrained_goof=tk.refinement.restrained_goof(tk.final),
                   last_shift=last_shift, shelxl_last_shift=lst.max_shift_over_su,
                   converged=converged(last_shift, lst.max_shift_over_su))
    (td/'comparison.json').write_text(json.dumps(payload, indent=2)+'\n')
    print(name, 'failures', len(result.failures), 'shift', last_shift,
          'shelxl shift', lst.max_shift_over_su, 'converged', payload['converged'], flush=True)
    return payload


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--cycles', type=int, default=40)
    parser.add_argument('--reuse', action='store_true')
    parser.add_argument('--dense', action='store_true')
    parser.add_argument('--suite', choices=['chain', 'calibration', 'heldout'], default='chain')
    parser.add_argument('--output', type=Path, default=Path('out/dfix/final'))
    parser.add_argument('--cases', nargs='*')
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    results = []
    inputs = {'chain': chain_inputs, 'heldout': heldout_inputs,
              'calibration': lambda n: calibration_inputs(n, args.dense)}[args.suite]
    for name, text, hkl in inputs(args.cycles):
        if args.cases and name not in args.cases:
            continue
        results.append(run_case(args.output, name, text, hkl, args.reuse))
        (args.output/'results.json').write_text(json.dumps(results, indent=2)+'\n')


if __name__ == '__main__':
    main()
