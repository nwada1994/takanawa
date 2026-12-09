"""Measure before/after legacy scaling and unrestrained numerical parity.

Use the same script with PYTHONPATH pointing at an archived pre-change src/
under out/, then the current src/. Inputs and all generated data stay in out/.
No SHELXL process is started here; these are paired takanawa evaluations.
"""
from __future__ import annotations

import argparse
from contextlib import contextmanager
from dataclasses import asdict
import json
from pathlib import Path
import hashlib

import numpy as np
from cctbx import adptbx
import probe_dfix_weights as probe
from takanawa.dev import compare
from takanawa.shelx import insfile


def inputs(legacy):
    paths = sorted(Path('tests/data/cod').rglob('*.cif'))
    if legacy:
        paths += [Path('tests/data')/(n+'.cif') for n in ('2333601', '2506278')]
    for path in paths:
        deposit = probe.base.scenarios.cifref.read_deposit(path)
        keep = {'DFIX', 'DANG', 'SADI', 'DELU', 'SIMU', 'RIGU', 'ISOR'} if legacy else set()
        present = {r.keyword for r in insfile.read(deposit.res_text).records}
        if legacy and not (present & keep):
            continue
        text = probe.shelxl.edited(deposit.res_text,
            drop=probe.base.scenarios.OUTPUT_ONLY | (probe.DROP - keep) |
                 {'EXTI', 'TWIN', 'BASF', 'DEFS', 'SUMP', 'CHIV', 'XNPD', 'BUMP'})
        text = probe.shelxl.with_disp(text, {el: (0., 0.) for el in insfile.read(text).sfac})
        yield path.stem, text, deposit.hkl_text


@contextmanager
def legacy_divisor(r, previous):
    """Isolate the legacy denominator; keep all other current product rules."""
    if not previous:
        yield
        return
    from takanawa import restraints
    original = restraints.evaluate_legacy

    def rows_with_previous_divisor(manager, xs, rp):
        rows = original(manager, xs, rp)
        n = r.fo_sq.size()
        rows.weights *= n/(n-rp.n_independents)
        return rows

    restraints.evaluate_legacy = rows_with_previous_divisor
    try:
        yield
    finally:
        restraints.evaluate_legacy = original


def snapshot(text, hkl, cycles, previous_legacy_divisor=False):
    r = probe.base.refinement(text, hkl)
    with legacy_divisor(r, previous_legacy_divisor):
        return snapshot_refinement(r, text, hkl, cycles, previous_legacy_divisor)


def snapshot_refinement(r, text, hkl, cycles, previous_legacy_divisor):
    r.evaluate()
    r.run(cycles)
    stats = r.evaluate()
    restrained_goof = r.listed_restrained_goof(stats)
    count = r.n_restraints
    # Keep the original before-change covariance path in its own interpreter.
    su = compare.takanawa_su(r)
    xs = r.model.xray_structure
    return dict(unsupported=r.model.unsupported, stats=asdict(stats), restrained_goof=restrained_goof, count=count,
                input_sha256=hashlib.sha256((text+'\0'+hkl).encode('latin-1')).hexdigest(),
                cycles=cycles, labels=[s.label for s in xs.scatterers()],
                previous_legacy_divisor=previous_legacy_divisor,
                n=stats.n_all, p=stats.n_parameters,
                old_to_new_weight_ratio=(stats.n_all-stats.n_parameters+1)/stats.n_all,
                sites=[list(s.site) for s in xs.scatterers()],
                u=[list(s.u_star) if s.flags.use_u_aniso() else s.u_iso for s in xs.scatterers()],
                u_cif=[list(adptbx.u_star_as_u_cif(xs.unit_cell(), s.u_star))
                       if s.flags.use_u_aniso() else s.u_iso for s in xs.scatterers()],
                occupancies=[s.occupancy for s in xs.scatterers()],
                fvar=r.free_variables(), su=su,
                last_shift=r.cycles[-1].max_shift_over_su if r.cycles else None)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--legacy', action='store_true')
    parser.add_argument('--previous-legacy-divisor', action='store_true',
                        help='current engine control: legacy Q/(n-p+1), refreshed each build')
    parser.add_argument('--cycles', type=int, default=10)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--cases', nargs='*')
    args = parser.parse_args()
    args.output.parent.mkdir(parents=True, exist_ok=True)
    result = json.loads(args.output.read_text()) if args.output.exists() else {}
    for name, text, hkl in inputs(args.legacy):
        if args.cases and name not in args.cases:
            continue
        if name in result:
            digest = hashlib.sha256((text+'\0'+hkl).encode('latin-1')).hexdigest()
            if (result[name].get('input_sha256') != digest or result[name].get('cycles') != args.cycles
                    or result[name].get('previous_legacy_divisor', False) != args.previous_legacy_divisor):
                raise RuntimeError('Existing snapshot has different input: '+name)
            print(name, 'saved snapshot', flush=True)
            continue
        result[name] = snapshot(text, hkl, args.cycles, args.previous_legacy_divisor)
        args.output.write_text(json.dumps(result, indent=2)+'\n')
        print(name, result[name]['count'], result[name]['stats']['wr2'],
              result[name]['restrained_goof'], flush=True)


if __name__ == '__main__':
    main()
