"""Diagnose box/axis selection without changing production grid constants.

Use saved SHELXL outputs, or run three deliberately selected synthetic controls.
This is a general-hypothesis probe, not a space-group grid table generator.
"""

from __future__ import annotations

import argparse
from functools import lru_cache
from itertools import product
import json
from pathlib import Path
import sys

import numpy as np

from takanawa import grids
from takanawa.dev import fourier_check as fc, shelxl
from takanawa.shelx import build


@lru_cache(maxsize=None)
def boxes(group, axis):
    """Keep the least-volume covering boxes at *each* possible layer range."""
    other = [(axis + 1) % 3, (axis + 2) % 3]
    found = []
    for layer in grids._RANGES:
        at_range = []
        for across, down in product((1., .5), repeat=2):
            for sa, sd in product(grids._STARTS, repeat=2):
                if (across == 1. and sa) or (down == 1. and sd):
                    continue
                ranges, starts = [0.] * 3, [0.] * 3
                ranges[axis] = layer
                ranges[other[0]], ranges[other[1]] = across, down
                starts[other[0]], starts[other[1]] = sa, sd
                if grids.covers(group, ranges, starts):
                    at_range.append((tuple(ranges), tuple(starts)))
        if at_range:
            volume = min(np.prod(b[0]) for b in at_range)
            found.extend(b for b in at_range if np.prod(b[0]) <= volume + 1e-9)
    return tuple(found)


def operators(group, axis, mode):
    from cctbx import sgtbx
    selected = []
    order = [axis, (axis + 1) % 3, (axis + 2) % 3]
    for xyz in group:
        r = np.array(sgtbx.rt_mx(xyz).r().as_double()).reshape(3, 3)
        if mode == "layer" and any(r[axis, j] for j in range(3) if j != axis):
            continue
        if mode == "diagonal" and np.any(r - np.diag(np.diag(r))):
            continue
        if mode == "triangular" and np.any(np.triu(r[np.ix_(order, order)], 1)):
            continue
        selected.append(xyz)
    return tuple(selected)


def candidates(xs, dmin):
    uc = xs.unit_cell()
    lengths = uc.parameters()[:3]
    group = grids._group_key(xs.space_group())
    result = []
    for axis in range(3):
        other = [(axis + 1) % 3, (axis + 2) % 3]
        # Retain the production preference for equal-volume boxes at one range.
        by_range = {}
        for ranges, starts in boxes(group, axis):
            key = (-sum(lengths[i] for i in other if ranges[i] < 1.),
                   sum(starts[i] for i in other))
            if ranges[axis] not in by_range or key < by_range[ranges[axis]][0]:
                by_range[ranges[axis]] = key, ranges, starts
        for _, ranges, starts in by_range.values():
            N, n = grids._layers(uc, axis, ranges[axis], dmin)
            step = max((.02 if ranges[i] >= 1. else .01) * lengths[i] for i in other)
            limit = grids.ACCEPT_SLOPE * dmin + grids.ACCEPT_OFFSET - grids.ACCEPT_LAYERS * N * dmin
            result.append(dict(axis=axis, ranges=ranges, starts=starts, N=N, n=n,
                               nl=n + 3, step=step, limit=limit,
                               accepted=step <= limit + 1e-9))
    return result


def inspect(path):
    res, fcf, listing = (path.read_text(), path.with_suffix('.fcf').read_text(),
                         path.with_suffix('.lst').read_text())
    xs = build.build(res).xray_structure
    dmin = fc.data_resolution(fcf)
    current = grids.automatic_grid(xs.space_group(), xs.unit_cell(), dmin)
    want = fc.printed_grid(listing)
    assert want is not None
    options = candidates(xs, dmin)
    accepted = [o for o in options if o['accepted']]
    chosen = min(accepted, key=lambda o: (o['nl'], -o['axis'])) if accepted else None
    predicted = grids._build(chosen, xs.unit_cell().parameters()[:3], dmin) if chosen else current
    tied = [o for o in accepted if o['nl'] == chosen['nl']] if chosen else []
    result = dict(path=str(path), group=str(xs.space_group().info()),
                  cell=xs.unit_cell().parameters(), dmin=dmin,
                  shelxl=want.printed(), current=current.printed(), expanded=predicted.printed(),
                  current_matches=fc.same_grid(current, want),
                  expanded_matches=fc.same_grid(predicted, want),
                  tied_matches=any(fc.same_grid(grids._build(o, xs.unit_cell().parameters()[:3], dmin), want)
                                   for o in tied), options=options)
    return result


def validate_bundle(path):
    """Reject incomplete saved runs; never turn missing data into a match."""
    required = [path.with_suffix(suffix) for suffix in ('.res', '.fcf', '.lst')]
    missing = [str(p) for p in required if not p.is_file() or not p.stat().st_size]
    if missing:
        raise ValueError('missing or empty saved output: ' + ', '.join(missing))


def controls(root):
    sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'tests' / 'shelxl'))
    import fourier_synth as synth
    cell, sg, atoms = synth.make('P 63/m m c', 'hex', True, 20261024)
    # Fixed before observing new SHELXL results. Change one input factor at a time.
    cases = [('fine', (14., 14., 13.149, 90., 90., 120.), .7),
             ('coarse', (14., 14., 13.149, 90., 90., 120.), 1.2),
             ('short_c', (14., 14., 7., 90., 90., 120.), .8)]
    for name, cell, resolution in cases:
        directory = root / name
        directory.mkdir(parents=True, exist_ok=True)
        complete = synth.ins_text(cell, sg, atoms, False, ls=0)
        model = synth.ins_text(cell, sg, atoms, True, ls=0)
        hkl = synth.hkl_text(complete, resolution, 20261024)
        saved = directory / 'x.res'
        if saved.exists():
            # A repeat can reuse exactly these observations, not stale outputs.
            if ((directory / 'x.ins').read_text() != model or
                    (directory / 'x.hkl').read_text() != hkl):
                raise ValueError(f'{directory}: saved inputs differ from this control')
        else:
            (directory / 'x.ins').write_text(model)
            (directory / 'x.hkl').write_text(hkl)
            proc = shelxl.run(directory.resolve(), 'x', flags=('-t1',), mem='2g')
            (directory / 'stdout.log').write_text(proc.stdout)
            if (proc.returncode != 0 or 'Highest peak' not in proc.stdout or
                    'Deepest hole' not in proc.stdout):
                raise ValueError(f'{directory}: SHELXL failed or omitted map extrema')
        validate_bundle(saved)
        yield saved


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--controls', type=Path)
    parser.add_argument('--operator-contrast', action='store_true',
                        help='also report restricted-operation boxes for each saved model')
    parser.add_argument('saved', type=Path, nargs='*')
    args = parser.parse_args()
    if not args.saved and not args.controls:
        parser.error('supply saved .res files or --controls')
    for path in args.saved:
        validate_bundle(path)
    paths = list(args.saved)
    if args.controls:
        paths.extend(controls(args.controls))
    result = []
    for path in paths:
        info = inspect(path)
        if args.operator_contrast:
            xs = build.build(path.read_text()).xray_structure
            group = grids._group_key(xs.space_group())
            info['restricted_boxes'] = {
                str(axis): {mode: grids.layer_box(operators(group, axis, mode), axis,
                                                 xs.unit_cell().parameters()[:3])
                            for mode in ('full', 'layer', 'diagonal', 'triangular')}
                for axis in range(3)}
        result.append(info)
        print(path, 'current', info['current_matches'], 'expanded', info['expanded_matches'],
              'tied', info['tied_matches'], '\n ', info['shelxl'], '\n ', info['expanded'], flush=True)
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(json.dumps(result, indent=2))


if __name__ == '__main__':
    main()
