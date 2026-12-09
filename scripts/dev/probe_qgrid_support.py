"""Contrast representative-index support at fixed cell and shortest spacing.

The three controls were fixed in docs/findings/qgrid-index-support.md before
running SHELXL. This diagnostic does not propose a production acceptance rule.
"""
from __future__ import annotations

import argparse
from functools import lru_cache
import hashlib
import json
from pathlib import Path
import re

import numpy as np

from takanawa import grids
from takanawa.dev import fcf_check, fourier_check as fc, shelxl
from takanawa.reflections import representative
from takanawa.shelx import build

SAVED = (
    'out/qpeaks/resume-merge-synth/v1100/shelxl/v110.res',
    'out/qpeaks/resume-merge-synth/v1050/shelxl/v105.res',
    'out/qpeaks/offset-regressions/15694060/shelxl/1569406.res',
    'out/qpeaks/offset-regressions/20232440/shelxl/2023244.res',
    'out/qgrid-resume/controls/fine/x.res',
    'out/qgrid-resume/controls/coarse/x.res',
    'out/qgrid-resume/controls/short_c/x.res',
)
# name, SAVED index, representative axis, inclusive cap, freeze final model
CASES = (('v105_l8', 1, 2, 8, True), ('fine_h4', 4, 0, 4, False),
         ('1569406_k7', 2, 1, 7, True))


def digest(text):
    return hashlib.sha256(text.encode()).hexdigest()


def raw_rows(text):
    rows = []
    for line in text.splitlines():
        h = tuple(int(line[i:i + 4]) for i in (0, 4, 8))
        if h == (0, 0, 0):
            return rows, line
        if len(line) < 28:
            raise ValueError('short HKL record')
        rows.append((h, line))
    raise ValueError('missing HKL terminator')


def index_tools(xs):
    sg = xs.space_group()

    @lru_cache(maxsize=None)
    def rep(h):
        return representative(h, sg, friedel=True)

    def classes(rows):
        return {rep(h) for h, _ in rows if not sg.is_sys_absent(h)}

    return rep, classes


def support(indices, uc):
    ordered = sorted(set(indices))
    if not ordered:
        raise ValueError('empty reflection support')
    d = [uc.d(h) for h in ordered]
    low = min(d)
    return dict(count=len(ordered), maximum=np.abs(ordered).max(axis=0).tolist(),
                dmin=low, shortest=[h for h, v in zip(ordered, d) if abs(v - low) < 1e-12])


def inspect(path):
    for suffix in ('.res', '.fcf', '.lst', '.hkl'):
        q = path.with_suffix(suffix)
        if not q.is_file() or not q.stat().st_size:
            raise ValueError(f'missing or empty output: {q}')
    xs = build.build(path.read_text()).xray_structure
    doc = fcf_check.read(path.with_suffix('.fcf').read_text())
    if doc.list_code != 6 or not doc.rows:
        raise ValueError(f'{path}: missing LIST 6 rows')
    if not np.allclose(doc.cell, xs.unit_cell().parameters(), rtol=0, atol=1e-7):
        raise ValueError(f'{path}: FCF and model cells differ')
    rep, classes = index_tools(xs)
    rows, _ = raw_rows(path.with_suffix('.hkl').read_text())
    raw_classes = classes(rows)
    actual = {rep(tuple(r.hkl)) for r in doc.rows}
    if actual != raw_classes:
        raise ValueError(f'{path}: unexpected FCF classes: '
                         f'{len(raw_classes - actual)} missing, {len(actual - raw_classes)} extra')
    if any(xs.space_group().is_sys_absent(tuple(r.hkl)) for r in doc.rows):
        raise ValueError(f'{path}: systematic absence in FCF')
    want = fc.printed_grid(path.with_suffix('.lst').read_text())
    if want is None:
        raise ValueError(f'{path}: missing automatic grid')
    info = dict(path=str(path), group=str(xs.space_group().info()),
                cell=xs.unit_cell().parameters(), dmin_header=doc.d_high,
                raw_records=len(rows),
                raw_absences=sum(xs.space_group().is_sys_absent(h) for h, _ in rows),
                raw=support([h for h, _ in rows], xs.unit_cell()),
                representatives=support(actual, xs.unit_cell()),
                fcf_rows=len(doc.rows), fcf_classes_verified=True,
                shelxl=want.printed(),
                current=grids.automatic_grid(xs.space_group(), xs.unit_cell(), doc.d_high).printed())
    return info, xs, actual, want


def frozen_model(path):
    # Only a final model is frozen; post-HKLF Q/REM records do not enter it.
    lines = []
    for line in path.read_text().splitlines():
        if line.startswith('HKLF'):
            lines.extend(('LIST 6', line, 'END', ''))
            break
        if re.match(r'^L\.S\.', line):
            line = 'L.S. 0'
        if line.startswith('LIST '):
            continue
        lines.append(line)
    else:
        raise ValueError(f'{path}: no HKLF record')
    text = '\n'.join(lines)
    if text.count('L.S. 0') != 1:
        raise ValueError(f'{path}: could not freeze model')
    return text


def saved_run(directory, model, hkl, allow_run):
    directory.mkdir(parents=True, exist_ok=True)
    p = directory / 'x.res'
    inputs = dict(ins=digest(model), hkl=digest(hkl))
    manifest = directory / 'manifest.json'
    if p.exists():
        if not manifest.exists():
            raise ValueError(f'{directory}: saved run has no provenance manifest')
        recorded = json.loads(manifest.read_text())
        if recorded['inputs'] != inputs:
            raise ValueError(f'{directory}: saved inputs changed')
        for suffix, expected in recorded['files'].items():
            if digest((directory / ('x' + suffix)).read_text()) != expected:
                raise ValueError(f'{directory}: saved file changed: {suffix}')
    else:
        if not allow_run:
            raise ValueError(f'{directory}: no saved run; use --run for the fixed controls')
        (directory / 'x.ins').write_text(model)
        (directory / 'x.hkl').write_text(hkl)
        print('running', directory, flush=True)
        proc = shelxl.run(directory.resolve(), 'x', flags=('-t1',), mem='2g', timeout=300)
        (directory / 'stdout.log').write_text(proc.stdout)
        (directory / 'stderr.log').write_text(proc.stderr)
        if (proc.returncode or 'finished at' not in proc.stdout or
                'Highest peak' not in proc.stdout or 'Deepest hole' not in proc.stdout):
            raise ValueError(f'{directory}: failed or incomplete SHELXL run')
        inspect(p)
        files = {s: digest((directory / ('x' + s)).read_text())
                 for s in ('.ins', '.hkl', '.res', '.fcf', '.lst')}
        manifest.write_text(json.dumps(dict(inputs=inputs, files=files), indent=2))
    return p


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root', type=Path, default=Path('.'))
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--runs', type=Path, required=True)
    parser.add_argument('--run', action='store_true')
    args = parser.parse_args()
    paths = [args.root / s for s in SAVED]
    observations = [inspect(p) for p in paths]
    prepared = []
    for name, index, axis, cap, freeze in CASES:
        path = paths[index]
        _, xs, expected_base, _ = observations[index]
        model = frozen_model(path) if freeze else path.with_suffix('.ins').read_text()
        hkl = path.with_suffix('.hkl').read_text()
        rep, classes = index_tools(xs)
        rows, end = raw_rows(hkl)
        selected = [(h, line) for h, line in rows if abs(rep(h)[axis]) <= cap]
        filtered = '\n'.join([line for _, line in selected] + [end, ''])
        expected = {h for h in expected_base if abs(h[axis]) <= cap}
        if classes(selected) != expected:
            raise ValueError(f'{name}: raw class filtering differs from FCF selection')
        before = support(expected_base, xs.unit_cell())
        after = support(expected, xs.unit_cell())
        if abs(before['dmin'] - after['dmin']) > 1e-12:
            raise ValueError(f'{name}: shortest spacing changed')
        prepared.append((name, index, path, model, hkl, filtered, freeze, expected, before, after))
    pairs = []
    for name, index, path, model, hkl, filtered, freeze, expected, before, after in prepared:
        baseline = (saved_run(args.runs / name / 'base', model, hkl, args.run)
                    if freeze else path)
        # Detect source changes during this diagnostic, not historical provenance.
        # The old fine bundle has no input/output manifest from its original run.
        if not freeze and (path.with_suffix('.ins').read_text() != model or
                           path.with_suffix('.hkl').read_text() != hkl):
            raise ValueError(f'{name}: source inputs changed during this diagnostic')
        reduced = saved_run(args.runs / name / 'reduced', model, filtered, args.run)
        b, bx, bset, bg = inspect(baseline)
        r, rx, rset, rg = inspect(reduced)
        _, _, original_set, original_grid = observations[index]
        if bset != original_set or rset != expected:
            raise ValueError(f'{name}: actual output classes differ from the planned sets')
        if (str(bx.space_group().info()) != str(rx.space_group().info()) or
                not np.allclose(b['cell'], r['cell'], rtol=0, atol=1e-12) or
                abs(b['representatives']['dmin'] - r['representatives']['dmin']) > 1e-12):
            raise ValueError(f'{name}: output symmetry, metric or shortest spacing changed')
        pair = dict(name=name, baseline=b, reduced=r, support_before=before, support_after=after,
                    source_grid_matches_frozen=fc.same_grid(bg, original_grid),
                    same_grid=fc.same_grid(bg, rg),
                    model_sha256=digest(model), baseline_hkl_sha256=digest(hkl),
                    reduced_hkl_sha256=digest(filtered))
        pairs.append(pair)
        print(name, 'same_grid', pair['same_grid'], 'source_grid', pair['source_grid_matches_frozen'],
              'support', before['maximum'], '->', after['maximum'], flush=True)
    result = dict(saved=[o[0] for o in observations], pairs=pairs)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    temporary = args.output.with_suffix(args.output.suffix + '.tmp')
    temporary.write_text(json.dumps(result, indent=2))
    temporary.replace(args.output)


if __name__ == '__main__':
    main()
