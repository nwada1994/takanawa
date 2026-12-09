"""Observe each twin component in LIST 4 for an adjustment input."""

from pathlib import Path

import numpy as np
from takanawa import fourier_data
from takanawa.dev import fcf_check, shelxl
from takanawa.shelx import build


def main():
    source = Path('out/twin/ls0')
    ins = (source / 'cmp.ins').read_text()
    hkl = (source / 'cmp.hkl').read_text()
    observed = []
    for name, values in [('first', '0 0'), ('second', '1 0'), ('third', '0 1')]:
        path = Path('out/twin/laws') / name
        path.mkdir(parents=True, exist_ok=True)
        (path / 'cmp.ins').write_text(ins.replace('BASF 0.2 0.3', 'BASF ' + values))
        (path / 'cmp.hkl').write_text(hkl)
        result = shelxl.run(path, 'cmp', flags=('-t1',), mem='2g')
        if result.returncode:
            raise RuntimeError(result.stdout + result.stderr)
        rows = fcf_check.read((path / 'cmp.fcf').read_text()).rows
        observed.append({r.hkl: r.values['fc2'] for r in rows})
    xs = build.build(ins).xray_structure
    cs = xs.crystal_symmetry()
    indices = list(observed[0])
    matrix = np.array([[0, -1, 0], [1, -1, 0], [0, 0, 1]])
    for label, law in [('identity', np.eye(3, dtype=int)), ('R', matrix),
                       ('R2', matrix @ matrix), ('Rt', matrix.T), ('Rt2', matrix.T @ matrix.T)]:
        factors, _ = fourier_data.structure_factors([tuple(law @ h) for h in indices], cs, xs)
        calculated = np.abs(np.asarray(factors)) ** 2
        for i, values in enumerate(observed):
            difference = np.abs(calculated - np.array([values[h] for h in indices]))
            print(label, i + 1, 'median', np.median(difference), 'max', np.max(difference), flush=True)


if __name__ == '__main__':
    main()
