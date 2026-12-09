"""Check one metric-preserving twofold law against SHELXL LIST 4."""

from pathlib import Path

import numpy as np
from takanawa import fourier_data
from takanawa.dev import fcf_check, shelxl
from takanawa.shelx import build


def main():
    source = Path('out/twin/ls0')
    ins = (source / 'cmp.ins').read_text()
    ins = ins.replace('6.308 8.146 6.466', '6.308 6.308 6.466')
    ins = ins.replace('TWIN 0 -1 0 1 -1 0 0 0 1 3', 'TWIN 0 1 0 1 0 0 0 0 -1 2')
    ins = ins.replace('BASF 0.2 0.3', 'BASF 1')
    path = Path('out/twin/metric')
    path.mkdir(parents=True, exist_ok=True)
    (path / 'cmp.ins').write_text(ins)
    (path / 'cmp.hkl').write_text((source / 'cmp.hkl').read_text())
    result = shelxl.run(path, 'cmp', flags=('-t1',), mem='2g')
    if result.returncode:
        raise RuntimeError(result.stdout + result.stderr)
    rows = fcf_check.read((path / 'cmp.fcf').read_text()).rows
    xs = build.build(ins).xray_structure
    indices = [(r.hkl[1], r.hkl[0], -r.hkl[2]) for r in rows]
    factors, _ = fourier_data.structure_factors(indices, xs.crystal_symmetry(), xs)
    errors = np.abs(np.abs(np.asarray(factors)) ** 2 - [r.values['fc2'] for r in rows])
    print('rows', len(rows), 'median', np.median(errors), 'max', np.max(errors))


if __name__ == '__main__':
    main()
