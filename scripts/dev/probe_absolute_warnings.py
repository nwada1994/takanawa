"""Three coarse, predeclared synthetic warning diagnostics; no threshold search."""
from pathlib import Path
import json

import numpy as np

from takanawa import reflections
from takanawa.dev import shelxl
from takanawa.shelx import build

def warning_cases():
    from probe_twin_synth import case

    ins, hkl = case(79, 0, cycles=0)
    ins = ins.replace('TWIN\nBASF 0.2\n', '')
    xs = build.build(ins).xray_structure
    raw = reflections.read_hklf4(hkl, xs.crystal_symmetry())
    fo = raw.map_to_asu()
    _, matches = fo.match_bijvoet_mates()
    pairs = list(matches.pairs())
    y, sigma = np.asarray(fo.data()), np.asarray(fo.sigmas())
    # Choose the strongest pair by its weaker I/sigma, before seeing SHELXL output.
    keep_pair = max(pairs, key=lambda ij: min(y[k]/sigma[k] for k in ij))
    dropped = {tuple(raw.indices()[j]) for i, j in pairs if (i, j) != keep_pair}
    one = '\n'.join(row for row in hkl.splitlines()
                    if tuple(int(row[k:k+4]) for k in (0, 4, 8)) not in dropped)+'\n'
    high_sigma = '\n'.join(row[:20]+'%8.2f' % (100*float(row[20:28]))
                           if tuple(int(row[k:k+4]) for k in (0, 4, 8)) != (0, 0, 0)
                           else row for row in hkl.splitlines())+'\n'
    cases = [('intermediate_dispersion', ins.replace('DISP $S 0.3 0.8 0', 'DISP $S 0.3 0.04 0'), hkl),
             ('all_pairs_high_sigma', ins, high_sigma), ('one_strong_pair', ins, one)]
    return cases


def main():
    root = Path('out/absolute/reinvestigation/warnings')
    for name, text, data in warning_cases():
        directory = root/name
        directory.mkdir(parents=True, exist_ok=True)
        (directory/'x.ins').write_text(text)
        (directory/'x.hkl').write_text(data)
        result = shelxl.run(directory, 'x', flags=('-t1',), mem='2g', timeout=180)
        if result.returncode:
            raise RuntimeError(result.stderr)
        lines = (directory/'x.lst').read_text(encoding='latin-1').splitlines()
        relevant = [row for row in lines if any(s in row for s in
                    ('classical fit', 'quotients', 'Absolute structure', 'Friedel pairs', 'Parsons'))]
        print(json.dumps({'case': name, 'lines': relevant}), flush=True)


if __name__ == '__main__':
    main()
