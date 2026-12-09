"""Observe LIST 4 when a twin law produces half-integral indices."""

from pathlib import Path
from collections import Counter

from takanawa.dev import fcf_check, shelxl


def main():
    source = Path('out/twin/ls0')
    ins = (source / 'cmp.ins').read_text().replace(
        'TWIN 0 -1 0 1 -1 0 0 0 1 3', 'TWIN 0.5 0 0 0 1 0 0 0 -1 2')
    hkl = (source / 'cmp.hkl').read_text()
    results = []
    for value in (0, 1):
        path = Path('out/twin/noninteger') / str(value)
        path.mkdir(parents=True, exist_ok=True)
        (path / 'cmp.ins').write_text(ins.replace('BASF 0.2 0.3', 'BASF %d' % value))
        (path / 'cmp.hkl').write_text(hkl)
        result = shelxl.run(path, 'cmp', flags=('-t1',), mem='2g')
        if result.returncode:
            raise RuntimeError(result.stdout + result.stderr)
        rows = fcf_check.read((path / 'cmp.fcf').read_text()).rows
        results.append({r.hkl: r.values['fc2'] for r in rows})
    counts = Counter()
    samples = []
    for h, value in results[1].items():
        parity = 'odd' if h[0] % 2 else 'even'
        counts[(parity, 'zero' if abs(value) < .005 else 'nonzero')] += 1
        if parity == 'odd' and len(samples) < 5:
            samples.append((h, results[0][h], value))
    print(counts, 'odd examples', samples)


if __name__ == '__main__':
    main()
