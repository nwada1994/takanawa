"""Independent AFIX review comparisons, including written-result rereads."""
from pathlib import Path
from takanawa.dev import compare
from probe_afix_shapes_compare import case
from probe_afix_shapes_h import make_case

root = Path('out/afix-shapes/review')
def run(name, text, hkl):
    try:
        result = compare.compare(text, hkl, root / name, mem='2g')
        print(name, 'failures', len(result.failures), [(r.item, r.shelxl, r.takanawa) for r in result.failures], flush=True)
        return result
    except Exception as e:
        print(name, 'ERROR', repr(e), flush=True)

for symbol, seed in [('P -1', 173), ('P 1 21/c 1', 181)]:
    for m in (5, 6):
        for n in (6, 9):
            for d in ([None, 1.47] if n == 9 else [None]):
                text, hkl = case(m, n, symbol, seed, .12, d=d)
                run(f'hold_{seed}_{m}_{n}_{d}', text, hkl)
    for n in (6, 9):
        text, hkl = make_case(False, n, symbol, seed)
        name = f'h_{seed}_{n}'
        run(name, text, hkl)
        res = (root / name / 'takanawa' / 'cmp.res').read_text()
        run(name + '_reread', res, hkl)
        legacy = res.replace('AFIX  66', 'AFIX   6') if n == 6 else res
        run(name + '_legacy', legacy, hkl)
