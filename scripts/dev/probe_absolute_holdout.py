"""Run the predeclared independent COD comparison exactly once per structure."""
from pathlib import Path
import json
import re
from takanawa.dev import cifref, listing_check, shelxl

root = Path('out/absolute/holdout')
items = [('1571068', '1571068.cif'), ('2022948', '2022948.cif'),
         ('2243787', '2243787.cif'), ('2243994', '2243994.cif'),
         ('1569406', 'extra/1569406.cif')]
pattern = re.compile(r'Flack x =\s*([-\d.]+)\((\d+)\) by classical fit')
for ident, filename in items:
    try:
        d = cifref.read_deposit(Path('tests/data/cod') / filename)
        ins = shelxl.edited(d.res_text, drop={'ACTA'}, ls_cycles=10)
        out = listing_check.run_both(ins, d.hkl_text, root / ident, 'x', mem='2g')
        a = pattern.search(out['shelxl'][1]); b = pattern.search(out['takanawa'][1])
        errors = [line for line in out['takanawa'][0].splitlines() if line.startswith(' ** ') and 'Warning:' not in line]
        row = {'id': ident, 'shelxl_classical': a.group(0) if a else None,
               'takanawa_classical': b.group(0) if b else None, 'errors': errors,
               'parsons_warning': 'Parsons x, su and quotient selection are not verified' in out['takanawa'][0],
               'classical_warning': 'classical absolute-structure x and su are not verified' in out['takanawa'][0]}
        if a and b:
            x0, su0, x1, su1 = float(a.group(1)), int(a.group(2)), float(b.group(1)), int(b.group(2))
            row['x_within'] = abs(x0-x1) < su0 * 0.001 * 0.05 + 0.001
            row['su_within_one_digit'] = abs(su0-su1) <= 1
        print(json.dumps(row, ensure_ascii=False), flush=True)
    except Exception as e:
        print(json.dumps({'id': ident, 'error': str(e)}, ensure_ascii=False), flush=True)
