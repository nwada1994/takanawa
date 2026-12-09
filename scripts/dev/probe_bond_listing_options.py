"""Observe BOND argument forms using an existing synthetic input."""
from pathlib import Path
from takanawa.dev import shelxl

p = Path('out/bond-listing/basic').resolve()
for name, bond in [('one', 'BOND 1'), ('two', 'BOND 2'), ('range', 'BOND 1 2'),
                   ('name', 'BOND C1'), ('none', 'REM no bond')]:
    q = Path('out/bond-listing/opt_' + name).resolve()
    q.mkdir(parents=True, exist_ok=True)
    (q/'t.ins').write_text((p/'t.ins').read_text().replace('BOND\n', bond+'\n'))
    (q/'t.hkl').write_text((p/'t.hkl').read_text())
    r = shelxl.run(q, 't', flags=('-t1',), mem='2g', timeout=60)
    print(name, r.returncode, flush=True)
