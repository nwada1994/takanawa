"""Check unchanged cases against the exact main revision c6bdb3c."""
from pathlib import Path
import re

import probe_dfix_weights as p
from restraint_table_parity_runner import run
from takanawa.dev import cifref

root = Path.cwd()
baseline = root / 'out/rigu-components/main-baseline/src'
out = root / 'out/rigu-components/parity'
inputs = []
for name, commands in [('none', []), ('rigu-cno', ['RIGU']),
                       ('delu', ['DELU C1 C2 C3'])]:
    text = p.micro()
    inputs.append((name, p.shelxl.edited(text, ls_cycles=5, add=commands),
                   p.data(text, dmin=1.1)))
dep = cifref.read_deposit(Path('tests/data/cod/2023204.cif'))
text = p.shelxl.edited(dep.res_text, ls_cycles=2,
                       drop=p.base.scenarios.OUTPUT_ONLY | p.DROP | {'ACTA', 'EXTI', 'TWIN', 'BASF'},
                       add=['RIGU'])
inputs.append(('cod-2023204', text, dep.hkl_text))
pattern = re.compile(r'(?: Disagreeable restraints before cycle\s+\d+\n.*?\n\n\n)? Summary of restraints applied in cycle\s+\d+\n.*?\n\n\n', re.S)
for name, text, hkl in inputs:
    for version, src in [('base', baseline), ('current', root / 'src')]:
        dest = out / name / version
        dest.mkdir(parents=True, exist_ok=True)
        (dest / 't.ins').write_text(text, encoding='latin1')
        (dest / 't.hkl').write_text(hkl, encoding='latin1')
        run(src, dest)
    a, b = (out / name / version for version in ('base', 'current'))
    for ext in ('res', 'fcf'):
        assert (a / ('t.' + ext)).stat().st_size and (a / ('t.' + ext)).read_bytes() == (b / ('t.' + ext)).read_bytes(), (name, ext)
    assert pattern.findall((a / 't.lst').read_text(encoding='latin1')) == pattern.findall((b / 't.lst').read_text(encoding='latin1')), (name, 'tables')
    print(name, 'res/fcf and tables identical', flush=True)
