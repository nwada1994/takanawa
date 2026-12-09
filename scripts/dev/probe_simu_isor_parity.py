"""Byte parity for inputs without SIMU/ISOR, against the branch base."""
from pathlib import Path
import re
import probe_dfix_weights as p
from restraint_table_parity_runner import run

root = Path.cwd()
baseline = root/'out/simu-isor/base/src'
out = root/'out/simu-isor/parity'
base = p.micro()
hkl = p.data(base, dmin=1.1)
for name, commands in [('none', []), ('delu', ['DELU C1 C2 C3']), ('rigu', ['RIGU C1 C2'])]:
    text = p.shelxl.edited(base, ls_cycles=5, add=commands)
    for version, src in [('base', baseline), ('current', root/'src')]:
        directory = out/name/version
        directory.mkdir(parents=True, exist_ok=True)
        (directory/'t.ins').write_text(text, encoding='latin-1')
        (directory/'t.hkl').write_text(hkl, encoding='latin-1')
        for ext in ('res', 'fcf', 'lst'):
            (directory/('t.'+ext)).unlink(missing_ok=True)
        run(src, directory)
    for ext in ('res', 'fcf'):
        a, b = [out/name/v/('t.'+ext) for v in ('base', 'current')]
        assert a.stat().st_size > 0 and a.read_bytes() == b.read_bytes(), (name, ext)
    pattern = re.compile(r'(?: Disagreeable restraints before cycle\s+\d+\n.*?\n\n\n)? Summary of restraints applied in cycle\s+\d+\n.*?\n\n\n', re.S)
    tables = [pattern.findall((out/name/v/'t.lst').read_text(encoding='latin-1')) for v in ('base', 'current')]
    assert tables[0] == tables[1], (name, 'tables')
    print(name, 'res/fcf and tables identical', flush=True)
