"""Compare XNPD-free outputs against the branch point, using isolated source trees."""
import re
from pathlib import Path

import probe
import npd_scenarios as npd
from restraint_table_parity_runner import run

root = Path.cwd()
baseline = root / 'out/xnpd/main-source/src'
out = root / 'out/xnpd/parity'
inputs = [
    ('npd', probe.npd_ins_text(), probe.npd_hkl_text()),
    ('axis', probe.npd_axis_ins_text(), probe.npd_axis_hkl_text()),
    ('iso', probe.npd_iso_ins_text(), probe.npd_iso_hkl_text()),
]
for cif in ('2023085', '2244157'):
    ins, hkl = npd.base(cif, ls_cycles=1)
    inputs.append((cif, ins, hkl))

pattern = re.compile(r'(?: Disagreeable restraints before cycle\s+\d+\n.*?\n\n\n)?'
                     r' Summary of restraints applied in cycle\s+\d+\n.*?\n\n\n', re.S)
for name, ins, hkl in inputs:
    for version, src in [('main', baseline), ('xnpd', root / 'src')]:
        directory = out / name / version
        directory.mkdir(parents=True, exist_ok=True)
        (directory / 't.ins').write_text(ins, encoding='latin-1')
        (directory / 't.hkl').write_text(hkl, encoding='latin-1')
        for ext in ('res', 'fcf', 'lst'):
            (directory / ('t.' + ext)).unlink(missing_ok=True)
        run(src, directory)
    a, b = out / name / 'main', out / name / 'xnpd'
    for ext in ('res', 'fcf'):
        assert (a / ('t.' + ext)).stat().st_size > 0, (name, ext)
        assert (a / ('t.' + ext)).read_bytes() == (b / ('t.' + ext)).read_bytes(), (name, ext)
    blocks = [pattern.findall((d / 't.lst').read_text(encoding='latin-1')) for d in (a, b)]
    assert blocks[0] == blocks[1], (name, 'tables')
    print(name, 'res/fcf and restraint tables identical', flush=True)
