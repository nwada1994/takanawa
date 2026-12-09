"""Check native and restraint-free output against 21832b1."""
import argparse
from pathlib import Path

from restraint_table_parity_runner import run

import probe_restraints_survey as survey
from takanawa.dev import shelxl

root = Path.cwd()
out = root / 'out/restraint-table/native-parity'
parser = argparse.ArgumentParser()
parser.add_argument('--base', type=Path, default=root / 'out/restraint-table/baseline/src')
baseline = parser.parse_args().base
base = survey.micro()
hkl = survey.probe.hkl_text(base, d_min=1.0, seed=14)
cases = {'none': [], 'native': ['MORE 3', 'DFIX 1.6 C1 C2',
         'DANG 3 .03 C1 C3', 'SADI .02 C1 C2 C2 C3 C3 C4']}
for name, instructions in cases.items():
    text = shelxl.edited(base, ls_cycles=1, add=instructions)
    for variant, src in [('base', baseline),
                         ('current', root / 'src')]:
        dest = out / name / variant
        dest.mkdir(parents=True, exist_ok=True)
        (dest / 't.ins').write_text(text, encoding='latin-1')
        (dest / 't.hkl').write_text(hkl, encoding='latin-1')
        for ext in ('lst', 'res', 'fcf'):
            (dest / ('t.' + ext)).unlink(missing_ok=True)
        run(src, dest)
    before, after = out / name / 'base', out / name / 'current'
    for ext in ('res', 'fcf'):
        assert (before / ('t.' + ext)).stat().st_size > 0
        assert (before / ('t.' + ext)).read_bytes() == (after / ('t.' + ext)).read_bytes()
    prefixes = (' wR2 =', ' GooF =', ' R1 =', ' Max. shift =')
    def numbers(path):
        return [line for line in path.read_text().splitlines() if line.startswith(prefixes)]
    left, right = numbers(before / 't.lst'), numbers(after / 't.lst')
    assert left and left == right
    print(name, 'res/fcf identical, numerical listing identical', flush=True)
