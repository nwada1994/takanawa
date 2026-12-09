"""Check product output against 21832b1 for two legacy-restraint deposits."""
import argparse
from pathlib import Path

from restraint_table_parity_runner import run

from takanawa.dev import cifref, shelxl

ROOT = Path.cwd()
OUT = ROOT / 'out/restraint-table/parity'
parser = argparse.ArgumentParser()
parser.add_argument('--base', type=Path, default=ROOT / 'out/restraint-table/baseline/src')
BASE = parser.parse_args().base
for name in ('2333601', '2506278'):
    deposit = cifref.read_deposit(ROOT / 'tests/data' / (name + '.cif'))
    # SAME and FLAT are refused by both versions; retain supported legacy restraints.
    text = shelxl.with_disp(shelxl.edited(deposit.res_text, drop={'ACTA', 'SAME', 'FLAT'},
                                         ls_cycles=1), deposit.reference.dispersion)
    for variant, src in [('base', BASE), ('current', ROOT / 'src')]:
        dest = OUT / name / variant
        dest.mkdir(parents=True, exist_ok=True)
        (dest / 't.ins').write_text(text, encoding='latin-1')
        (dest / 't.hkl').write_text(deposit.hkl_text, encoding='latin-1')
        for ext in ('lst', 'res', 'fcf'):
            (dest / ('t.' + ext)).unlink(missing_ok=True)
        run(src, dest)
    base, current = OUT / name / 'base', OUT / name / 'current'
    for ext in ('res', 'fcf'):
        assert (base / ('t.' + ext)).stat().st_size > 0
        assert (base / ('t.' + ext)).read_bytes() == (current / ('t.' + ext)).read_bytes(), (name, ext)
    listing = (current / 't.lst').read_text(encoding='latin-1')
    output = (current / 'stdout.txt').read_text()
    assert listing.count('restraint tables omitted') == output.count('restraint tables omitted') == 1
    assert 'Disagreeable restraints' not in listing and 'Summary of restraints applied' not in listing
    print(name, 'res/fcf identical, warning once, tables absent', flush=True)
