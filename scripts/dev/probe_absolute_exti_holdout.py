"""Evaluate only classical lines of the predeclared L-5 independent inputs.

Stop reading the SHELXL listing at its classical line, before Parsons results.
The old five datasets are re-evaluated without rerunning SHELXL. No result is
used for diagnostics, tuning, or selecting additional structures.
"""
from contextlib import redirect_stdout
import io
import json
from pathlib import Path
import re

from takanawa import job
from takanawa.dev import cifref, listing_check, shelxl
from takanawa.shelx import insfile

PATTERN = re.compile(r' Flack x =\s*([-\d.]+)\((\d+)\) by classical fit to all intensities')
ROOT = Path('out/absolute/reinvestigation/holdout')


def classical_line(path):
    with path.open(encoding='latin-1') as stream:
        for line in stream:
            if PATTERN.search(line):
                return line.rstrip('\r\n')
    return None


def compare_classical(ident, left, right):
    row = {'id': ident, 'shelxl': left, 'takanawa': right}
    if left and right:
        a, b = PATTERN.search(left), PATTERN.search(right)
        x0, x1 = float(a[1]), float(b[1])
        su0, su1 = int(a[2]), int(b[2])
        row.update(x_within=abs(x0-x1) < .05*su0*.001+.001,
                   su_within_one_digit=abs(su0-su1) <= 1,
                   identical=left == right)
    return row


def main():
    ROOT.mkdir(parents=True, exist_ok=True)
    for ident in ('1571068', '2022948', '2243787', '2243994', '1569406'):
        source = Path('out/absolute/holdout')/ident/'shelxl'/'x'
        dest = ROOT/ident/'x'
        dest.parent.mkdir(exist_ok=True)
        for suffix in ('.ins', '.hkl'):
            dest.with_suffix(suffix).write_bytes(source.with_suffix(suffix).read_bytes())
        # Do not expose other lines of either output to the report.
        with redirect_stdout(io.StringIO()):
            job.run(dest, threads=1, stream=io.StringIO())
        print(json.dumps(compare_classical(ident, classical_line(source.with_suffix('.lst')),
                                          classical_line(dest.with_suffix('.lst')))), flush=True)
    for ident in ('2241992', '2244173'):
        dep = cifref.read_deposit(Path('tests/data/cod/stage4')/(ident+'.cif'))
        ins = shelxl.edited(dep.res_text, drop={'ACTA'}, ls_cycles=10)
        ins = shelxl.with_disp(ins, dep.reference.dispersion)
        parsed = insfile.read(ins)
        assert {e.upper() for e in parsed.sfac} <= {e.upper() for e in parsed.disp}
        dest = ROOT/ident
        # The shared runner captures outputs internally. Only the classical line
        # is extracted here, and neither quotient nor warning results are used.
        listing_check.run_both(ins, dep.hkl_text, dest, 'x', mem='2g')
        row = compare_classical(ident, classical_line(dest/'shelxl/x.lst'),
                                 classical_line(dest/'takanawa/x.lst'))
        # Count completed cycles from the input/output, without printing warnings.
        for program in ('shelxl', 'takanawa'):
            res = dest/program/'x.res'
            row[program+'_nonempty_res'] = res.exists() and res.stat().st_size > 0
        print(json.dumps(row), flush=True)


if __name__ == '__main__':
    main()
