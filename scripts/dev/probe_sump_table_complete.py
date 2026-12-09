"""SUMP listing comparisons using independently determined split occupancies."""
from pathlib import Path
import difflib
import io
import re
import shutil
import probe_dfix_weights as p
import probe_restraints_survey as survey
from takanawa import job
from takanawa.dev import shelxl
from restraint_table_completion import completed

OUT = Path('out/restraint-table-2/sump/complete')
PATTERN = re.compile(r'(?: Disagreeable restraints before cycle\s+\d+\n.*?\n\n\n)? Summary of restraints applied in cycle\s+\d+\n.*?\n\n\n', re.S)

def micro(fvar='.8 .6 .3'):
    text = p.micro().replace('FVAR .8', 'FVAR ' + fvar)
    return text.replace('11 0.025000', '21 0.025000', 1).replace('11 0.028000', '31 0.028000', 1)

CASES = {
    'one': (0, ['MORE 3', 'SUMP 1 .01 1 2 1 3']),
    'two': (0, ['MORE 3', 'SUMP 1 .01 1 2 1 3', 'SUMP .8 .02 1 2 1 3']),
    'negative': (0, ['MORE 3', 'SUMP -.2 .05 -2 2 1 3']),
    'effective': (0, ['MORE 3', 'SUMP 3 .01 1 2 1 3']),
    'below': (0, ['SUMP .929 .01 1 2 1 3']),
    'above': (0, ['SUMP .931 .01 1 2 1 3']),
    'cycle': (1, ['DAMP 1000000 1000000', 'SUMP 1 .05 1 2 1 3']),
    'mixed': (0, ['MORE 3', 'SUMP 1 .01 1 2 1 3', 'DFIX -2 .05 C1 C2', 'DFIX 2 .04 C3 C4', 'DANG 3 .03 C1 C3', 'SADI .02 C1 C2 C2 C3 C3 C4', 'CHIV 1 .1 C3', 'FLAT .15 C1 C2 C3 C4']),
}

def main():
    base = micro()
    hkl = p.data(base, dmin=1.1, seed=144)
    failures = []
    for name, (cycles, lines) in CASES.items():
        text = shelxl.edited(base, ls_cycles=cycles, add=lines)
        if name == 'cycle':
            text = text.replace('FVAR .8 .6 .3', 'FVAR 1.12 .6 .3')
        survey.run_one(OUT/'shelxl', name, text, hkl, reuse=True)
        src, dest = OUT/'shelxl'/name, OUT/'takanawa'/name
        dest.mkdir(parents=True, exist_ok=True)
        for ext in ('ins','hkl'):
            shutil.copyfile(src/f't.{ext}', dest/f't.{ext}')
        job.run(str(dest/'t'), threads=1, stream=io.StringIO())
        a, b = PATTERN.findall(completed(src)), PATTERN.findall(completed(dest, takanawa=True))
        if a != b or not a:
            failures.append(name)
            print(name, 'DIFF', flush=True)
            print(''.join(difflib.unified_diff(''.join(a).splitlines(True), ''.join(b).splitlines(True))), flush=True)
        else:
            print(name, 'MATCH', len(a), flush=True)
    if failures:
        raise SystemExit('mismatches: ' + ', '.join(failures))

if __name__ == '__main__':
    main()
