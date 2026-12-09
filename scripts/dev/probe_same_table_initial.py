"""Compare SAME table output with validated saved SHELXL calculations.

This probe bypasses the existing SAME table guard only for its own process;
it does not alter the refinement or the product's supported input forms.
"""
import difflib
import io
import re
import shutil
from pathlib import Path

from takanawa import job
from restraint_table_completion import completed

SOURCE = Path(str(Path.home()) + '/claude/takanawa/out/same/final/shelxl')
OUT = Path('out/restraint-table-2/same')
PATTERN = re.compile(r'(?: Disagreeable restraints before cycle\s+\d+\n.*?\n\n\n)?'
                     r' Summary of restraints applied in cycle\s+\d+\n.*?\n\n\n', re.S)
original = job._RestraintTables.configure

def configure(self, ins):
    original(self, ins)
    if self.warned == {'because the tables do not list SAME yet'}:
        self.enabled = True

job._RestraintTables.configure = configure
failures = []
for name in ('1567881_100', '1566848_100'):
    source = SOURCE / name
    dest = OUT / name
    dest.mkdir(parents=True, exist_ok=True)
    for ext in ('ins', 'hkl'):
        shutil.copyfile(source / f't.{ext}', dest / f't.{ext}')
    job.run(str(dest / 't'), threads=1, stream=io.StringIO())
    left, right = completed(source), completed(dest, takanawa=True)
    def blocks(text):
        initial, final = text.split('Final Structure Factor', 1)
        return PATTERN.findall(initial)[:1], PATTERN.findall(final)
    a, b = blocks(left), blocks(right)
    for label, x, y in zip(('cycle 1', 'final'), a, b):
        x = [re.sub(r'(before cycle|in cycle)\s+\d+', r'\1 N', z) for z in x]
        y = [re.sub(r'(before cycle|in cycle)\s+\d+', r'\1 N', z) for z in y]
        ok = len(x) == len(y) == 1 and x == y
        print(name, label, 'MATCH' if ok else 'DIFF OR OMITTED', flush=True)
        if not ok:
            failures.append(name + ' ' + label)
            print(''.join(difflib.unified_diff(''.join(x).splitlines(True), ''.join(y).splitlines(True))), flush=True)
if failures:
    raise SystemExit('Mismatch or omission: ' + ', '.join(failures))
