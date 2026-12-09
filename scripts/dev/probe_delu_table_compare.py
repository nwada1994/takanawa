"""Compare DELU listing blocks with completed saved SHELXL runs."""
import difflib
import io
import re
import shutil
import sys
from pathlib import Path

from takanawa import job
from restraint_table_completion import completed

root = Path('out/delu-table')
saved = Path(str(Path.home()) + '/claude/takanawa/out/delu')
pattern = re.compile(r'(?: Disagreeable restraints before cycle\s+\d+\n.*?\n\n\n)? Summary of restraints applied in cycle\s+\d+\n.*?\n\n\n', re.S)
mode = sys.argv[1]
if mode == 'micro':
    cases = [(p, p.name) for p in sorted((root/'micro/shelxl').iterdir())
             if p.is_dir() and (p/'complete.json').exists()]
    cases += [(saved/'overlap-sigma'/n, 'saved-'+n) for n in ('small_first', 'small_second', 'zero_first', 'zero_second', 'square')]
else:
    cases = [(saved/'final/shelxl'/n, n) for n in ('1569379', '1566848', '2023085', '2023204', '1567881')]
    cases += [(saved/'selected-final/shelxl/1567881-selected', '1567881-selected')]
failures = []
for source, name in cases:
    dest = root/mode/'takanawa'/name
    dest.mkdir(parents=True, exist_ok=True)
    for ext in ('ins', 'hkl'):
        shutil.copyfile(source/f't.{ext}', dest/f't.{ext}')
    for ext in ('lst', 'res', 'fcf'):
        (dest/f't.{ext}').unlink(missing_ok=True)
    job.run(str(dest/'t'), threads=1, stream=io.StringIO())
    ref, actual = completed(source), completed(dest, takanawa=True)
    a = [x for x in pattern.findall(ref.split('Final Structure Factor', 1)[0]) if re.search(r'in cycle\s+1\b', x)]
    b = [x for x in pattern.findall(actual.split('Final Structure Factor', 1)[0]) if re.search(r'in cycle\s+1\b', x)]
    omitted = not b and 'restraint tables omitted for this cycle' in actual.split('wR2 =', 2)[1]
    ok = bool(a) and (a == b or omitted)
    print(name, 'cycle1', 'OMITTED' if omitted else 'MATCH' if ok else 'DIFF', flush=True)
    if not ok:
        failures.append(name+' cycle1')
        print(''.join(difflib.unified_diff(''.join(a).splitlines(True), ''.join(b).splitlines(True))))
    if mode == 'heldout':
        def final(text):
            if 'Final Structure Factor' not in text:
                return None
            blocks = pattern.findall(text.split('Final Structure Factor', 1)[1])
            return re.sub(r'(before cycle|in cycle)\s+\d+', r'\1 N', blocks[0]) if len(blocks) == 1 else None
        x, y = final(ref), final(actual)
        good = x is not None and x == y
        print(name, 'final', 'MATCH' if good else 'DIFF', flush=True)
        if not good:
            failures.append(name+' final')
            print(''.join(difflib.unified_diff((x or '').splitlines(True), (y or '').splitlines(True))))
if failures:
    raise SystemExit('Mismatches: '+', '.join(failures))
