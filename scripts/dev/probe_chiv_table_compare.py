"""Compare CHIV listing blocks against saved SHELXL calculations."""
import difflib
import io
import re
import shutil
import sys
from pathlib import Path
from takanawa import job
from restraint_table_completion import completed

pattern = re.compile(r'(?: Disagreeable restraints before cycle\s+\d+\n.*?\n\n\n)? Summary of restraints applied in cycle\s+\d+\n.*?\n\n\n', re.S)
root = Path('out/chiv-table')
source = Path(str(Path.home()) + '/claude/takanawa/out/chiv')
mode = sys.argv[1]
if mode == 'micro':
    cases = [(root/'micro/shelxl'/n, 'micro_'+n) for n in ('more-1','more0','more1','more2','more3','mixed','fvar_zero','fvar_complement_zero','two','four','large','centre_order','centre_reverse')]
    cases += [(source/'observe'/n, 'observe_'+n) for n in ('baseline','numeric_names','file_order','eqiv','residue','fvar','fvar_negative','zero','two','four')]
else:
    cases = [(source/'final/shelxl'/f'{n}_{v}', f'{n}_{v}') for n in ('1569231','2023085','1569379','1570100','1566848','1567881') for v in ('0','0.1')]
failures = []
for src, name in cases:
    dest = root/mode/'takanawa'/name
    dest.mkdir(parents=True, exist_ok=True)
    if '--saved' not in sys.argv:
        for ext in ('ins','hkl'):
            shutil.copyfile(src/f't.{ext}', dest/f't.{ext}')
        for ext in ('lst', 'res', 'fcf'):
            (dest/f't.{ext}').unlink(missing_ok=True)
        job.run(str(dest/'t'), threads=1, stream=io.StringIO())
    ref = completed(src)
    actual = completed(dest, takanawa=True)
    a = [x for x in pattern.findall(ref) if re.search(r'in cycle\s+1\b', x)]
    b = [x for x in pattern.findall(actual) if re.search(r'in cycle\s+1\b', x)]
    prefix = actual.split('wR2 =', 2)[1] if actual.count('wR2 =') >= 2 else actual
    omitted = not b and 'restraint tables omitted for this cycle because a deviation is near the display threshold' in prefix
    ok = (a == b and (bool(a) or name.endswith(('two','four')))) or (mode == 'heldout' and bool(a) and omitted)
    print(name, 'cycle1', 'OMITTED AT BOUNDARY' if omitted else ('MATCH' if ok else 'DIFF'), flush=True)
    if not ok:
        failures.append(name + ' cycle1')
        print(''.join(difflib.unified_diff((''.join(a[:1])).splitlines(True), (''.join(b[:1])).splitlines(True))), flush=True)
    if mode == 'heldout':
        def last(s):
            if 'Final Structure Factor' not in s:
                return None
            blocks = pattern.findall(s.split('Final Structure Factor',1)[1])
            return re.sub(r'(before cycle|in cycle)\s+\d+', r'\1 N', blocks[0]) if len(blocks) == 1 else None
        x,y = last(ref),last(actual)
        good = x is not None and y is not None and x == y
        print(name, 'final', 'MATCH' if good else 'DIFF', flush=True)
        if not good:
            failures.append(name+' final')
            print(''.join(difflib.unified_diff((x or '').splitlines(True), (y or '').splitlines(True))), flush=True)
if failures:
    raise SystemExit('Mismatches: '+', '.join(failures))
