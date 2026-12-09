"""Compare saved FLAT SHELXL listing blocks with this source tree."""
import difflib
import io
import re
import shutil
import sys
from pathlib import Path
from takanawa import job
from restraint_table_completion import completed

root = Path('out/flat-table')
source = Path(str(Path.home()) + '/claude/takanawa/out/flat')
pattern = re.compile(r'(?: Disagreeable restraints before cycle\s+\d+\n.*?\n\n\n)? Summary of restraints applied in cycle\s+\d+\n.*?\n\n\n', re.S)
mode = sys.argv[1]
if mode == 'micro':
    cases = [(root/'micro/shelxl'/n, n) for n in ('more-1','more0','more1','more2','more3','first','second','third','negative','mixed','default_second_one','default_second_two','default_first_two','n7','large')]
    cases += [(source/'observe'/n, 'saved_'+n) for n in ('n4','n5','n6','n8','shuffled','duplicate','residue','all_res','range','eqiv','threshold2','threshold3','threshold4')]
else:
    cases = [(source/'final/shelxl'/n, n) for n in ('1566848','1567881','1570100','1569379','2023204','2023294')]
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
    prefix = actual.split('wR2 =', 2)[1]
    omitted = not b and ('restraint tables omitted for this cycle because a deviation is near the display threshold' in prefix or 'restraint tables omitted for this cycle because the FLAT summary rounding is unverified' in prefix or 'restraint tables omitted for this cycle because large FLAT volume rounding is unverified' in prefix)
    ok = bool(a) and (a == b or omitted)
    print(name, 'cycle1', 'OMITTED' if omitted else ('MATCH' if ok else 'DIFF'), flush=True)
    if not ok:
        failures.append(name+' cycle1')
        print(''.join(difflib.unified_diff(''.join(a).splitlines(True), ''.join(b).splitlines(True))))
    if mode == 'heldout':
        def final(s):
            if 'Final Structure Factor' not in s: return None
            blocks = pattern.findall(s.split('Final Structure Factor',1)[1])
            return re.sub(r'(before cycle|in cycle)\s+\d+', r'\1 N', blocks[0]) if len(blocks) == 1 else None
        x, y = final(ref), final(actual)
        good = x is not None and x == y
        print(name, 'final', 'MATCH' if good else 'DIFF', flush=True)
        if not good:
            failures.append(name+' final')
            print(''.join(difflib.unified_diff((x or '').splitlines(True), (y or '').splitlines(True))))
if failures: raise SystemExit('Mismatches: '+', '.join(failures))
