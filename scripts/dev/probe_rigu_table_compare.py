"""Compare completed RIGU survey listings, counting omissions separately."""
from pathlib import Path
import difflib
import io
import re
import shutil
from takanawa import job
from restraint_table_completion import completed

ROOT = Path('out/restraint-table-2/rigu')
PAT = re.compile(r'(?: Disagreeable restraints before cycle\s+\d+\n.*?\n\n\n)? Summary of restraints applied in cycle\s+\d+\n.*?\n\n\n', re.S)
def main():
    failures = []
    for name in ('orth-pair-0', 'orth-pair-1', 'default-0', 'default-1', 'mono-pair-0', 'mono-pair-1', 'tri-pair-0', 'tri-pair-1'):
        src = ROOT/'survey/shelxl'/name
        dest = ROOT/'survey/takanawa'/name
        dest.mkdir(parents=True, exist_ok=True)
        for ext in ('ins','hkl'):
            shutil.copyfile(src/f't.{ext}', dest/f't.{ext}')
        job.run(str(dest/'t'), threads=1, stream=io.StringIO())
        a, b = completed(src), completed(dest, takanawa=True)
        for phase in (('final',) if name.endswith('-0') else ('first','final')):
            x = a.split('Final Structure Factor',1)[phase == 'final']
            y = b.split('Final Structure Factor',1)[phase == 'final']
            aa, bb = PAT.findall(x), PAT.findall(y)
            if phase == 'first':
                aa = [s for s in aa if re.search(r'in cycle\s+1\b',s)]
                bb = [s for s in bb if re.search(r'in cycle\s+1\b',s)]
            norm = lambda s: re.sub(r'(before cycle|in cycle)\s+\d+',r'\1 N',s)
            aa = norm(aa[0]) if aa else ''
            bb = norm(bb[0]) if bb else ''
            ok = bool(aa and bb and aa == bb)
            print(name, phase, 'MATCH' if ok else 'DIFF', flush=True)
            if not ok:
                print(''.join(difflib.unified_diff(aa.splitlines(True),bb.splitlines(True))), flush=True)
                failures.append(name+' '+phase)
    if failures: raise SystemExit(', '.join(failures))
if __name__ == '__main__': main()
