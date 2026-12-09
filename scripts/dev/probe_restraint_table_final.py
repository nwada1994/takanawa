"""Compare converged held-out SADI listing blocks using saved SHELXL runs."""
import io
import re
import shutil
from pathlib import Path

import probe_dfix_final as final
from takanawa import job
from restraint_table_completion import completed

SOURCE = Path(str(Path.home()) + '/claude/takanawa/out/sadi/final/shelxl')
OUT = Path('out/restraint-table/final')
NAMES = ('1569231', '1569852', '2022795', '2023085', '1569379', '1570100')
PATTERN = re.compile(r'(?: Disagreeable restraints before cycle\s+\d+\n.*?\n\n\n)?'
                     r' Summary of restraints applied in cycle\s+\d+\n.*?\n\n\n', re.S)

def final_block(text):
    marker = 'Final Structure Factor'
    if marker not in text:
        return None
    blocks = PATTERN.findall(text.split(marker, 1)[1])
    return blocks[0] if len(blocks) == 1 else None


def main():
    failures = []
    for name in NAMES:
        source = SOURCE / name
        saved = OUT / 'shelxl' / name
        saved.parent.mkdir(parents=True, exist_ok=True)
        if not saved.exists():
            shutil.copytree(source, saved)
        text = (saved / 't.ins').read_text(encoding='latin-1')
        hkl = (saved / 't.hkl').read_text(encoding='latin-1')
        result = final.run_case(OUT, name, text, hkl, reuse=True)
        assert result['converged'] and not result['failures']
        dest = OUT / 'takanawa' / name
        for ext in ('lst', 'res', 'fcf'):
            (dest / f't.{ext}').unlink(missing_ok=True)
        job.run(str(dest / 't'), threads=1, stream=io.StringIO())
        reference = completed(saved)
        actual = completed(dest, takanawa=True)
        first_s = PATTERN.findall(reference.split('Final Structure Factor', 1)[0])
        first_t = PATTERN.findall(actual.split('Final Structure Factor', 1)[0])
        first_ok = (bool(first_s and first_t) and
                    bool(re.search(r'in cycle\s+1\b', first_s[0])) and
                    bool(re.search(r'in cycle\s+1\b', first_t[0])) and
                    first_s[0] == first_t[0])
        if not first_ok:
            failures.append(name + ': cycle 1 missing or different')
        # Cycle numbers can differ after convergence; compare row content separately.
        def body(block):
            return re.sub(r'(before cycle|in cycle)\s+\d+', r'\1 N', block)
        for filename in ('final-shelxl.txt', 'final-takanawa.txt'):
            (dest / filename).unlink(missing_ok=True)
        left, right = final_block(reference), final_block(actual)
        if left is None or right is None:
            failures.append(name + ': final block missing or ambiguous')
            print(name, 'final MISSING', flush=True)
            continue
        left, right = body(left), body(right)
        if left != right:
            failures.append(name + ': final block differs')
        (dest / 'final-shelxl.txt').write_text(left)
        (dest / 'final-takanawa.txt').write_text(right)
        print(name, 'first', 'MATCH' if first_ok else 'DIFF', 'final', 'EXACT' if left == right else 'DIFF', flush=True)
    if failures:
        raise SystemExit('\n'.join(failures))


if __name__ == '__main__':
    main()
