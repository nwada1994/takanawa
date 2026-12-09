"""Compare converged held-out split COD SUMP runs and their listing blocks."""
from pathlib import Path
import difflib
import io
import re
import shutil
import probe_dfix_final as final
from takanawa import job
from takanawa.dev import compare
from restraint_table_completion import completed
from probe_sump_table_complete import OUT, PATTERN

SOURCE = Path(str(Path.home()) + '/claude/takanawa/out/sump/match/conv/split/shelxl')
NAMES = ('1566848_s.001', '1572657_s.001', '2022833_s.001', '2022851_s.001', '2023294_s.001')

def body(block):
    return re.sub(r'(before cycle|in cycle)\s+\d+', r'\1 N', block)

def main():
    original = compare._parameters
    import probe_sump_checks
    compare._parameters = original
    failures = []
    try:
        compare._parameters = probe_sump_checks.checked_parameters
        for name in NAMES:
            src = SOURCE/name
            text = (src/'t.ins').read_text(encoding='latin-1')
            hkl = (src/'t.hkl').read_text(encoding='latin-1')
            dest = OUT/'heldout'/name
            result = final.run_case(dest, name, text, hkl)
            if not result['converged'] or result['failures'] or not result['rows'] or result['n_restraints'] != result['shelxl']['n_restraints']:
                failures.append(name + ' convergence')
            left, right = dest/'shelxl'/name, dest/'takanawa'/name
            # final.run_case performs a comparison, which does not produce takanawa's native listing.
            job.run(str(right/'t'), threads=1, stream=io.StringIO())
            a, b = completed(left), completed(right, takanawa=True)
            af, bf = PATTERN.findall(a.split('Final Structure Factor', 1)[0]), PATTERN.findall(b.split('Final Structure Factor', 1)[0])
            az, bz = PATTERN.findall(a.split('Final Structure Factor', 1)[1]), PATTERN.findall(b.split('Final Structure Factor', 1)[1])
            first = bool(af and bf and af[0] == bf[0] and re.search(r'in cycle\s+1\b', af[0]))
            last = len(az) == len(bz) == 1 and body(az[0]) == body(bz[0])
            print(name, 'converged', result['converged'], 'failures', len(result['failures']), 'compared', len(result['rows']), 'first', first, 'final', last, flush=True)
            for label, x, y, ok in [('first', af, bf, first), ('final', az, bz, last)]:
                if not ok:
                    failures.append(name+' '+label)
                    print(''.join(difflib.unified_diff(body(''.join(x[:1])).splitlines(True), body(''.join(y[:1])).splitlines(True))), flush=True)
    finally:
        compare._parameters = original
    if failures:
        raise SystemExit('mismatches: ' + ', '.join(failures))

if __name__ == '__main__':
    main()
