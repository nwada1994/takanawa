"""Compare multi-pair DELU tables in synthetic cells with SHELXL."""
from pathlib import Path
import difflib
import io
import re
import probe_restraints_survey as survey
from takanawa import job
from takanawa.dev import shelxl
from restraint_table_completion import completed

OUT = Path('out/restraint-order/delu-synthetic')
PAT = re.compile(r'(?: Disagreeable restraints before cycle\s+\d+\n.*?\n\n\n)? Summary of restraints applied in cycle\s+\d+\n.*?\n\n\n', re.S)

def block(text, phase):
    part = text.split('Final Structure Factor', 1)[phase == 'final']
    found = PAT.findall(part)
    if phase == 'first':
        found = [x for x in found if re.search(r'in cycle\s+1\b', x)]
    return re.sub(r'(before cycle|in cycle)\s+\d+', r'\1 N', found[0]) if found else ''

def main():
    failures = []
    for name, angles in [('orth', '90 90 90'), ('mono', '90 110 90'), ('tri', '76 106 81')]:
        base = survey.micro().replace('90 90 90', angles, 1)
        lines = base.splitlines()
        for idx, line in enumerate(lines):
            fields = line.split()
            if fields and re.fullmatch(r'C\d+', fields[0]) and line.endswith('='):
                atom = int(fields[0][1:])
                fields[6] = '%.6f' % (float(fields[6]) + 10 + atom*atom*.000013)
                fields[7] = '%.6f' % (float(fields[7]) + 10 + atom*atom*.000021)
                lines[idx+1] = ' ' + ' '.join('%.6f' % (float(x)+10+atom*atom*(k+3)*.000011)
                                                 for k, x in enumerate(lines[idx+1].split()))
                lines[idx] = ' '.join(fields)
        base = '\n'.join(lines) + '\n'
        hkl = survey.probe.hkl_text(base, d_min=1., seed=14)
        for cycles in (0, 1):
            tag = f'{name}-{cycles}'
            # In the triclinic case C4--C5 lies between the two programs'
            # automatic carbon-bond cutoffs; make the common graph explicit.
            commands = ['MORE 3', 'DELU .01 .02']
            if name == 'tri':
                commands.insert(0, 'BIND C4 C5')
            text = shelxl.edited(base, ls_cycles=cycles, add=commands)
            survey.run_one(OUT/'shelxl', tag, text, hkl)
            dest = OUT/'takanawa'/tag
            dest.mkdir(parents=True, exist_ok=True)
            (dest/'t.ins').write_text(text)
            (dest/'t.hkl').write_text(hkl)
            job.run(str(dest/'t'), threads=1, stream=io.StringIO())
            ref = completed(OUT/'shelxl'/tag)
            got = completed(dest, takanawa=True)
            for phase in (('final',) if cycles == 0 else ('first', 'final')):
                a, b = block(ref, phase), block(got, phase)
                ok = bool(a and b and a == b)
                print(tag, phase, 'MATCH' if ok else 'DIFF', flush=True)
                if not ok:
                    failures.append(tag + ' ' + phase)
                    print(''.join(difflib.unified_diff(a.splitlines(True), b.splitlines(True))), flush=True)
    if failures:
        raise SystemExit(', '.join(failures))

if __name__ == '__main__':
    main()
