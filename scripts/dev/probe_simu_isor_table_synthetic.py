"""Compare synthetic SIMU/ISOR tables with SHELXL."""
from pathlib import Path
import difflib
import io
import re
import probe_restraints_survey as survey
from takanawa import job
from takanawa.dev import shelxl
from restraint_table_completion import completed

OUT = Path('out/restraint-table-2/simu-isor/synthetic')
PAT = re.compile(r'(?: Disagreeable restraints before cycle\s+\d+\n.*?\n\n\n)? Summary of restraints applied in cycle\s+\d+\n.*?\n\n\n', re.S)


def main():
    failures = []
    cases = [('tri-both', '75 105 80', False, ['MORE 3', 'ISOR .005 .01 C1 C2', 'SIMU .004 .008 2 C1 C2']),
             ('tri-combined', '75 105 80', False, ['MORE 3', 'SUMP 3 .01 1 2 1 3', 'DFIX -2 .05 C1 C2', 'DFIX 2 .04 C3 C4', 'DANG 3 .03 C1 C3', 'SADI .02 C1 C2 C2 C3 C3 C4', 'FLAT .15 C1 C2 C3 C4', 'CHIV 1 .1 C3', 'ISOR .005 .01 C1 C2', 'SIMU .004 .008 2 C1 C2']),
             ('tri-simu', '75 105 80', False, ['MORE 3', 'SIMU .004 .008 2 C1 C2']),
             ('tri-isor', '75 105 80', False, ['MORE 3', 'ISOR .005 .01 C1 C2']),
             ('tri-mixed', '75 105 80', True, ['MORE 3', 'SIMU .004 .008 2 C1 C2']),
             ('mono-mixed', '90 110 90', True, ['SIMU .004 .008 2 C1 C2']),
             ('orth-default', '90 90 90', False, ['ISOR .005 .01 C1 C2', 'SIMU .004 .008 2 C1 C2'])]
    for name, angles, mixed, commands in cases:
        base = survey.micro().replace('90 90 90', angles, 1)
        if name == 'tri-combined':
            base = base.replace('FVAR .8', 'FVAR .8 .6 .3').replace('11 0.025000', '21 0.025000', 1).replace('11 0.028000', '31 0.028000', 1)
        if mixed:
            lines = base.splitlines(); i = next(i for i, s in enumerate(lines) if s.startswith('C2 1 '))
            lines[i] = ' '.join(lines[i].split()[:6] + ['.035031']); del lines[i+1]
            base = '\n'.join(lines)+'\n'
        # Fix the restrained U values so cycle 1 and the L.S. 1 final
        # evaluate the same tensor, independently of un-converged shifts.
        lines = base.splitlines()
        for idx, line in enumerate(lines):
            fields = line.split()
            if fields and fields[0] in ('C1', 'C2'):
                fields[6] = '%.6f' % (float(fields[6]) + 10)
                if line.endswith('='):
                    fields[7] = '%.6f' % (float(fields[7]) + 10)
                    next_fields = lines[idx+1].split()
                    lines[idx+1] = ' ' + ' '.join('%.6f' % (float(x)+10) for x in next_fields)
                lines[idx] = ' '.join(fields)
        base = '\n'.join(lines) + '\n'
        hkl = survey.probe.hkl_text(base, d_min=1., seed=14)
        for cycles in ((0,) if name == 'tri-combined' else (0, 1)):
            tag = f'{name}-{cycles}'
            text = shelxl.edited(base, ls_cycles=cycles, add=commands)
            survey.run_one(OUT/'shelxl', tag, text, hkl)
            td=OUT/'takanawa'/tag; td.mkdir(parents=True,exist_ok=True)
            (td/'t.ins').write_text(text); (td/'t.hkl').write_text(hkl)
            job.run(str(td/'t'), threads=1, stream=io.StringIO())
            a=completed(OUT/'shelxl'/tag); b=completed(td, takanawa=True)
            for phase in (('final',) if cycles == 0 else ('first', 'final')):
                left=a.split('Final Structure Factor',1)[phase == 'final']; right=b.split('Final Structure Factor',1)[phase == 'final']
                aa=PAT.findall(left); bb=PAT.findall(right)
                if phase == 'first':
                    aa=[x for x in aa if re.search(r'in cycle\s+1\b',x)]; bb=[x for x in bb if re.search(r'in cycle\s+1\b',x)]
                normalize=lambda x: re.sub(r'(before cycle|in cycle)\s+\d+',r'\1 N', x)
                aa=normalize(aa[0]) if aa else ''; bb=normalize(bb[0]) if bb else ''
                ok=bool(aa and bb and aa==bb)
                print(tag, phase, 'MATCH' if ok else 'DIFF', flush=True)
                if not ok:
                    failures.append(tag+' '+phase)
                    print(''.join(difflib.unified_diff(aa.splitlines(True),bb.splitlines(True))),flush=True)
    if failures: raise SystemExit(', '.join(failures))

if __name__ == '__main__': main()
