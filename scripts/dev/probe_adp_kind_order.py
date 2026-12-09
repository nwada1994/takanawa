"""Compare restraint-kind order with one pair of each ADP kind."""
from pathlib import Path
import io
import probe_restraints_survey as survey
from takanawa import job
from takanawa.dev import shelxl
from restraint_table_completion import completed
from probe_simu_multi_table import block

out = Path('out/restraint-order/kind-order')
base = survey.micro()
lines = base.splitlines()
for i, line in enumerate(lines):
    f = line.split()
    if f and f[0] in ('C1', 'C2'):
        f[6] = '%.6f' % (float(f[6])+10)
        f[7] = '%.6f' % (float(f[7])+10)
        lines[i+1] = ' ' + ' '.join('%.6f' % (float(x)+10) for x in lines[i+1].split())
        if f[0] == 'C1':
            f[7] = '%.6f' % (float(f[7]) + .000027)
        if f[0] == 'C2':
            tail = lines[i+1].split()
            tail[3] = '%.6f' % (float(tail[3]) + .000013)
            lines[i+1] = ' ' + ' '.join(tail)
        lines[i] = ' '.join(f)
base = '\n'.join(lines)+'\n'
commands = ['MORE 3', 'DFIX 2 .04 C3 C4', 'DELU .01 .02 C1 C2',
            'SIMU .004 .008 2 C1 C2', 'ISOR .005 .01 C1 C2', 'RIGU .001 .009 C1 C2']
text = shelxl.edited(base, ls_cycles=0, add=commands)
hkl = survey.probe.hkl_text(base, d_min=1., seed=14)
survey.run_one(out/'shelxl', 'mixed', text, hkl)
dest=out/'takanawa'/'mixed'; dest.mkdir(parents=True, exist_ok=True)
(dest/'t.ins').write_text(text); (dest/'t.hkl').write_text(hkl)
job.run(str(dest/'t'), threads=1, stream=io.StringIO())
a=block(completed(out/'shelxl'/'mixed'), 'final'); b=block(completed(dest, takanawa=True), 'final')
print('MATCH' if a and a == b else 'DIFF or omitted')
if not a or a != b:
    raise SystemExit(1)
