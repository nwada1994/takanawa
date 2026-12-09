"""Observe RIGU listing with controlled synthetic inputs."""
from pathlib import Path
import probe_restraints_survey as survey
from takanawa.dev import shelxl

OUT = Path('out/restraint-table-2/rigu/survey')
def main():
    cases = [
        ('orth-pair', '90 90 90', ['MORE 3', 'RIGU .001 .009 C1 C2']),
        ('mono-pair', '90 110 90', ['MORE 3', 'RIGU .001 .009 C1 C2']),
        ('tri-pair', '75 105 80', ['MORE 3', 'RIGU .001 .009 C1 C2']),
        ('mono-chain', '90 110 90', ['MORE 3', 'RIGU .001 .009 C1 C2 C3']),
        ('tri-ring', '75 105 80', ['MORE 3', 'RIGU .001 .009 C1 C2 C3 C4']),
        ('default', '90 90 90', ['RIGU .001 .009 C1 C2']),
        ('mixed', '90 90 90', ['MORE 3', 'DFIX 2 .04 C3 C4', 'SIMU .004 .008 2 C1 C2', 'ISOR .005 .01 C1 C2', 'RIGU .001 .009 C1 C2']),
    ]
    for name, angles, commands in cases:
        base = survey.micro().replace('90 90 90', angles, 1)
        lines = base.splitlines()
        for idx, line in enumerate(lines):
            fields = line.split()
            if fields and fields[0] in ('C1', 'C2') and name in ('orth-pair', 'mono-pair', 'tri-pair', 'default', 'mixed'):
                fields[6] = '%.6f' % (float(fields[6]) + 10)
                fields[7] = '%.6f' % (float(fields[7]) + 10)
                lines[idx+1] = ' ' + ' '.join('%.6f' % (float(x)+10) for x in lines[idx+1].split())
                lines[idx] = ' '.join(fields)
        base = '\n'.join(lines) + '\n'
        hkl = survey.probe.hkl_text(base, d_min=1., seed=14)
        for cycles in (0, 1):
            text = shelxl.edited(base, ls_cycles=cycles, add=commands)
            survey.run_one(OUT/'shelxl', f'{name}-{cycles}', text, hkl)
            print(name, cycles, 'done', flush=True)
if __name__ == '__main__': main()
