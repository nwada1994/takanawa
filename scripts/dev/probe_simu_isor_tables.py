"""Observe SIMU/ISOR listing rows in synthetic structures."""
from pathlib import Path
import probe_restraints_survey as survey
from takanawa.dev import shelxl

OUT = Path('out/restraint-table-2/simu-isor/observe')
CASES = {
    'pair': ['SIMU .004 .008 2 C1 C2'],
    'isor': ['ISOR .005 .01 C1 C2'],
    'both': ['ISOR .005 .01 C1 C2', 'SIMU .004 .008 2 C1 C2'],
    'all': ['SIMU .004 .008 2', 'ISOR .005 .01'],
    'cut': ['SIMU .004 .008 1.449 C1 C2'],
    'isor-reverse-sigma': ['ISOR .1 .01 C1 C2 C3 C4 C5 C6'],
    'isor-reverse-order': ['ISOR .01 .02 C6 C5 C4 C3 C2 C1'],
    'reverse': ['SIMU .004 .008 2 C3 C2 C1'],
}

def main():
    for angles in ('90 90 90', '90 110 90', '75 105 80'):
        base = survey.micro().replace('90 90 90', angles, 1)
        hkl = survey.probe.hkl_text(base, d_min=1.0, seed=14)
        for name, commands in CASES.items():
            text = shelxl.edited(base, ls_cycles=0, add=['MORE 3', *commands])
            survey.run_one(OUT, angles.replace(' ', '-') + '-' + name, text, hkl)
            print(angles, name, flush=True)

if __name__ == '__main__':
    main()
