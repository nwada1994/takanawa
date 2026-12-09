"""Observe SIMU threshold selection under MORE."""
from pathlib import Path
import probe_restraints_survey as survey
from takanawa.dev import shelxl

def main():
    base = survey.micro()
    hkl = survey.probe.hkl_text(base, d_min=1., seed=14)
    for more in (0, 1, 2, 3):
        for u in ('0.027950', '0.028000', '0.028050'):
            text = base.replace('0.028000 0.037000', u+' 0.037000')
            text = shelxl.edited(text, ls_cycles=0, add=[f'MORE {more}', 'SIMU .001 .001 2 C1 C2'])
            tag=f'more{more}-u{u}'
            survey.run_one(Path('out/restraint-table-2/simu-isor/threshold'),tag,text,hkl)
            output=(Path('out/restraint-table-2/simu-isor/threshold')/tag/'t.lst').read_text(encoding='latin-1')
            rows=[s for s in output.splitlines() if 'SIMU U11' in s]
            print(tag,rows,flush=True)

if __name__ == '__main__': main()
