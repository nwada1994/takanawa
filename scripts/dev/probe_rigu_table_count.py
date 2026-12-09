"""Investigate an observed RIGU count difference on a COD pair."""
from pathlib import Path
from takanawa.dev import shelxl
import probe_restraints_survey as survey

OUT = Path('out/restraint-table-2/rigu/count')
def main():
    source = Path('out/restraint-table-2/rigu/heldout/shelxl/1566848')
    text = (source/'t.ins').read_text().replace('RIGU .00102 .008 C1 C2', 'RIGU .004 .008 S1 O2')
    text = shelxl.edited(text, ls_cycles=0, add=['MORE 3'])
    survey.run_one(OUT/'shelxl','case', text, (source/'t.hkl').read_text())
    for line in (OUT/'shelxl/case/t.lst').read_text(encoding='latin-1').splitlines():
        if 'RIGU ' in line or line.startswith(('       Number',' rms sigma',' rms deviation')):
            print(line)
if __name__ == '__main__': main()
