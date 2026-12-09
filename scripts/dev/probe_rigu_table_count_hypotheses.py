"""Test causes of a two-component RIGU pair in a COD structure."""
from pathlib import Path
import re
import probe_restraints_survey as survey
from takanawa.dev import shelxl

OUT = Path('out/restraint-table-2/rigu/count-hypotheses')
def main():
    source = Path('out/restraint-table-2/rigu/heldout/shelxl/1566848')
    base = (source/'t.ins').read_text()
    hkl = (source/'t.hkl').read_text()
    base = base.replace('RIGU .00102 .008 C1 C2', 'RIGU .004 .008 S1 O2')
    for name in ('original','reversed-pair','carbon','sigma','swap-u'):
        text = base
        if name == 'reversed-pair': text = text.replace('S1 O2\n', 'O2 S1\n')
        if name == 'carbon': text = re.sub(r'(?m)^S1\s+5\s+', 'S1 1 ', text)
        if name == 'sigma': text = text.replace('RIGU .004 .008', 'RIGU .001 .001')
        if name == 'swap-u':
            lines = text.splitlines()
            a = next(i for i,l in enumerate(lines) if l.startswith('S1 '))
            b = next(i for i,l in enumerate(lines) if l.startswith('O2 '))
            aa,bb = lines[a].split(), lines[b].split()
            aa[6:],bb[6:] = bb[6:],aa[6:]
            lines[a],lines[b] = ' '.join(aa),' '.join(bb)
            lines[a+1],lines[b+1] = lines[b+1],lines[a+1]
            text = '\n'.join(lines)+'\n'
        text = shelxl.edited(text, ls_cycles=0, add=['MORE 3'])
        survey.run_one(OUT/'shelxl',name,text,hkl)
        content = (OUT/'shelxl'/name/'t.lst').read_text(encoding='latin-1')
        print(name, [l.strip() for l in content.splitlines() if re.search(r'RIGU (zz|xz|yz) ',l)],flush=True)
if __name__ == '__main__': main()
