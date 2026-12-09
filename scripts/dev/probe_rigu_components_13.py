"""The RIGU zz omission for 1,3 pairs."""
from pathlib import Path
import re, sys
import probe_restraint_weight_rule as p
from takanawa.dev import shelxl
OUT = Path(sys.argv[1]) if len(sys.argv) > 1 else Path("out/rigu-components/one-three")
EL = ['C', 'S', 'O', 'P']
text, hkl = p.micro_inputs(p.SITES, {0:(.22,.24,.26,.04,.05,.06), 1:(.34,.16,.16,-.03,-.04,-.05)}, 20)
text = text.replace('SFAC C', 'SFAC ' + ' '.join(EL))
text = re.sub(r'(?m)^UNIT .*$', 'UNIT 12 2 2 2', text)
for name, a, c in [('S-C-O', 'S', 'O'), ('P-C-O', 'P', 'O'), ('C-C-C', 'C', 'C')]:
    ins = re.sub(r'(?m)^C1\s+1\s+', 'C1 %d ' % (EL.index(a)+1), text)
    ins = re.sub(r'(?m)^C3\s+1\s+', 'C3 %d ' % (EL.index(c)+1), ins)
    ins = shelxl.edited(ins, ls_cycles=0, add=['MORE 3', 'RIGU .004 .008 C1 C2 C3'])
    row = p.survey.run_one(OUT, name, ins, hkl)
    lst = (OUT/name/'t.lst').read_text(encoding='latin-1')
    comps = re.findall(r'RIGU (zz|xz|yz) (C\d) (C\d)', lst)
    by = {}
    for comp, x, y in comps:
        by.setdefault(tuple(sorted((x, y))), set()).add(comp)
    print(name, 'n_restraints', row['n_restraints'], {k: sorted(v) for k, v in by.items()}, flush=True)
