"""Does the RIGU zz omission follow the atomic-number or the mass difference?"""
from pathlib import Path
import re, sys
import probe_restraint_weight_rule as p
from takanawa.dev import shelxl
OUT = Path(sys.argv[1]) if len(sys.argv) > 1 else Path("out/rigu-components/dz")
EL = ['C', 'AU', 'HF', 'I', 'AG', 'MG', 'BE', 'AL', 'B', 'P', 'O', 'S', 'PT', 'LU', 'SI', 'CO', 'NI']
text, hkl = p.micro_inputs(p.SITES, {0:(.22,.24,.26,.04,.05,.06), 1:(.34,.16,.16,-.03,-.04,-.05)}, 20)
text = text.replace('SFAC C', 'SFAC ' + ' '.join(EL))
text = re.sub(r'(?m)^UNIT .*$', 'UNIT 12' + ' 2'*(len(EL)-1), text)
pairs = [('P','O'), ('S','O'), ('I','AG'), ('AU','HF'), ('PT','LU'), ('MG','BE'), ('AL','B'), ('SI','C'), ('CO','NI'), ('AG','C')]
for a, b in pairs:
    ins = re.sub(r'(?m)^C1\s+1\s+', 'C1 %d ' % (EL.index(a)+1), text)
    ins = re.sub(r'(?m)^C2\s+1\s+', 'C2 %d ' % (EL.index(b)+1), ins)
    ins = shelxl.edited(ins, ls_cycles=0, add=['MORE 3', 'BIND C1 C2', 'RIGU .004 .008 C1 C2'])
    row = p.survey.run_one(OUT, '%s-%s' % (a, b), ins, hkl)
    lst = (OUT/('%s-%s' % (a, b))/'t.lst').read_text(encoding='latin-1')
    comps = re.findall(r'RIGU (zz|xz|yz) C1 C2', lst)
    print('%s-%s' % (a, b), 'n_restraints', row['n_restraints'], 'components', sorted(set(comps)), flush=True)
