"""Observe RIGU under five independently varied ADP tensors."""
from pathlib import Path
import re
import probe_restraint_weight_rule as p
from takanawa.dev import shelxl

cases = {
    'isotropic': ((.04, .04, .04, 0, 0, 0), (.08, .08, .08, 0, 0, 0)),
    'diagonal': ((.04, .08, .12, 0, 0, 0), (.08, .04, .06, 0, 0, 0)),
    'cross_y': ((.04, .08, .12, 0, 0, .02), (.08, .04, .06, 0, 0, 0)),
    'cross_z': ((.04, .08, .12, 0, .02, 0), (.08, .04, .06, 0, 0, 0)),
    'cross_yz': ((.04, .08, .12, .02, .02, .01), (.08, .04, .06, .01, 0, 0)),
}
out = Path('out/rigu/axes')
for name, (a, b) in cases.items():
    text, hkl = p.micro_inputs(p.SITES, {0: a, 1: b}, 1)
    ins = shelxl.edited(text, ls_cycles=0, add=['MORE 3', 'RIGU .004 .004 C1 C2'])
    p.survey.run_one(out, name, ins, hkl)
    lst = (out / name / 't.lst').read_text(encoding='latin-1')
    for line in lst.splitlines():
        if re.search(r'\bRIGU\s+(?:zz|xz|yz)\b', line):
            print(name, line.strip(), flush=True)
