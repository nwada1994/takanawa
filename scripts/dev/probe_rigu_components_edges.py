"""Observe explicit SFAC labels in SHELXL and takanawa's policy."""
from pathlib import Path
import re

import probe_restraint_weight_rule as p
from takanawa import job
from takanawa.dev import shelxl

out = Path('out/rigu-components/edges')
text, hkl = p.micro_inputs(p.SITES, None, 20)
for label in ('Fe2+', 'Xx'):
    ins = text.replace('SFAC C', 'SFAC C N\nSFAC ' + label + ' 24 0 0 0 0 0 0 0 0 0 0 0 1.2 56')
    ins = re.sub(r'(?m)^UNIT .*$', 'UNIT 8 2 2', ins)
    ins = re.sub(r'(?m)^C1\s+1\s+', 'C1 3 ', ins)
    ins = re.sub(r'(?m)^C2\s+1\s+', 'C2 2 ', ins)
    ins = shelxl.edited(ins, ls_cycles=0, add=['MORE 3', 'BIND C1 C2', 'RIGU .004 .008 C1 C2'])
    summary = p.survey.run_one(out / 'shelxl', label, ins, hkl, reuse=False)
    dest = out / 'takanawa' / label
    dest.mkdir(parents=True, exist_ok=True)
    (dest / 't.ins').write_text(ins, encoding='latin1')
    (dest / 't.hkl').write_text(hkl, encoding='latin1')
    try:
        job.refine_files(dest / 't.ins', strict=True)
    except Exception as exc:
        print(label, 'shelxl', summary, 'takanawa', type(exc).__name__, str(exc), flush=True)
    else:
        raise RuntimeError('Explicit SFAC unexpectedly accepted: ' + label)

for label in ('D', 'T'):
    ins = text.replace('SFAC C', 'SFAC C ' + label)
    ins = re.sub(r'(?m)^UNIT .*$', 'UNIT 10 2', ins)
    ins = re.sub(r'(?m)^C1\s+1\s+', 'C1 2 ', ins)
    ins = shelxl.edited(ins, ls_cycles=0, add=['MORE 3', 'BIND C1 C2', 'RIGU .004 .008 C1 C2'])
    if label == 'T':
        p.survey.EXPECTED_INPUT_ERRORS[label] = ('UNKNOWN ELEMENT',)
    try:
        summary = p.survey.run_one(out / 'shelxl', label, ins, hkl, reuse=False)
    finally:
        if label == 'T':
            del p.survey.EXPECTED_INPUT_ERRORS[label]
    dest = out / 'takanawa' / label
    dest.mkdir(parents=True, exist_ok=True)
    (dest / 't.ins').write_text(ins, encoding='latin1')
    (dest / 't.hkl').write_text(hkl, encoding='latin1')
    try:
        tk = job.refine_files(dest / 't.ins', strict=True)
        observed = str(tk.refinement.n_restraints)
    except Exception as exc:
        observed = type(exc).__name__ + ': ' + str(exc)
    print(label, 'shelxl restraints', summary['n_restraints'], 'takanawa', observed, flush=True)
