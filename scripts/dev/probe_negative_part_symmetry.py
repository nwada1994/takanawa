"""Test symmetry contacts of negative PART with a PART 0 atom."""
from pathlib import Path
from takanawa.dev import shelxl
import probe_bond_table as p
import probe_restraints_survey as survey

out = Path('out/negative-part/symmetry')
base = p.cases()['sym_translation']
hkl = survey.probe.hkl_text(survey.micro(), d_min=1., seed=14)
for label, part in [('negative', -1), ('ordinary', 0), ('positive', 1)]:
    text = base.replace('C1 1', f'PART {part}\nC1 1', 1).replace('C2 1', 'PART 0\nC2 1', 1)
    d = out / label
    d.mkdir(parents=True, exist_ok=True)
    (d / 't.ins').write_text(text)
    (d / 't.hkl').write_text(hkl)
    result = shelxl.run(d.resolve(), 't', flags=('-t1',), mem='2g', timeout=180)
    (d / 'stdout.txt').write_text(result.stdout + result.stderr)
    print(label, result.returncode, flush=True)
