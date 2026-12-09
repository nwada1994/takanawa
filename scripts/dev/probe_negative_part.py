"""Observe signed PART bond and riding behavior with synthetic inputs."""
from pathlib import Path
import sys
from takanawa.dev import shelxl
import probe_bond_table as probe
import probe_restraints_survey as survey

out = Path('out/negative-part/probes')
out.mkdir(parents=True, exist_ok=True)
base = probe.cases()
i4 = base['i4_positive']
cases = {
    'i4_neg12': i4.replace('PART 1\n', 'PART -1\n').replace('PART 2\n', 'PART -2\n'),
    'i4_neg21': i4.replace('PART 1\n', 'PART -2\n').replace('PART 2\n', 'PART -1\n'),
    'i4_neg1_pos1': i4.replace('PART 1\n', 'PART -1\n').replace('PART 2\n', 'PART 1\n'),
    'parts_negative': base['parts_negative'],
    'parts_mixed': base['parts'].replace('PART 2\n', 'PART -2\n'),
    'parts_same_abs': base['parts'].replace('PART 2\n', 'PART -1\n'),
}
hkl = survey.probe.hkl_text(survey.micro(), d_min=1., seed=14)
for name in sys.argv[1:] or cases:
    d = out / name
    d.mkdir(exist_ok=True)
    (d / 't.ins').write_text(cases[name])
    (d / 't.hkl').write_text(hkl)
    result = shelxl.run(d.resolve(), 't', flags=('-t1',), mem='2g', timeout=180)
    (d / 'stdout.txt').write_text(result.stdout + result.stderr)
    print(name, result.returncode, flush=True)
