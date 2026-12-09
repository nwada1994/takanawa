"""Single UNIT-corrected check of SADI expansion across two PARTs."""
from pathlib import Path
import json
import probe_dfix_weights as p

text = p.micro().replace('UNIT 12', 'UNIT 16')
text = text.replace('C1 1', 'PART 1\nC1 1').replace(
    'C3 1', 'PART 2\nC1 1 .21 .27 .31 11 .03\nC2 1 .32 .37 .42 11 .04\nPART 0\nC3 1')
hkl = p.data(text)
text = p.shelxl.edited(text, ls_cycles=1,
    add=['MORE 3', 'DAMP .7 0.000000001', 'SADI .02 C1 C2 C3 C4'])
out = Path('out/sadi/part_checked')
summary = p.survey.run_one(out, 'parts', text, hkl, True)
lst = (out/'parts'/'t.lst').read_text(encoding='latin-1')
section = lst.split('Sigma and equivalent (non)bonds for SAME, SADI and NCSY', 1)[1].split('\n\n', 1)[0].strip()
warnings = [line.strip() for line in lst.splitlines() if 'warn' in line.lower() or 'unit' in line.lower()]
print(json.dumps(dict(summary=summary, group=section, warnings=warnings), indent=2), flush=True)
