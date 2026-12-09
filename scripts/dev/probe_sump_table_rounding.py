"""Compare a half-unit rounding boundary from a shared held-out model."""
import difflib
import io
import re
from pathlib import Path
import probe_restraints_survey as survey
from takanawa import job
from takanawa.dev import shelxl
from probe_sump_table_complete import OUT, PATTERN
from restraint_table_completion import completed

old = OUT/'heldout/2022851_s.001/shelxl/2022851_s.001'
base = shelxl.edited((old/'t.res').read_text(encoding='latin-1'), ls_cycles=0)
hkl = (old/'t.hkl').read_text(encoding='latin-1')
root = OUT/'rounding'
# Five neighboring or mirrored half-unit cases, all with identical inputs on both sides.
cases = [('below', '.58144', '1'), ('tie', '.58145', '1'), ('above', '.58146', '1'),
         ('negative_tie', '.58145', '0'), ('negative_below', '.58144', '0')]
for name, fv2, target in cases:
    text = re.sub(r'^FVAR\s+\S+\s+\S+\s+\S+', 'FVAR 1.09477 '+fv2+' .41700', base, flags=re.M)
    text = re.sub(r'^SUMP\s+\S+', 'SUMP '+target, text, flags=re.M)
    survey.run_one(root/'shelxl', name, text, hkl, reuse=True)
    dest = root/'takanawa'/name
    dest.mkdir(parents=True, exist_ok=True)
    (dest/'t.ins').write_text(text, encoding='latin-1')
    (dest/'t.hkl').write_text(hkl, encoding='latin-1')
    job.run(str(dest/'t'), threads=1, stream=io.StringIO())
    a = PATTERN.findall(completed(root/'shelxl'/name))
    b = PATTERN.findall(completed(dest, takanawa=True))
    print(name, 'MATCH' if a and a == b else 'DIFF', flush=True)
    if a != b:
        print(''.join(difflib.unified_diff(''.join(a).splitlines(True), ''.join(b).splitlines(True))), flush=True)
