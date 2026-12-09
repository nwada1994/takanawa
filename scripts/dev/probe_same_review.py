"""SHELXL probes for SAME range and symmetry paths."""
from pathlib import Path
from takanawa.dev import shelxl

base = Path('out/same/other/duplicate')
text = (base/'t.ins').read_text()
hkl = (base/'t.hkl').read_text()
for name, command in [('reverse_end', 'SAME C3 < C1_$1 C2'),
                      ('forward_end', 'SAME C1 > C3_$1 C2')]:
    directory = Path('out/same/review')/name
    directory.mkdir(parents=True, exist_ok=True)
    current = text.replace('LATT 1', 'LATT 1\nEQIV $1 -x,-y,-z').replace('SAME C1 C1 C3', command)
    (directory/'t.ins').write_text(current)
    (directory/'t.hkl').write_text(hkl)
    result = shelxl.run(directory.resolve(), 't', flags=('-t1',), mem='2g', timeout=240)
    (directory/'stdout.txt').write_text(result.stdout+result.stderr)
    print(name, result.returncode, (directory/'t.lst').read_text(encoding='latin-1')[-2000:], flush=True)

# C4 and C5 are joined only through the inverted image of C7.
import re
name = 'symmetry_intermediate'
directory = Path('out/same/review')/name
directory.mkdir(parents=True, exist_ok=True)
current = text.replace('LATT 1', 'LATT 1\nEQIV $1 1-x,1-y,1-z')
current = current.replace('SAME C1 C1 C3', 'FREE C4 C5\nBIND C4 C7_$1\nBIND C5 C7_$1\nSAME C1 C2')
current = re.sub(r'(?m)^C7 1 [^\n]+\n [^\n]+', 'C7 1 0.3768 0.5333 0.625 11 0.04', current)
(directory/'t.ins').write_text(current)
(directory/'t.hkl').write_text(hkl)
result = shelxl.run(directory.resolve(), 't', flags=('-t1',), mem='2g', timeout=240)
(directory/'stdout.txt').write_text(result.stdout+result.stderr)
print(name, result.returncode, flush=True)
