"""Observe line wrapping with many long atom labels in a synthetic structure."""
from pathlib import Path
import io
import math
from takanawa import job
from takanawa.dev import shelxl

text = ('TITL width\nCELL .71073 14 15 16 90 90 90\nZERR 2 .001 .001 .001 0 0 0\n'
        'LATT 1\nSFAC C\nDISP C 0 0 0\nUNIT 22\nL.S. 0\nWGHT .03 .5\nBOND\nFVAR .8\n'
        'RESI 1234\nCENT 1 .4 .4 .4 11 .03\n')
for i in range(10):
    t = 2*math.pi*i/10
    text += ('C%03d 1 %.8f %.8f %.8f 11 .03\n' %
             (i, .4+.10*math.cos(t), .4+.10*math.sin(t), .4+.005*(i%2)))
text += 'HKLF 4\nEND\n'
hkl = Path('out/bond-listing/basic/t.hkl').read_text()
for program in ('shelxl', 'takanawa'):
    root = Path('out/bond-listing/width') / program
    root.mkdir(parents=True, exist_ok=True)
    (root/'t.ins').write_text(text)
    (root/'t.hkl').write_text(hkl)
    if program == 'shelxl':
        proc = shelxl.run(root.resolve(), 't', flags=('-t1',), mem='2g', timeout=120)
        print(program, proc.returncode, proc.stdout[-400:])
    else:
        stream = io.StringIO()
        rc = job.run(root/'t', threads=1, stream=stream)
        print(program, rc, stream.getvalue()[-400:])
