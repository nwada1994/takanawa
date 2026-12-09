"""Additional tuning cases for symmetry, coincident sites and printed precision."""
from pathlib import Path
import io
import random
import sys
from takanawa import job
from takanawa.dev import shelxl

sys.path.insert(0, str(Path('scripts/dev').resolve()))
import probe_bond_table as source

hkl = source.survey.probe.hkl_text(source.survey.micro(), d_min=1., seed=14)
base = shelxl.edited(source.cases()['base'], drop={'DELU', 'SIMU'})
translated = shelxl.edited(source.cases()['sym_translation'], drop={'DELU', 'SIMU'},
                           add=['EQIV $5 -X,-Y,-Z'])
coincident = (base.replace('C1 1', 'PART 1\nC1 1').replace('C2 1', 'PART 0\nC2 1')
              .replace('C6 1 0.428571429 0.333333333 0.312500000',
                       'PART 2\nC6 1 0.142857143 0.133333333 0.125000000'))
boundary = base.replace('0.142857143 0.133333333 0.125000000', '.1 .1 .1')
boundary = boundary.replace('0.246428571 0.133333333 0.125000000', '.245 .1 .1')
lines = hkl.splitlines()
reflections = [s for s in lines if len(s) > 12 and s[:12].strip() != '0   0   0']
subset = random.Random(72).sample(reflections[:-1], 100)
subset.append('   0   0   0    0.00    0.00   0')
cases = {'eqiv_unused': (translated, hkl), 'coincident_parts': (coincident, hkl),
         'radius_boundary': (boundary, hkl),
         'large_su': (base.replace('L.S. 0', 'L.S. 30'), '\n'.join(subset)+'\n')}
for name, (text, data) in cases.items():
    for program in ('shelxl', 'takanawa'):
        root = Path('out/bond-listing/more') / name / program
        root.mkdir(parents=True, exist_ok=True)
        (root/'t.ins').write_text(text)
        (root/'t.hkl').write_text(data)
        if program == 'shelxl':
            proc = shelxl.run(root.resolve(), 't', flags=('-t1',), mem='2g', timeout=180)
            print(name, program, proc.returncode, flush=True)
        else:
            stream = io.StringIO()
            rc = job.run(root/'t', threads=1, stream=stream)
            print(name, program, rc, stream.getvalue()[-300:], flush=True)
