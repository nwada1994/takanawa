"""Run the established private tuning structure without restraints."""
from pathlib import Path
import io
import sys
from takanawa import job
from takanawa.dev import cifref, shelxl

root = Path.cwd()
sys.path.insert(0, str((root/'scripts/dev').resolve()))
import bond_listing_score as scoring
sys.path.insert(0, str((root/'scripts').resolve()))
from compare_shelxl import RESTRAINTS

dep = cifref.read_deposit(root/'tests/data/2333601.cif')
text = shelxl.edited(dep.res_text, drop={'ACTA', 'BOND'} | RESTRAINTS,
                     ls_cycles=10, add=['BOND'])
text = shelxl.with_disp(text, dep.reference.dispersion)
dirs = [root/'out/bond-listing/tuning_real'/name for name in ('shelxl', 'takanawa')]
for d in dirs:
    d.mkdir(parents=True, exist_ok=True)
    (d/'t.ins').write_text(text, encoding='latin-1')
    (d/'t.hkl').write_text(dep.hkl_text, encoding='latin-1')
p = shelxl.run(dirs[0], 't', flags=('-t1',), mem='2g', timeout=600)
stream = io.StringIO()
rc = job.run(dirs[1]/'t', threads=1, stream=stream)
ls = [(d/'t.lst').read_text(encoding='latin-1') for d in dirs]
print('return', p.returncode, rc, 'finished', *(' Final Structure Factor Calculation' in x for x in ls), flush=True)
print(scoring.score(*(scoring.extract(x) for x in ls)), flush=True)
print(stream.getvalue()[-600:], flush=True)
