"""Run and score preselected independent structures without modifying the model (scoring: bond_listing_score.py)."""
from pathlib import Path
import io
import json
import sys
from takanawa import job
from takanawa.dev import cifref, shelxl

sys.path.insert(0, str(Path('scripts/dev').resolve()))
import eadp_synth

ROOT = Path.cwd()
OUT = ROOT/'out/bond-listing/holdout-final'      # the earlier runs stay in out/bond-listing/holdout
sys.path.insert(0, str(Path(__file__).resolve().parent))
import bond_listing_score as scoring


def examples():
    for label, symbol, seed in [('seed201', 'P -1', 201), ('seed202', 'P 1 21/c 1', 202)]:
        text, _ = eadp_synth.ins(symbol, seed, ls=40, chain=True)
        text = shelxl.edited(text, add=['BOND'])
        yield label, text, eadp_synth.hkl(text, d_min=.9, seed=seed)
    for label in ('1566848', '2023204'):
        dep = cifref.read_deposit(ROOT/'tests/data/cod'/(label+'.cif'))
        text = shelxl.edited(dep.res_text, drop={'ACTA', 'BOND'}, ls_cycles=10, add=['BOND'])
        text = shelxl.with_disp(text, dep.reference.dispersion)
        yield label, text, dep.hkl_text


for name, text, hkl in examples():
    dirs = [OUT/name/program for program in ('shelxl', 'takanawa')]
    for directory in dirs:
        directory.mkdir(parents=True, exist_ok=True)
        (directory/'t.ins').write_text(text, encoding='latin-1')
        (directory/'t.hkl').write_text(hkl, encoding='latin-1')
    proc = shelxl.run(dirs[0], 't', flags=('-t1',), mem='2g', timeout=600)
    stream = io.StringIO()
    rc = job.run(dirs[1]/'t', threads=1, stream=stream)
    listings = [(directory/'t.lst').read_text(encoding='latin-1') for directory in dirs]
    result = {'case': name, 'shelxl_rc': proc.returncode, 'takanawa_rc': rc,
              'shelxl_final': ' Final Structure Factor Calculation' in listings[0],
              'takanawa_final': ' Final Structure Factor Calculation' in listings[1],
              'score': scoring.score(*(scoring.extract(lst) for lst in listings))}
    outside = result['score'].pop('outside', [])
    print(json.dumps(result), flush=True)
    print('  outside:', json.dumps(outside), flush=True)
