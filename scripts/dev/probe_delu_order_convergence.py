"""Recheck converged DELU comparisons using cached SHELXL outputs."""
import json
import shutil
from pathlib import Path
import probe_dfix_final as final

old = Path(str(Path.home()) + '/claude/takanawa/out/delu/final/shelxl')
out = Path('out/restraint-order/delu-convergence')
failed = []
for name in ('1569379', '1566848', '2023085', '2023204', '1567881'):
    source = old/name
    target = out/'shelxl'/name
    target.parent.mkdir(parents=True, exist_ok=True)
    shutil.copytree(source, target, dirs_exist_ok=True)
    text = (source/'t.ins').read_text(encoding='latin-1')
    hkl = (source/'t.hkl').read_text(encoding='latin-1')
    r = final.run_case(out, name, text, hkl, reuse=True)
    print(name, 'restraints', r['n_restraints'], r['shelxl']['n_restraints'],
          'failures', len(r['failures']), 'converged', r['converged'], flush=True)
    if not r['converged'] or r['failures'] or r['n_restraints'] != r['shelxl']['n_restraints']:
        failed.append(name)
if failed:
    raise SystemExit('Failed: ' + ', '.join(failed))
