"""Compare zero-cycle SADI count and restrained goodness of fit with stored SHELXL."""
from dataclasses import asdict
import json
from pathlib import Path
from takanawa import job
from takanawa.dev import compare, shelxl
import probe_restraints_survey as survey

out = Path('out/sadi/ls0_final')
for group in ('centric', 'nonpolar'):
    name = group+'_ls0'
    src = Path('out/sadi/more')/name
    if not survey.reusable(src, (src/'t.ins').read_text(encoding='latin-1'),
                           (src/'t.hkl').read_text(encoding='latin-1'), ()):
        raise RuntimeError('Stored SHELXL run did not pass its integrity check: '+name)
    listing = shelxl.read_listing((src/'t.lst').read_text(encoding='latin-1'))
    target = out/name
    target.mkdir(parents=True, exist_ok=True)
    for extension in ('ins', 'hkl'):
        (target/('t.'+extension)).write_bytes((src/('t.'+extension)).read_bytes())
    tk = job.refine_files(target/'t.ins', strict=True)
    comparison = compare.Comparison(name)
    compare._statistics(comparison, listing, tk)
    result = {'name': name, 'rows': [asdict(row) for row in comparison.rows],
              'failures': [asdict(row) for row in comparison.failures]}
    (target/'comparison.json').write_text(json.dumps(result, indent=2)+'\n')
    print(name, 'count', tk.refinement.n_restraints, 'goof', tk.refinement.restrained_goof(tk.final),
          'failures', result['failures'], flush=True)
    if comparison.failures:
        raise RuntimeError(name+' failed')
