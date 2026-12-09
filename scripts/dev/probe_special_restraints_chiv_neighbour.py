"""Converged CHIV comparison with a special-position neighbour."""
from pathlib import Path
import re
import json
import probe_dfix_final as final
import probe_restraints_survey as survey
import probe_sadi_final
from takanawa.dev import compare
with compare.using_parameters(probe_sadi_final.checked_parameters):
    from takanawa.dev import shelxl
    out = Path('out/special-restraints/chiv-neighbour')
    out.mkdir(parents=True, exist_ok=True)
    text = survey.micro().replace('LATT 1', 'LATT 1\nSYMM -x,y,-z')
    for name, site in [('C1', '0 .133333333 0'), ('C2', '.100000 .133333333 .020000'),
                       ('C3', '.190000 .180000 .020000'), ('C4', '.100000 .230000 .020000')]:
        text = re.sub(r'^('+name+r' 1) \S+ \S+ \S+', lambda m: m[1]+' '+site, text, flags=re.M)
    hkl = survey.probe.hkl_text(text, d_min=1.0, seed=14)
    text = shelxl.edited(text, ls_cycles=100, add=['CHIV .05 .1 C2', 'MORE 3'])
    try:
        r = final.run_case(out, 'special', text, hkl)
        result = {'converged': r['converged'], 'failures': r['failures'],
                  'shelxl_n': r['shelxl']['n_restraints'], 'takanawa_n': r['n_restraints'],
                  'shelxl_goof': r['shelxl']['restrained_goof'], 'takanawa_goof': r['restrained_goof']}
    except Exception as e:
        result = {'exception': repr(e)}
    (out/'summary.json').write_text(json.dumps(result, indent=2)+'\n')
    print(result, flush=True)
