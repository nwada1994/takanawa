"""Compare mixed isotropic and anisotropic SIMU with an axis atom."""
from pathlib import Path
import json
import re
import probe_dfix_final as final
import probe_restraints_survey as survey
import probe_sadi_final
from takanawa.dev import compare
with compare.using_parameters(probe_sadi_final.checked_parameters):
    from takanawa.dev import shelxl
    out = Path('out/special-restraints/mixed')
    out.mkdir(parents=True, exist_ok=True)
    text = survey.micro().replace('LATT 1', 'LATT 1\nSYMM -x,y,-z')
    text = re.sub(r'^(C1 1) \S+ \S+ \S+', r'\1 0 .133333333 0', text, flags=re.M)
    text = re.sub(r'^(C2 1) \S+ \S+ \S+ 11 [^\n]+\n [^\n]+',
                  r'\1 .100000 .133333333 .020000 11 .035', text, flags=re.M)
    hkl = survey.probe.hkl_text(text, d_min=1.0, seed=54)
    text = shelxl.edited(text, ls_cycles=100, add=['SIMU .02 .02 2 C1 C2', 'MORE 3'])
    try:
        r = final.run_case(out, 'special', text, hkl)
        result = {'converged': r['converged'], 'failures': r['failures'],
                  'shelxl_n': r['shelxl']['n_restraints'], 'takanawa_n': r['n_restraints'],
                  'shelxl_goof': r['shelxl']['restrained_goof'], 'takanawa_goof': r['restrained_goof']}
    except Exception as e:
        result = {'exception': repr(e)}
    (out/'summary.json').write_text(json.dumps(result, indent=2)+'\n')
    print(result, flush=True)
