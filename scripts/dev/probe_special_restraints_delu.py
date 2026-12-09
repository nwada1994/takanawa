"""Additional DELU comparisons for special-position atoms."""
from pathlib import Path
import json
import re
import probe_dfix_final as final
import probe_restraints_survey as survey
import probe_sadi_final
from takanawa.dev import compare
with compare.using_parameters(probe_sadi_final.checked_parameters):
    from takanawa.dev import shelxl
    out = Path('out/special-restraints/delu-comparison')
    out.mkdir(parents=True, exist_ok=True)
    results = {}
    for name, sym, site in [('axis', 'SYMM -x,y,-z', '0 .133333333 0'),
                            ('inversion', '', '0 0 0')]:
        text = survey.micro().replace('LATT 1', 'LATT 1\n'+sym)
        text = re.sub(r'^(C1 1) \S+ \S+ \S+', lambda m: m[1]+' '+site, text, flags=re.M)
        text = re.sub(r'^(C2 1) \S+ \S+ \S+', r'\1 .100000 .133333333 .020000', text, flags=re.M)
        if name == 'inversion':
            text = re.sub(r'^(C2 1) \S+ \S+ \S+', r'\1 .100000 .040000 .020000', text, flags=re.M)
        hkl = survey.probe.hkl_text(text, d_min=1.0, seed=54)
        text = shelxl.edited(text, ls_cycles=100, add=['DELU C1 C2', 'MORE 3'])
        try:
            r = final.run_case(out, name, text, hkl)
            results[name] = {'converged': r['converged'], 'failures': r['failures'],
                             'shelxl_n': r['shelxl']['n_restraints'], 'takanawa_n': r['n_restraints'],
                             'shelxl_goof': r['shelxl']['restrained_goof'],
                             'takanawa_goof': r['restrained_goof']}
        except Exception as e:
            results[name] = {'exception': repr(e)}
        (out/'summary.json').write_text(json.dumps(results, indent=2)+'\n')
        print(name, results[name], flush=True)
