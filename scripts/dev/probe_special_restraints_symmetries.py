"""Compare ISOR at representative special-position site symmetries."""
from pathlib import Path
import json
import re
import sys
import probe_dfix_final as final
import probe_restraints_survey as survey
import probe_sadi_final
from takanawa.dev import compare
with compare.using_parameters(probe_sadi_final.checked_parameters):
    from takanawa.dev import shelxl

    out = Path('out/special-restraints/symmetries')
    out.mkdir(parents=True, exist_ok=True)
    base = survey.micro()
    cases = {
        'inversion': (base, '0 0 0'),
        'mirror': (base.replace('LATT 1', 'LATT 1\nSYMM x,-y,z'), '.142857143 0 .125'),
        'fourfold': (base.replace('CELL .71073 14 15 16 90 90 90', 'CELL .71073 14 14 16 90 90 90')
                     .replace('LATT 1', 'LATT 1\nSYMM -y,x,z\nSYMM -x,-y,z\nSYMM y,-x,z'), '0 0 .125'),
    }
    results = {}
    for name, (text, site) in cases.items():
        if len(sys.argv) > 1 and name not in sys.argv[1:]:
            continue
        text = re.sub(r'^(C1 1) \S+ \S+ \S+', lambda m: m[1]+' '+site, text, flags=re.M)
        hkl = survey.probe.hkl_text(text, d_min=1.0, seed=54)
        text = shelxl.edited(text, ls_cycles=100, add=['ISOR .02 .02 C1', 'MORE 3'])
        try:
            r = final.run_case(out, name, text, hkl)
            results[name] = {'converged': r['converged'], 'failures': len(r['failures']),
                             'shelxl_n': r['shelxl']['n_restraints'], 'takanawa_n': r['n_restraints'],
                             'shelxl_goof': r['shelxl']['restrained_goof'],
                             'takanawa_goof': r['restrained_goof']}
        except Exception as e:
            results[name] = {'exception': repr(e)}
        (out/'summary.json').write_text(json.dumps(results, indent=2)+'\n')
        print(name, results[name], flush=True)
