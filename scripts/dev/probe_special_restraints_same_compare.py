"""Compare SAME special-position candidates after 100 cycles."""
from pathlib import Path
import json
import probe_dfix_final as final
import probe_sadi_final
from takanawa.dev import compare
with compare.using_parameters(probe_sadi_final.checked_parameters):
    from takanawa.dev import shelxl
    out = Path('out/special-restraints/same-compare')
    out.mkdir(parents=True, exist_ok=True)
    results = {}
    for name in ('reference', 'target'):
        d = Path('out/special-restraints/same') / name
        text = shelxl.edited((d/'t.ins').read_text(), ls_cycles=100)
        try:
            r = final.run_case(out, name, text, (d/'t.hkl').read_text())
            results[name] = {'converged': r['converged'], 'failures': r['failures'],
                             'shelxl_n': r['shelxl']['n_restraints'], 'takanawa_n': r['n_restraints'],
                             'shelxl_goof': r['shelxl']['restrained_goof'],
                             'takanawa_goof': r['restrained_goof']}
        except Exception as e:
            results[name] = {'exception': repr(e)}
        (out/'summary.json').write_text(json.dumps(results, indent=2)+'\n')
        print(name, results[name], flush=True)
