"""Compare candidate special-position restraint calculations on saved input."""
from pathlib import Path
import json
import probe_dfix_final as final
import probe_sadi_final  # Install the audited parameter comparator.
from takanawa.dev import compare
with compare.using_parameters(probe_sadi_final.checked_parameters):
    from takanawa.dev import shelxl

    out = Path('out/special-restraints/compare')
    results = {}
    for name in ('isor', 'simu', 'simu_all', 'delu', 'rigu', 'rigu_all', 'flat'):
        d = Path('out/special-restraints/observe') / name
        ins = shelxl.edited((d/'t.ins').read_text(), ls_cycles=100)
        hkl = (d/'t.hkl').read_text()
        try:
            r = final.run_case(out, name, ins, hkl)
            results[name] = {'converged': r['converged'], 'failures': len(r['failures']),
                             'shelxl_n': r['shelxl']['n_restraints'],
                             'takanawa_n': r['n_restraints'],
                             'shelxl_goof': r['shelxl']['restrained_goof'],
                             'takanawa_goof': r['restrained_goof']}
        except Exception as e:
            results[name] = {'exception': repr(e)}
        (out/'summary.json').write_text(json.dumps(results, indent=2)+'\n')
        print(name, results[name], flush=True)
