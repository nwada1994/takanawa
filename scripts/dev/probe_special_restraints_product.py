"""Recheck held-out special-position restraints using the current product code."""
from pathlib import Path
import json
import shutil
import probe_dfix_final as final
import probe_sadi_final  # Install the audited parameter comparator.
from takanawa.dev import compare
with compare.using_parameters(probe_sadi_final.checked_parameters):

    root = Path('out/special-restraints')
    out = root / 'product-heldout'
    cases = [('cod', '1569852'), ('cod', '2022833'),
             *[('cod-pairs', f'{number}-{kind}')
               for number in ('1569852', '2243923')
               for kind in ('delu', 'rigu', 'simu')],
             ('cod-flat', '2022795')]
    results = {}
    for group, name in cases:
        src = root / group / 'shelxl' / name
        case = group + '-' + name
        dest = out / 'shelxl' / case
        dest.parent.mkdir(parents=True, exist_ok=True)
        shutil.copytree(src, dest, dirs_exist_ok=True)
        text = (dest / 't.ins').read_text(encoding='latin-1')
        hkl = (dest / 't.hkl').read_text(encoding='latin-1')
        try:
            r = final.run_case(out, case, text, hkl, reuse=True)
            results[case] = {'converged': r['converged'], 'failures': len(r['failures']),
                             'shelxl_n': r['shelxl']['n_restraints'],
                             'takanawa_n': r['n_restraints'],
                             'shelxl_goof': r['shelxl']['restrained_goof'],
                             'takanawa_goof': r['restrained_goof']}
        except Exception as exc:
            results[case] = {'exception': repr(exc)}
        (out / 'summary.json').write_text(json.dumps(results, indent=2) + '\n')
        print(case, results[case], flush=True)
