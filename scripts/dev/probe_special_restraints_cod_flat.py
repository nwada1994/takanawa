"""Held-out planar groups with special-position atoms."""
from pathlib import Path
import json
import probe_dfix_final as final
import probe_dfix_weights as p
import probe_sadi_final
from takanawa.dev import compare
with compare.using_parameters(probe_sadi_final.checked_parameters):
    from takanawa.dev import cifref, shelxl
    from takanawa.shelx import insfile

    out = Path('out/special-restraints/cod-flat')
    out.mkdir(parents=True, exist_ok=True)
    results = {}
    for number, atoms in [('1569883', 'N1 C1 C2 C3'), ('2022795', 'C2 C3 C4 C5')]:
        path, = Path('tests/data/cod').rglob(number + '.cif')
        dep = cifref.read_deposit(path)
        text = shelxl.edited(dep.res_text, drop=p.base.scenarios.OUTPUT_ONLY | p.DROP |
                             {'EXTI', 'TWIN', 'BASF'}, ls_cycles=100,
                             add=[f'FLAT .1 {atoms}', 'MORE 3'])
        text = shelxl.with_disp(text, {el: (0., 0.) for el in insfile.read(text).sfac})
        try:
            r = final.run_case(out, number, text, dep.hkl_text)
            results[number] = {'converged': r['converged'], 'failures': len(r['failures']),
                               'shelxl_n': r['shelxl']['n_restraints'], 'takanawa_n': r['n_restraints'],
                               'shelxl_goof': r['shelxl']['restrained_goof'],
                               'takanawa_goof': r['restrained_goof']}
        except Exception as e:
            results[number] = {'exception': repr(e)}
        (out/'summary.json').write_text(json.dumps(results, indent=2)+'\n')
        print(number, results[number], flush=True)
