"""Held-out COD comparisons for native SIMU and ISOR."""
from pathlib import Path
import json
import probe_dfix_final as final
import probe_dfix_weights as p
import probe_sadi_final
from takanawa.dev import compare
from takanawa.shelx import insfile

with compare.using_parameters(probe_sadi_final.checked_parameters):
    out = Path('out/simu-isor/final')
    out.mkdir(parents=True, exist_ok=True)
    results = []
    for number in ('2023204', '1567881'):
        path, = Path('tests/data/cod').rglob(number+'.cif')
        dep = p.base.scenarios.cifref.read_deposit(path)
        text = p.shelxl.edited(dep.res_text, drop=p.base.scenarios.OUTPUT_ONLY | p.DROP | {'EXTI', 'TWIN', 'BASF'}, ls_cycles=100)
        parsed = insfile.read(text)
        text = p.shelxl.with_disp(text, {el: (0., 0.) for el in parsed.sfac})
        for tag, command in [('simu', 'SIMU'), ('short', 'SIMU .01 .02 1.7'), ('isor', 'ISOR .01')]:
            case = p.shelxl.edited(text, add=[command, 'MORE 3'])
            result = final.run_case(out, f'{number}-{tag}', case, dep.hkl_text, reuse=False)
            results.append({'number': number, 'case': tag, 'result': result})
            (out/'results.json').write_text(json.dumps(results, indent=2)+'\n')
            if (not result['converged'] or result['failures']
                    or not any(row.get('ok') is True and not row.get('summary') for row in result['rows'])
                    or result['n_restraints'] != result['shelxl']['n_restraints']):
                raise RuntimeError(f'Comparison did not pass: {number} {tag}')
