"""Compare a converged DELU input with an explicit heavy-atom selection."""
import json
from pathlib import Path
import probe_dfix_final as final
import probe_dfix_weights as p
import probe_sadi_final
from takanawa.dev import compare
with compare.using_parameters(probe_sadi_final.checked_parameters):
    from takanawa.shelx import insfile

    number = '1567881'
    path, = Path('tests/data/cod').rglob(number + '.cif')
    dep = p.base.scenarios.cifref.read_deposit(path)
    base = p.shelxl.edited(dep.res_text, drop=p.base.scenarios.OUTPUT_ONLY | p.DROP |
                           {'EXTI', 'TWIN', 'BASF'}, ls_cycles=100)
    parsed = insfile.read(base)
    selected = [a.name for a in parsed.atoms if not insfile._is_hydrogen(a)][:8]
    text = p.shelxl.edited(base, add=['DELU ' + ' '.join(selected), 'MORE 3'])
    text = p.shelxl.with_disp(text, {el: (0., 0.) for el in parsed.sfac})
    out = Path('out/delu/selected-final')
    result = final.run_case(out, number + '-selected', text, dep.hkl_text, reuse=True)
    (out / 'result.json').write_text(json.dumps(result, indent=2)+'\n')
