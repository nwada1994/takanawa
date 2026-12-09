"""Held-out COD RIGU/DELU convergence comparisons, audited against spec section 2."""
from pathlib import Path
import json
import probe_dfix_final as final
import probe_dfix_weights as p
import probe_sadi_final
from takanawa.dev import compare
from takanawa.shelx import insfile

with compare.using_parameters(probe_sadi_final.checked_parameters):
    out = Path('out/rigu/final'); out.mkdir(parents=True, exist_ok=True)
    results = []
    for number, mode in [('2023204','rigu'), ('1567881','rigu'), ('1569852','rigu'), ('1569852','delu')]:
        path, = Path('tests/data/cod').rglob(number+'.cif')
        dep = p.base.scenarios.cifref.read_deposit(path)
        text = p.shelxl.edited(dep.res_text, drop=p.base.scenarios.OUTPUT_ONLY | p.DROP | {'EXTI','TWIN','BASF'}, ls_cycles=100)
        parsed = insfile.read(text)
        text = p.shelxl.with_disp(text, {el:(0., 0.) for el in parsed.sfac})
        if number == '1569852':
            r = p.base.refinement(text, dep.hkl_text)
            xs = r.model.xray_structure
            names = [a.label for a in r.model.ins.atoms if not a.is_isotropic and not a.part
                     and a.element.upper() not in ('H','D') and len(xs.site_symmetry_table().get(a.index).matrices()) == 1][:10]
            command = ('RIGU .006 .012 ' if mode == 'rigu' else 'DELU .01 .02 ') + ' '.join(names)
        else:
            command = 'RIGU' if number == '2023204' else 'RIGU .006 .012'
        text = p.shelxl.edited(text, add=[command, 'MORE 3'])
        name = number+'-'+mode
        print('CASE', name, command, flush=True)
        result = final.run_case(out, name, text, dep.hkl_text, reuse=True)
        results.append(result)
        (out/'results.json').write_text(json.dumps(results, indent=2)+'\n')
        compared = [row for row in result['rows'] if row.get('ok') is True and not row.get('summary')]
        if (not result['converged'] or result['failures'] or not compared or
                result['n_restraints'] <= 0 or result['n_restraints'] != result['shelxl']['n_restraints']):
            raise RuntimeError('Comparison did not pass: '+name)
