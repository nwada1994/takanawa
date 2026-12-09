"""Compare deposited CCDC inputs at L.S. 0, 1 and convergence."""
from pathlib import Path
import json
import sys
import probe_dfix_final as final
import probe_sadi_final
from takanawa.dev import cifref, compare, shelxl

with compare.using_parameters(probe_sadi_final.checked_parameters):
    out = Path('out/rigu/ccdc'); out.mkdir(parents=True, exist_ok=True)
    original_shelxl_run = shelxl.run
    def run_with_long_timeout(*args, **kwargs):
        kwargs['timeout'] = 1200
        return original_shelxl_run(*args, **kwargs)
    shelxl.run = run_with_long_timeout
    for number in ('2333601', '2506278'):
        dep = cifref.read_deposit(Path('tests/data')/(number+'.cif'))
        for cycles in ((0, 1) if number == '2333601' else (0, 1, 10, 20, 22)):
            if '--final-only' in sys.argv and (number != '2506278' or cycles != (22 if '--twentytwo' in sys.argv else 20 if '--twenty' in sys.argv else 10)):
                continue
            text = shelxl.edited(dep.res_text, drop={'ACTA','SAME','MORE'}, ls_cycles=cycles, add=['MORE 3'])
            text = shelxl.with_disp(text, dep.reference.dispersion)
            name = f'{number}-{cycles}'
            try:
                result = final.run_case(out,name,text,dep.hkl_text,reuse=True,statistics_only=cycles < 10)
                comparable = sum(row.get('ok') is True and not row.get('summary') for row in result['rows'])
                report = {k:result[k] for k in ('converged','last_shift','shelxl_last_shift','n_restraints','restrained_goof','failures')}
                report.update(passed=bool(result['converged'] and not result['failures'] and comparable and result['n_restraints'] > 0 and result['n_restraints'] == result['shelxl']['n_restraints']),
                              shelxl_n_restraints=result['shelxl']['n_restraints'],
                              shelxl_restrained_goof=result['shelxl']['restrained_goof'], compared=comparable)
            except Exception as e:
                report = {'error':repr(e)}
            (out/(name+'.json')).write_text(json.dumps(report,indent=2)+'\n')
            print(name,json.dumps(report),flush=True)
