"""Check DELU L.S. 0 statistics and the effect of removing DELU."""
import json
from pathlib import Path
import probe_dfix_final as final
import probe_dfix_weights as p
import probe_sadi_final
from takanawa.dev import compare
with compare.using_parameters(probe_sadi_final.checked_parameters):
    from takanawa.shelx import insfile

    number = '2023204'
    path, = Path('tests/data/cod').rglob(number + '.cif')
    dep = p.base.scenarios.cifref.read_deposit(path)
    base = p.shelxl.edited(dep.res_text, drop=p.base.scenarios.OUTPUT_ONLY | p.DROP |
                           {'EXTI', 'TWIN', 'BASF'}, ls_cycles=100)
    base = p.shelxl.with_disp(base, {el: (0., 0.) for el in insfile.read(base).sfac})
    out = Path('out/delu/controls')
    out.mkdir(parents=True, exist_ok=True)
    for name, text in [('ls0', p.shelxl.edited(base, ls_cycles=0, add=['DELU', 'MORE 3'])),
                       ('no-delu', p.shelxl.edited(base, add=['MORE 3']))]:
        result = final.run_case(out, name, text, dep.hkl_text, reuse=True, statistics_only=(name == 'ls0'))
        (out / (name+'.json')).write_text(json.dumps(result, indent=2)+'\n')
