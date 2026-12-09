"""Convergence check on the deposited SADI and distance restraints."""
from pathlib import Path
import probe_dfix_weights as p
import probe_dfix_final as final
import probe_sadi_final  # Strict comparison audit.
from takanawa.dev import compare
with compare.using_parameters(probe_sadi_final.checked_parameters):
    from takanawa.shelx import insfile

    _run = p.shelxl.run
    def long_run(*args, **kwargs):
        kwargs["timeout"] = 3600
        return _run(*args, **kwargs)
    p.shelxl.run = long_run

    path = Path('tests/data/2333601.cif')
    dep = p.base.scenarios.cifref.read_deposit(path)
    text = p.shelxl.edited(dep.res_text, ls_cycles=200,
        drop=p.base.scenarios.OUTPUT_ONLY | (p.DROP - {'SADI','DFIX','DANG'}) |
             {'EXTI','TWIN','BASF'}, add=['MORE 3'])
    text = p.shelxl.with_disp(text, {el:(0.,0.) for el in insfile.read(text).sfac})
    final.run_case(Path('out/sadi/ccdc'), '2333601', text, dep.hkl_text, reuse=True)
