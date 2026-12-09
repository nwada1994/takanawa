"""Compare deposited 2333601 with native FLAT and its legacy restraints."""
from pathlib import Path
import json
import probe_dfix_weights as p
import probe_dfix_final as final
import probe_sadi_final  # install completeness checks
from takanawa.dev import compare
with compare.using_parameters(probe_sadi_final.checked_parameters):
    from takanawa.dev import cifref
    from takanawa.shelx import insfile

    out = Path('out/flat/2333601')
    dep = cifref.read_deposit(Path('tests/data/2333601.cif'))
    text = p.shelxl.edited(dep.res_text, drop={'ACTA', 'SAME'} | p.base.scenarios.OUTPUT_ONLY, ls_cycles=30)
    text = p.shelxl.with_disp(text, {el: (0., 0.) for el in insfile.read(text).sfac})
    result = final.run_case(out, '2333601', text, dep.hkl_text, reuse=False)
    out.mkdir(parents=True, exist_ok=True)
    (out/'result.json').write_text(json.dumps(result, indent=2)+'\n')
    if result['converged'] and result['failures']:
        raise SystemExit('Converged comparison failed')
