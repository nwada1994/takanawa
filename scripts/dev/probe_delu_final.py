"""Compare converged DELU refinements with sequential SHELXL runs."""
import argparse
import json
from pathlib import Path
import probe_dfix_final as final
import probe_dfix_weights as p
import probe_sadi_final  # install independent-parameter comparison checks
from takanawa.dev import compare
with compare.using_parameters(probe_sadi_final.checked_parameters):
    from takanawa.shelx import insfile

    ap = argparse.ArgumentParser()
    ap.add_argument('cases', nargs='+')
    ap.add_argument('--cycles', type=int, default=100)
    args = ap.parse_args()
    out = Path('out/delu/final')
    out.mkdir(parents=True, exist_ok=True)
    for number in args.cases:
        paths = list(Path('tests/data/cod').rglob(number + '.cif'))
        if len(paths) != 1:
            raise ValueError((number, paths))
        dep = p.base.scenarios.cifref.read_deposit(paths[0])
        text = p.shelxl.edited(dep.res_text, drop=p.base.scenarios.OUTPUT_ONLY | p.DROP |
                              {'EXTI', 'TWIN', 'BASF'}, ls_cycles=args.cycles, add=['DELU', 'MORE 3'])
        text = p.shelxl.with_disp(text, {el: (0., 0.) for el in insfile.read(text).sfac})
        result = final.run_case(out, number, text, dep.hkl_text, reuse=True)
        (out / (number + '.json')).write_text(json.dumps(result, indent=2) + '\n')
