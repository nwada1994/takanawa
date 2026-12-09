"""Compare deposited SIMU/ISOR input at L.S. 0 and 1."""
from pathlib import Path
import json
import probe_dfix_final as final
import probe_sadi_final
from takanawa.dev import cifref, compare, shelxl

with compare.using_parameters(probe_sadi_final.checked_parameters):
    out = Path('out/simu-isor/ccdc')
    out.mkdir(parents=True, exist_ok=True)
    for number in ('2333601', '2506278'):
        dep = cifref.read_deposit(Path('tests/data') / (number+'.cif'))
        for cycles in (0, 1):
            text = shelxl.edited(dep.res_text, drop={'ACTA'}, ls_cycles=cycles)
            text = shelxl.with_disp(text, dep.reference.dispersion)
            try:
                result = final.run_case(out, f'{number}-{cycles}', text, dep.hkl_text, statistics_only=True)
                report = {k: result[k] for k in ('n_restraints', 'restrained_goof', 'failures')}
                report['shelxl_n_restraints'] = result['shelxl']['n_restraints']
            except Exception as e:
                report = {'error': repr(e)}
            (out/f'{number}-{cycles}.json').write_text(json.dumps(report, indent=2)+'\n')
            print(number, cycles, json.dumps(report), flush=True)
