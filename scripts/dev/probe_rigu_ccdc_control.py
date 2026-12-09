"""Control: 2506278 at 22 cycles without RIGU (both sides)."""
from pathlib import Path
import json
import probe_dfix_final as final
import probe_sadi_final
from takanawa.dev import cifref, compare, shelxl

with compare.using_parameters(probe_sadi_final.checked_parameters):
    out = Path('out/rigu/ccdc-norigu'); out.mkdir(parents=True, exist_ok=True)
    orig = shelxl.run
    def run_long(*a, **k):
        k['timeout'] = 1800
        return orig(*a, **k)
    shelxl.run = run_long
    dep = cifref.read_deposit(Path('tests/data/2506278.cif'))
    text = shelxl.edited(dep.res_text, drop={'ACTA', 'SAME', 'MORE', 'RIGU'}, ls_cycles=22, add=['MORE 3'])
    text = shelxl.with_disp(text, dep.reference.dispersion)
    result = final.run_case(out, '2506278-22-norigu', text, dep.hkl_text, reuse=True, statistics_only=False)
    comparable = sum(row.get('ok') is True and not row.get('summary') for row in result['rows'])
    report = {k: result[k] for k in ('converged', 'last_shift', 'shelxl_last_shift', 'n_restraints', 'restrained_goof', 'failures')}
    report.update(shelxl_n_restraints=result['shelxl']['n_restraints'], shelxl_restrained_goof=result['shelxl']['restrained_goof'], compared=comparable)
    (out / '2506278-22-norigu.json').write_text(json.dumps(report, indent=2) + '\n')
    print(json.dumps(report)[:3000])
