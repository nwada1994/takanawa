"""Isolate the L.S. 0 discrepancy in the deposited 2506278 input."""
from pathlib import Path
import json
import probe_dfix_final as final
from takanawa.dev import cifref, shelxl

number = '2506278'
dep = cifref.read_deposit(Path('tests/data') / (number+'.cif'))
out = Path('out/simu-isor/ccdc-controls')
for name, extra in [('no_adp', {'SIMU', 'ISOR', 'RIGU'}),
                    ('no_restraints', {'SIMU', 'ISOR', 'RIGU', 'DFIX', 'DANG', 'SADI', 'FLAT', 'CHIV', 'DELU'})]:
    text = shelxl.edited(dep.res_text, drop={'ACTA'} | extra, ls_cycles=0)
    text = shelxl.with_disp(text, dep.reference.dispersion)
    result = final.run_case(out, name, text, dep.hkl_text, statistics_only=True)
    report = {'n_restraints': result['n_restraints'], 'shelxl_n_restraints': result['shelxl']['n_restraints'], 'failures': result['failures']}
    print(name, json.dumps(report), flush=True)
