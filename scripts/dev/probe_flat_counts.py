"""Compare L.S. 0 counts with and without the deposited FLAT instructions."""
from pathlib import Path
import json
import probe_dfix_weights as p
import probe_restraints_survey as survey
from takanawa import job
from takanawa.dev import cifref
from takanawa.shelx import insfile
from takanawa.shelx import restraints as source

out = Path('out/flat/counts')
dep = cifref.read_deposit(Path('tests/data/2333601.cif'))
base = p.shelxl.edited(dep.res_text, drop={'ACTA', 'SAME'} | p.base.scenarios.OUTPUT_ONLY, ls_cycles=0)
base = p.shelxl.with_disp(base, {el: (0., 0.) for el in insfile.read(base).sfac})
ins = insfile.read(base)
for item in source.resolve_instructions(ins):
    if item.instruction.keyword == 'FLAT':
        print(item.instruction.record.text, 'atoms', len(item.atoms), 'rows', max(0, len(item.atoms)-3), flush=True)
results = {}
for name, text in [('with_flat', base), ('without_flat', p.shelxl.edited(base, drop={'FLAT'}))]:
    summary = survey.run_one(out/'shelxl', name, text, dep.hkl_text)
    td = out/'takanawa'/name
    td.mkdir(parents=True, exist_ok=True)
    (td/'t.ins').write_text(text, encoding='latin-1')
    (td/'t.hkl').write_text(dep.hkl_text, encoding='latin-1')
    tk = job.refine_files(td/'t.ins', strict=True)
    results[name] = {'shelxl': summary, 'takanawa': tk.refinement.n_restraints}
    print(name, 'shelxl', summary['n_restraints'], 'takanawa', tk.refinement.n_restraints, flush=True)
(out/'results.json').write_text(json.dumps(results, indent=2)+'\n')
