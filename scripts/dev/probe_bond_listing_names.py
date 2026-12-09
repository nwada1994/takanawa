"""Compare tuning examples for residue, part and symmetry names."""
from pathlib import Path
import io
import sys
from takanawa import job
from takanawa.dev import shelxl

sys.path.insert(0, str(Path('scripts/dev').resolve()))
import probe_bond_table as probe

hkl = probe.survey.probe.hkl_text(probe.survey.micro(), d_min=1., seed=14)
for name in ('parts', 'residue_number', 'bind_eqiv', 'sym_translation', 'sym_part_0', 'sym_part_1'):
    text = shelxl.edited(probe.cases()[name], drop={'DELU', 'SIMU'})
    for program in ('shelxl', 'takanawa'):
        root = Path('out/bond-listing/names') / name / program
        root.mkdir(parents=True, exist_ok=True)
        (root / 't.ins').write_text(text)
        (root / 't.hkl').write_text(hkl)
        if program == 'shelxl':
            result = shelxl.run(root.resolve(), 't', flags=('-t1',), mem='2g', timeout=120)
            print(name, program, result.returncode, flush=True)
        else:
            stream = io.StringIO()
            result = job.run(root / 't', threads=1, stream=stream)
            print(name, program, result, stream.getvalue()[-250:], flush=True)
