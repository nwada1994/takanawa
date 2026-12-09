"""Check held-out CHIV is active by removing it and refining the same input."""
from pathlib import Path
import json
from takanawa import job
from takanawa.dev import shelxl
from takanawa.shelx import insfile

source = Path('out/chiv/final/takanawa')
output = Path('out/chiv/effect')
output.mkdir(parents=True, exist_ok=True)
for number in ('1569231', '2023085', '1569379', '1570100', '1566848', '1567881'):
    case = number + '_0.1'
    old = source / case
    directory = output / case
    directory.mkdir(parents=True, exist_ok=True)
    (directory/'t.ins').write_text(shelxl.edited((old/'t.ins').read_text(), drop={'CHIV'}), encoding='latin-1')
    (directory/'t.hkl').write_bytes((old/'t.hkl').read_bytes())
    tk = job.refine_files(directory/'t.ins', strict=True)
    before = insfile.read((old/'t.res').read_text(encoding='latin-1'))
    after = insfile.read((directory/'t.res').read_text(encoding='latin-1'))
    assert len(before.atoms) == len(after.atoms) and before.atoms
    delta = max(abs(x.p-y.p) for a, b in zip(before.atoms, after.atoms)
                for x, y in zip(a.site, b.site))
    payload = {'name': case, 'without_restraints': tk.refinement.n_restraints,
               'max_fractional_difference': delta,
               'last_shift': tk.cycles[-1].max_shift_over_su}
    print(json.dumps(payload), flush=True)
    assert tk.refinement.n_restraints == 0 and delta > 1e-6
