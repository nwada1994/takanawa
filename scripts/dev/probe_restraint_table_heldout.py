"""Create two additional COD inputs and compare their first listing blocks."""
import difflib
import io
import re
from pathlib import Path
import probe_dfix_weights as p
from takanawa.dev import cifref
from takanawa.job import run
from takanawa.shelx import insfile

out = Path('out/restraint-table/heldout-new')
failures = []
for number in ('1566848', '1567881'):
    dep = cifref.read_deposit(Path('tests/data/cod') / (number + '.cif'))
    text = p.shelxl.edited(dep.res_text, drop=p.base.scenarios.OUTPUT_ONLY | p.DROP |
                           {'EXTI', 'TWIN', 'BASF'}, ls_cycles=1)
    text = p.shelxl.with_disp(text, {el: (0., 0.) for el in insfile.read(text).sfac})
    r = p.base.refinement(text, dep.hkl_text)
    xs, atoms = r.model.xray_structure, r.model.ins.atoms
    pairs = []
    for i, a in enumerate(atoms):
        for j in range(i + 1, len(atoms)):
            b = atoms[j]
            if a.element.upper() in ('H', 'D') or b.element.upper() in ('H', 'D') or a.part or b.part or a.residue_number != b.residue_number:
                continue
            d = xs.unit_cell().distance(xs.scatterers()[i].site, xs.scatterers()[j].site)
            if .9 < d < 1.85:
                pairs.append((tuple(sorted((a.element.upper(), b.element.upper()))), d, i, j))
    candidates = [(abs(a[1]-b[1]), a, b) for k, a in enumerate(pairs) for b in pairs[k+1:]
                  if a[0] == b[0] and len({a[2], a[3], b[2], b[3]}) >= 3]
    _, a, b = min(candidates)
    labels = [atoms[i].label for i in (a[2], a[3], b[2], b[3])]
    text = p.shelxl.edited(text, add=['SADI .02 ' + ' '.join(labels),
                                     'DFIX %.4f .02 %s %s' % (a[1] + .1, labels[0], labels[1]),
                                     'MORE 3'])
    p.survey.run_one(out / 'shelxl', number, text, dep.hkl_text, reuse=True)
    source = out / 'shelxl' / number
    dest = out / 'takanawa' / number
    dest.mkdir(parents=True, exist_ok=True)
    (dest / 't.ins').write_text(text, encoding='latin-1')
    (dest / 't.hkl').write_text(dep.hkl_text, encoding='latin-1')
    (dest / 't.lst').unlink(missing_ok=True)
    run(str(dest/'t'), threads=1, stream=io.StringIO())
    def section(path):
        s = path.read_text(encoding='latin-1')
        match = re.search(r'(?: Disagreeable restraints before cycle\s+1\n.*?\n\n\n)? Summary of restraints applied in cycle\s+1\n.*?\n\n\n', s, re.S)
        return match.group() if match else None
    a, b = section(source/'t.lst'), section(dest/'t.lst')
    if a is None or b is None or a != b:
        failures.append(number)
        print(number, 'DIFF', flush=True)
        if a and b:
            print(''.join(difflib.unified_diff(a.splitlines(True), b.splitlines(True))), flush=True)
    else:
        print(number, 'MATCH', flush=True)

if failures:
    raise SystemExit('Missing or different table blocks: ' + repr(failures))
