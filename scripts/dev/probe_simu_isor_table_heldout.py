"""Compare SIMU/ISOR listing blocks and converged results on independent COD structures."""
import difflib
import io
import json
import re
from pathlib import Path
import probe_dfix_weights as p
import probe_dfix_final as final
from takanawa import job
from takanawa.shelx import insfile
from restraint_table_completion import completed

OUT = Path('out/restraint-table-2/simu-isor/heldout')
PATTERN = re.compile(r'(?: Disagreeable restraints before cycle\s+\d+\n.*?\n\n\n)? Summary of restraints applied in cycle\s+\d+\n.*?\n\n\n', re.S)

def main():
    failures = []
    for number in ('2023085', '1566848'):
        path, = Path('tests/data/cod').rglob(number + '.cif')
        dep = p.base.scenarios.cifref.read_deposit(path)
        text = p.shelxl.edited(dep.res_text, drop=p.base.scenarios.OUTPUT_ONLY | p.DROP | {'EXTI', 'TWIN', 'BASF'}, ls_cycles=100)
        text = p.shelxl.with_disp(text, {el: (0., 0.) for el in insfile.read(text).sfac})
        r = p.base.refinement(text, dep.hkl_text)
        atoms, xs = r.model.ins.atoms, r.model.xray_structure
        pairs = [(i, j) for i, a in enumerate(atoms) for j, b in enumerate(atoms)
                 if j > i and a.element.upper() not in ('H','D') and b.element.upper() not in ('H','D')
                 and not a.part and not b.part and a.residue_number == b.residue_number
                 and .9 < xs.unit_cell().distance(xs.scatterers()[i].site, xs.scatterers()[j].site) < 1.9]
        i,j = pairs[0]
        names = (atoms[i].label, atoms[j].label)
        # Move input U values away from four-decimal rounding boundaries.
        lines = text.splitlines()
        for index, line in enumerate(lines[:-1]):
            fields = line.split()
            if fields and fields[0].upper() in {name.upper() for name in names} and line.rstrip().endswith('='):
                offset = .000013 if fields[0].upper() == names[0].upper() else .000021
                fields[-3] = '%.6f' % (float(fields[-3]) + offset)
                fields[-2] = '%.6f' % (float(fields[-2]) + 2*offset)
                following = lines[index+1].split()
                for k in range(4):
                    following[k] = '%.6f' % (float(following[k]) + (k+3)*offset)
                lines[index] = ' '.join(fields)
                lines[index+1] = ' ' + ' '.join(following)
        text = '\n'.join(lines) + '\n'
        text = p.shelxl.edited(text, add=['SIMU .04 .08 2 %s %s' % names, 'ISOR .1 .2 %s %s' % names])
        result = final.run_case(OUT, number, text, dep.hkl_text)
        print(number, names, 'converged', result['converged'], 'failures', result['failures'], 'restraints', result['n_restraints'], result['shelxl']['n_restraints'], flush=True)
        if not result['converged'] or result['failures'] or result['n_restraints'] != result['shelxl']['n_restraints'] or not any(row.get('ok') is True and not row.get('summary') for row in result['rows']):
            failures.append(number + ' convergence')
        sd, td = OUT/'shelxl'/number, OUT/'takanawa'/number
        job.run(str(td/'t'), threads=1, stream=io.StringIO())
        ref, got = completed(sd), completed(td, takanawa=True)
        for part in ('first', 'final'):
            if part == 'first':
                a = PATTERN.findall(ref.split('Final Structure Factor',1)[0]); b = PATTERN.findall(got.split('Final Structure Factor',1)[0])
            else:
                a = PATTERN.findall(ref.split('Final Structure Factor',1)[1]); b = PATTERN.findall(got.split('Final Structure Factor',1)[1])
            normalize = lambda x: re.sub(r'(before cycle|in cycle)\s+\d+', r'\1 N', x)
            if part == 'first':
                a = [x for x in a if re.search(r'in cycle\s+1\b', x)]
                b = [x for x in b if re.search(r'in cycle\s+1\b', x)]
            a = normalize(a[0]) if a else ''; b = normalize(b[0]) if b else ''
            ok = bool(a and b and a == b)
            print(number, part, 'MATCH' if ok else 'DIFF', flush=True)
            if not ok:
                failures.append(number + ' ' + part)
                print(''.join(difflib.unified_diff(a.splitlines(True), b.splitlines(True))), flush=True)
        (td/'result.json').write_text(json.dumps(result, indent=2)+'\n')
    if failures:
        raise SystemExit(', '.join(failures))

if __name__ == '__main__': main()
