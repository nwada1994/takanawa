"""Compare RIGU listing blocks and converged results on independent COD structures."""
import difflib
import io
import json
import re
import sys
from pathlib import Path
import probe_dfix_weights as p
import probe_dfix_final as final
from takanawa import job
from takanawa.shelx import insfile
from restraint_table_completion import completed

OUT = Path('out/restraint-order/rigu-visible-1')
PATTERN = re.compile(r'(?: Disagreeable restraints before cycle\s+\d+\n.*?\n\n\n)? Summary of restraints applied in cycle\s+\d+\n.*?\n\n\n', re.S)

def main():
    failures = []
    for case in ('2023249', '2244206', '2023085', '2023249-all'):
        number = case.split('-')[0]
        path, = Path('tests/data/cod').rglob(number + '.cif')
        dep = p.base.scenarios.cifref.read_deposit(path)
        text = p.shelxl.edited(dep.res_text, drop=p.base.scenarios.OUTPUT_ONLY | p.DROP | {'EXTI', 'TWIN', 'BASF'}, ls_cycles=100)
        text = p.shelxl.with_disp(text, {el: (0., 0.) for el in insfile.read(text).sfac})
        r = p.base.refinement(text, dep.hkl_text)
        atoms, xs = r.model.ins.atoms, r.model.xray_structure
        pairs = [(i, j) for i, a in enumerate(atoms) for j, b in enumerate(atoms)
                 if j > i and a.element.upper() == 'C' and b.element.upper() == 'C' and not a.is_isotropic and not b.is_isotropic
                 and not a.part and not b.part and a.residue_number == b.residue_number
                 and .9 < xs.unit_cell().distance(xs.scatterers()[i].site, xs.scatterers()[j].site) < 1.9]
        i,j = pairs[0]
        names = {'2023249': ('C1A', 'C2A', 'C4A', 'C5A'), '2244206': ('C1', 'C2', 'C4', 'C5'), '2023085': ('C12', 'C13', 'C15', 'C16')}[number]
        # Move input U values away from four-decimal rounding boundaries.
        lines = text.splitlines()
        for index, line in enumerate(lines[:-1]):
            fields = line.split()
            if fields and fields[0].upper() in {name.upper() for name in names} and line.rstrip().endswith('='):
                offset = (.000173, .000046, .000119, .000071)[names.index(fields[0].upper())]
                fields[-3] = '%.6f' % (float(fields[-3]) + offset)
                fields[-2] = '%.6f' % (float(fields[-2]) + 2*offset)
                following = lines[index+1].split()
                for k in range(4):
                    following[k] = '%.6f' % (float(following[k]) + (k+3)*offset)
                lines[index] = ' '.join(fields)
                lines[index+1] = ' ' + ' '.join(following)
        text = '\n'.join(lines) + '\n'
        sigma = {'2023085': .001009, '2244206': .001014, '2023249': .001174}[number]
        selection = '' if case.endswith('-all') else ' '.join(names)
        text = p.shelxl.edited(text, drop={'MORE'}, add=['MORE 3', 'RIGU %.6f %.6f %s' % (sigma, sigma, selection)])
        result = final.run_case(OUT, case, text, dep.hkl_text)
        print(case, names, 'converged', result['converged'], 'failures', result['failures'], 'restraints', result['n_restraints'], result['shelxl']['n_restraints'], flush=True)
        if not result['converged'] or result['failures'] or result['n_restraints'] != result['shelxl']['n_restraints'] or not any(row.get('ok') is True and not row.get('summary') for row in result['rows']):
            failures.append(number + ' convergence')
        sd, td = OUT/'shelxl'/case, OUT/'takanawa'/case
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
            rows_a = [line for line in a.splitlines() if re.search(r'\bRIGU (?:zz|xz|yz)\b', line)]
            rows_b = [line for line in b.splitlines() if re.search(r'\bRIGU (?:zz|xz|yz)\b', line)]
            expected = 433 if case.endswith('-all') else 6
            ok = len(rows_a) == len(rows_b) == expected and a == b
            if not case.endswith('-all') and rows_a:
                components = re.findall(r'\bRIGU (zz|xz|yz)\b', '\n'.join(rows_a))
                ok = ok and components == ['zz', 'xz', 'yz'] * 2
            print(case, part, 'RIGU rows', len(rows_a), len(rows_b), flush=True)
            print(number, part, 'MATCH' if ok else 'DIFF', flush=True)
            if not ok:
                if not case.endswith('-all'):
                    failures.append(case + ' ' + part)
                if a and b:
                    print(''.join(difflib.unified_diff(a.splitlines(True), b.splitlines(True))), flush=True)
        (td/'result.json').write_text(json.dumps(result, indent=2)+'\n')
    if failures:
        raise SystemExit(', '.join(failures))

def verify_saved():
    for case in ('2023249', '2244206', '2023085'):
        sd, td = OUT/'shelxl'/case, OUT/'takanawa'/case
        result = json.loads((td/'result.json').read_text())
        if not result['converged'] or result['failures'] or result['n_restraints'] != 6 or result['shelxl']['n_restraints'] != 6:
            raise ValueError(f'{case}: convergence or restraint count')
        ref, got = completed(sd), completed(td, takanawa=True)
        for part in ('first', 'final'):
            def block(text):
                segment = text.split('Final Structure Factor', 1)[part == 'final']
                blocks = PATTERN.findall(segment)
                if part == 'first':
                    blocks = [x for x in blocks if re.search(r'in cycle\s+1\b', x)]
                if len(blocks) != 1 and part == 'final':
                    raise ValueError(f'{case}: expected one final table')
                if not blocks:
                    raise ValueError(f'{case}: missing {part} table')
                return re.sub(r'(before cycle|in cycle)\s+\d+', r'\1 N', blocks[0])
            a, b = block(ref), block(got)
            pattern = r'^.*\bRIGU (zz|xz|yz)\b.*$'
            rows_a = re.findall(pattern, a, re.M)
            rows_b = re.findall(pattern, b, re.M)
            if rows_a != ['zz', 'xz', 'yz'] * 2 or rows_b != rows_a or a != b:
                raise ValueError(f'{case} {part}: rows/order/value/sigma differ; counts {len(rows_a)}/{len(rows_b)}')
            print(case, part, '6/6 matched (zz xz yz × 2)', flush=True)


if __name__ == '__main__':
    if sys.argv[1:] == ['--verify-saved']:
        verify_saved()
    elif not sys.argv[1:]:
        main()
    else:
        raise SystemExit('usage: probe_rigu_order_multiple.py [--verify-saved]')
