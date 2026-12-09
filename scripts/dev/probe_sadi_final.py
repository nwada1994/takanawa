"""Converged comparisons on independent COD structures with native SADI."""
import argparse
import json
from pathlib import Path
import numpy as np
import probe_dfix_weights as p
import probe_dfix_final as final
from takanawa.shelx import insfile
from takanawa.dev import compare

OUT = Path('out/sadi/final')

_original_parameters = compare._parameters

def checked_parameters(result, lst, ins_s, ins_t, tk):
    r = tk.refinement
    keys = p._refined_keys(r)
    printed = {name.upper(): value for name, value in lst.parameters.items()}
    for key in keys:
        if key.startswith('U ') and key.upper() not in printed:
            alias = 'U11 ' + key[2:].upper()
            if alias in printed:
                printed[key.upper()] = printed[alias]
    if not lst.atoms or not printed or not keys:
        raise RuntimeError('Missing atom or independent-parameter listing')
    p._expected_printed(r, list(keys), printed, 'independent parameters')
    _original_parameters(result, lst, ins_s, ins_t, tk)
    compared = {row.item.upper(): row for row in result.rows}
    riding = p._not_in_table(r)
    for key in keys:
        parts = key.split()
        if len(parts) != 2 or parts[1] in riding or parts[0] == 'tors':
            continue
        item = (key if parts[0] == 'FVAR' else parts[1].split('^')[0] + ' ' + parts[0]).upper()
        if item not in compared or compared[item].ok is None or item+' SU' not in compared:
            raise RuntimeError('Independent parameter was not compared with su: '+key)
    for row in result.rows:
        if row.ok is None and row.tolerance == '-' and row.item != 'max shift/su, last cycle':
            raise RuntimeError('Missing comparable value: '+row.item)


def inputs(cycles):
    for number in ('1569231', '1569852', '2022795', '2023085', '1569379', '1570100'):
        paths = list(Path('tests/data/cod').rglob(number + '.cif'))
        if len(paths) != 1:
            raise RuntimeError('Expected exactly one CIF: '+number)
        dep = p.base.scenarios.cifref.read_deposit(paths[0])
        text = p.shelxl.edited(dep.res_text, drop=p.base.scenarios.OUTPUT_ONLY | p.DROP |
                              {'EXTI', 'TWIN', 'BASF'}, ls_cycles=cycles)
        text = p.shelxl.with_disp(text, {el:(0.,0.) for el in insfile.read(text).sfac})
        r = p.base.refinement(text, dep.hkl_text)
        xs = r.model.xray_structure
        atoms = r.model.ins.atoms
        choices = []
        for i, a in enumerate(atoms):
            if a.element.upper() in ('H','D') or a.part:
                continue
            for j in range(i+1, len(atoms)):
                b = atoms[j]
                if b.element.upper() in ('H','D') or b.part or a.residue_number != b.residue_number:
                    continue
                d = xs.unit_cell().distance(xs.scatterers()[i].site, xs.scatterers()[j].site)
                if .9 < d < 1.85:
                    choices.append((tuple(sorted((a.element.upper(),b.element.upper()))),d,i,j))
        candidates = [(abs(x[1]-y[1]), x, y) for ix,x in enumerate(choices) for y in choices[ix+1:]
                      if x[0] == y[0] and len({x[2],x[3],y[2],y[3]}) >= 3]
        if not candidates:
            raise RuntimeError('No chemically comparable pair: '+number)
        _, x, y = min(candidates)
        selectors = [atoms[i].label for i in (x[2],x[3],y[2],y[3])]
        if number == '1569231':
            # Four equivalent Cl-O bonds in one perchlorate ion exercise 2/m.
            selectors = ['CL1_1', 'O1_1', 'CL1_1', 'O2_1',
                         'CL1_1', 'O3_1', 'CL1_1', 'O4_1']
        if number == '2023085':
            # Both C-C bonds join a CH2 adjacent to N to a CH2 adjacent to C.
            selectors = ['C12', 'C13', 'C15', 'C16']
        text = p.shelxl.edited(text, add=['SADI .02 '+' '.join(selectors), 'MORE 3'])
        yield number, text, dep.hkl_text


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--cycles', type=int, default=100)
    ap.add_argument('--cases', nargs='*')
    args = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    results = []
    with compare.using_parameters(checked_parameters):
        for name,text,hkl in inputs(args.cycles):
            if args.cases and name not in args.cases:
                continue
            result = final.run_case(OUT, name, text, hkl, reuse=True)
            results.append(result)
            (OUT/'results.json').write_text(json.dumps(results, indent=2)+'\n')

if __name__ == '__main__':
    main()
