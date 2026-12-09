"""Independent COD comparisons for the RIGU atomic-number rule."""
from pathlib import Path
import json
from takanawa.dev import compare
import probe_dfix_weights as p
import probe_dfix_final as final
import probe_sadi_final
from takanawa.shelx import insfile
from takanawa.restraints import compile_rigu

OUT = Path('out/rigu-components/heldout')


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    failures = []
    with compare.using_parameters(probe_sadi_final.checked_parameters):
        for number in ('2023249', '2244206', '2023085'):
            dep = p.base.scenarios.cifref.read_deposit(Path('tests/data/cod') / (number + '.cif'))
            base = p.shelxl.edited(dep.res_text, drop=p.base.scenarios.OUTPUT_ONLY | p.DROP | {'EXTI', 'TWIN', 'BASF'}, ls_cycles=100)
            base = p.shelxl.with_disp(base, {el: (0., 0.) for el in insfile.read(base).sfac})
            text = p.shelxl.edited(base, add=['RIGU', 'MORE 3'])
            r = p.base.refinement(text, dep.hkl_text)
            try:
                pairs = compile_rigu(r.model.ins, r.model.xray_structure)
            except ValueError as exc:
                if 'Unverified RIGU special position' not in str(exc):
                    raise
                print(number, 'special position:', exc, flush=True)
                continue
            atoms = r.model.ins.atoms
            print(number, 'pairs', [(atoms[x.atoms[0].index].label, atoms[x.atoms[1].index].label, x.order) for x in pairs if x.skip_zz], 'expected', sum(2 if x.skip_zz else 3 for x in pairs), flush=True)
            result = final.run_case(OUT, number, text, dep.hkl_text)
            if result['n_restraints'] != result['shelxl']['n_restraints']:
                raise RuntimeError(number + ': restraint count mismatch')
            if not result['converged'] or result['failures'] or not any(x.get('ok') is True and not x.get('summary') for x in result['rows']):
                control = p.shelxl.edited(base, add=['MORE 3'])
                c = final.run_case(OUT, number + '-control', control, dep.hkl_text)
                (OUT / (number + '-control.json')).write_text(json.dumps(c, indent=2) + '\n')
                failures.append(number)
                print(number, 'comparison failed; inspect control', flush=True)
    if failures:
        raise SystemExit("Failed comparisons: " + ", ".join(failures))


if __name__ == '__main__':
    main()
