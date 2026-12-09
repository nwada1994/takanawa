"""Audited, converged CHIV comparisons; all SHELXL runs are sequential."""
import argparse
import json
from pathlib import Path

import numpy as np
import probe_dfix_weights as p
import probe_dfix_final as final
import probe_sadi_final  # install independent-parameter comparison checks
from takanawa.dev import compare
with compare.using_parameters(probe_sadi_final.checked_parameters):
    from takanawa import restraints
    from takanawa.shelx import connectivity, insfile

    OUT = Path('out/chiv/final')
    REQUIRED = ('1569231', '2023085', '1569379', '1570100', '1566848', '1567881')
    CANDIDATES = ('1569852', '2022795', '1569783', '1570560', '2022811', '2022948')


    def inputs(cycles, suite, selected=None):
        if suite == 'micro':
            for group, merg in [('centric', 2), ('nonpolar', 2), ('nonpolar', 3)]:
                text = p.micro(group, merg)
                hkl = p.data(text, dmin=1.1)
                r, eq = p.state(text, hkl)
                text = p.base.scenarios.with_osf(text, np.sqrt(eq['k']))
                for target in (0, .05):
                    yield '%s_m%d_t%s' % (group, merg, target), p.shelxl.edited(
                        text, ls_cycles=cycles, add=['CHIV %s .02 C3' % target, 'MORE 3']), hkl
            return
        for number in REQUIRED + CANDIDATES:
            names = {'%s_%g' % (number, offset) for offset in (0., .1)}
            if selected is not None and not names.intersection(selected):
                continue
            paths = list(Path('tests/data/cod').rglob(number+'.cif'))
            if len(paths) != 1:
                if number in REQUIRED or selected is not None or len(paths) > 1:
                    raise ValueError('Expected one CIF for %s, found %d' % (number, len(paths)))
                continue
            dep = p.base.scenarios.cifref.read_deposit(paths[0])
            text = p.shelxl.edited(dep.res_text, drop=p.base.scenarios.OUTPUT_ONLY | p.DROP |
                                  {'EXTI', 'TWIN', 'BASF'}, ls_cycles=cycles)
            ins = insfile.read(text)
            if any(a.part for a in ins.atoms):
                if number in REQUIRED or selected is not None:
                    raise ValueError("No eligible centre in %s: PART present" % number)
                continue
            text = p.shelxl.with_disp(text, {el: (0., 0.) for el in ins.sfac})
            r = p.base.refinement(text, dep.hkl_text)
            xs, ins = r.model.xray_structure, r.model.ins
            graph = connectivity.build(ins, xs)
            for atom in ins.atoms:
                neighbours = graph.neighbours(atom.index)
                if len(neighbours) != 3 or len(xs.site_symmetry_table().get(atom.index).matrices()) != 1:
                    continue
                if len({ins.atoms[n.index].name.upper() for n in neighbours}) != 3:
                    continue
                if len({ins.atoms[n.index].residue_number for n in neighbours}) != 1:
                    continue
                neighbours = sorted(neighbours, key=lambda n: ins.atoms[n.index].name.upper())
                refs = (connectivity.AtomRef(atom.index), *neighbours)
                value, _ = restraints.volume_and_gradient(xs, refs)
                if abs(value) > 4:
                    continue
                for offset in (0., .1):
                    yield '%s_%g' % (number, offset), p.shelxl.edited(
                        text, add=['CHIV %.6f .1 %s' % (value+offset, atom.label), 'MORE 3']), dep.hkl_text
                break
            else:
                if number in REQUIRED or selected is not None:
                    raise ValueError('No eligible centre in %s' % number)


    def main():
        ap = argparse.ArgumentParser()
        ap.add_argument('--suite', choices=['micro', 'heldout'], default='micro')
        ap.add_argument('--cycles', type=int, default=100)
        ap.add_argument('--cases', nargs='*')
        args = ap.parse_args()
        OUT.mkdir(parents=True, exist_ok=True)
        result_path = OUT / ('results-'+args.suite+'.json')
        result_path.unlink(missing_ok=True)
        selected = set(args.cases) if args.cases is not None else None
        if selected is not None and not selected:
            ap.error('--cases requires at least one case')
        results = []
        for name, text, hkl in inputs(args.cycles, args.suite, selected):
            if selected is not None and name not in selected:
                continue
            result = final.run_case(OUT, name, text, hkl, reuse=True)
            results.append(result)
        missing = (selected or set()) - {r['name'] for r in results}
        if missing:
            ap.error('Cases not executed: ' + ', '.join(sorted(missing)))
        if not results:
            ap.error('No comparisons executed')
        result_path.write_text(json.dumps(results, indent=2)+'\n')


    if __name__ == '__main__':
        main()
