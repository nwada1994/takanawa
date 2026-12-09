"""Converged FLAT comparisons against SHELXL; runs are sequential."""
import argparse
import json
import shutil
from pathlib import Path
import numpy as np
import probe_dfix_weights as p
import probe_dfix_final as final
import probe_sadi_final  # install parameter completeness checks
from takanawa.dev import compare
with compare.using_parameters(probe_sadi_final.checked_parameters):
    from takanawa.shelx import insfile
    from itertools import combinations

    OUT = Path('out/flat/final')
    MICRO_CANDIDATES = {'nonpolar_m2_n6', 'nonpolar_m3_n6'}
    MICRO_REQUIRED = {f'{group}_m{merg}_{name}'
                      for group, merg in [('centric', 2), ('nonpolar', 2), ('nonpolar', 3)]
                      for name in ('n4', 'n5', 'n6', 'defs')} - MICRO_CANDIDATES
    MICRO_REQUIRED |= {'centric_n7', 'centric_n8', 'centric_residue', 'centric_all_res', 'centric_range', 'centric_eqiv'}
    HELDOUT_REQUIRED = {'1566848', '1567881', '1570100', '1569379', '2023204', '2023294'}

    def inputs(cycles):
        for group, merg in [('centric',2), ('nonpolar',2), ('nonpolar',3)]:
            text = p.micro(group,merg)
            hkl = p.data(text,dmin=1.1)
            r,eq = p.state(text,hkl)
            text = p.base.scenarios.with_osf(text,np.sqrt(eq['k']))
            for name,command in [('n4','FLAT .1 C1 C2 C3 C4'),('n5','FLAT .1 C1 C2 C3 C4 C5'),('n6','FLAT .1 C5 C3 C1 C4 C2 C6'),('defs','DEFS .03 .2\nFLAT C1 C2 C3 C4 C5')]:
                yield '%s_m%d_%s' % (group,merg,name), p.shelxl.edited(text,ls_cycles=cycles,add=command.splitlines()+['MORE 3']),hkl



        # Additional synthetic inputs use their own generated observations.
        for name, transform, commands in [
            ('n7', lambda t: t.replace('UNIT 12', 'UNIT 14').replace('HKLF 4', 'C7 1 .190 .210 .126 11 .04\nHKLF 4'), ['FLAT .1 C1 C2 C3 C4 C5 C7 C6']),
            ('n8', lambda t: t.replace('UNIT 12', 'UNIT 16').replace('HKLF 4', 'C7 1 .190 .210 .126 11 .04\nC8 1 .320 .250 .127 11 .04\nHKLF 4'), ['FLAT .1 C1 C2 C3 C4 C5 C7 C8 C6']),
            ('residue', lambda t: t.replace('C1 1', 'RESI 1 LIG\nC1 1'), ['FLAT_LIG .1 C1 C2 C3 C4 C5']),
            ('all_res', lambda t: t.replace('C1 1', 'RESI 1 LIG\nC1 1'), ['FLAT_* .1 C1 C2 C3 C4 C5']),
            ('range', lambda t: t, ['FLAT .1 C1 > C5']),
            ('eqiv', lambda t: t.replace('C4 1 0.392857143 0.206666667 0.125000000', 'C4 1 0.607142857 0.793333333 0.875000000'), ['EQIV $1 1-x,1-y,1-z', 'FLAT .1 C1 C2 C3 C4_$1 C5']),
        ]:
            text = transform(p.micro())
            hkl = p.data(text,dmin=1.1)
            r,eq = p.state(text,hkl)
            text = p.base.scenarios.with_osf(text,np.sqrt(eq['k']))
            text = p.shelxl.edited(text,ls_cycles=cycles,add=commands+['MORE 3'])
            yield 'centric_'+name, text, hkl

    def heldout(cycles, selected):
        required = ('1566848','1567881','1570100','1569379','2023204','2023294')
        for number in required:
            if selected and number not in selected: continue
            paths = list(Path('tests/data/cod').rglob(number+'.cif'))
            if len(paths) != 1: raise RuntimeError('Missing or ambiguous CIF '+number)
            dep = p.base.scenarios.cifref.read_deposit(paths[0])
            text = p.shelxl.edited(dep.res_text,drop=p.base.scenarios.OUTPUT_ONLY | p.DROP | {'EXTI','TWIN','BASF'},ls_cycles=cycles)
            ins = insfile.read(text)
            if any(a.part for a in ins.atoms): raise RuntimeError('PART in '+number)
            text = p.shelxl.with_disp(text,{el:(0.,0.) for el in ins.sfac})
            r = p.base.refinement(text,dep.hkl_text)
            xs, atoms = r.model.xray_structure, r.model.ins.atoms
            orth = np.array(xs.unit_cell().orthogonalization_matrix()).reshape(3,3)
            xyz = np.array(xs.sites_frac()) @ orth.T
            eligible = [a.index for a in atoms if a.element.upper() in ('C','N') and len(xs.site_symmetry_table().get(a.index).matrices()) == 1]
            graph = {i: [j for j in eligible if j != i and atoms[i].residue_number == atoms[j].residue_number and 1.15 < np.linalg.norm(xyz[i]-xyz[j]) < 1.55] for i in eligible}
            cycles_found = set()
            def walk(path):
                if len(path) == 6:
                    if path[0] in graph[path[-1]]: cycles_found.add(tuple(sorted(path)))
                    return
                for j in graph[path[-1]]:
                    if j > path[0] and j not in path: walk(path+[j])
            for i in eligible: walk([i])
            candidates = []
            for ring in cycles_found:
                pts=xyz[list(ring)]
                rms=float(np.linalg.svd(pts-pts.mean(axis=0),compute_uv=False)[-1]/np.sqrt(6))
                if rms < .1: candidates.append((rms,ring))
            if not candidates: raise RuntimeError('No planar six-member C/N ring in '+number)
            rms,ring=min(candidates)
            labels=[atoms[i].label for i in ring]
            print(number,'ring',labels,'rms',rms,flush=True)
            text=p.shelxl.edited(text,add=['FLAT .1 '+' '.join(labels),'MORE 3'])
            yield number,text,dep.hkl_text

    def main():
        ap=argparse.ArgumentParser()
        ap.add_argument('--cycles',type=int,default=100)
        ap.add_argument('--cases',nargs='+')
        ap.add_argument('--suite',choices=['micro','heldout'],default='micro')
        args=ap.parse_args()
        OUT.mkdir(parents=True,exist_ok=True)
        path=OUT/('results-'+args.suite+'.json')
        path.unlink(missing_ok=True)
        selected=set(args.cases) if args.cases else None
        results=[]
        for name,text,hkl in (inputs(args.cycles) if args.suite == 'micro' else heldout(args.cycles,selected)):
            if selected is not None and name not in selected: continue
            target = OUT/'takanawa'/name
            if target.exists(): shutil.rmtree(target)
            result = final.run_case(OUT,name,text,hkl,reuse=False)
            results.append(result)
            path.write_text(json.dumps(results,indent=2)+'\n')
            if args.suite == 'heldout' and result['converged'] and result['failures']:
                raise SystemExit('Converged held-out comparison failed: '+name)
        required = selected if selected is not None else (MICRO_REQUIRED if args.suite == 'micro' else HELDOUT_REQUIRED)
        missing=required-{r['name'] for r in results}
        if missing or not results: raise SystemExit('Missing cases: '+str(missing))
        for result in results:
            if result['name'] in required and (result['failures'] or not result['converged']):
                raise SystemExit('Required comparison failed or not converged: '+result['name'])
            if result['converged'] and result['failures']:
                raise SystemExit('Converged comparison failed: '+result['name'])

    if __name__ == '__main__': main()
