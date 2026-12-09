"""Audit independent SAME refinements and the original CCDC input."""
from collections import Counter
from pathlib import Path
import json
import re
import probe_dfix_final as final
import probe_dfix_weights as p
from takanawa.dev import cifref, compare, shelxl
from takanawa.shelx import insfile, build
from takanawa.restraints import compile_sadi

OUT = Path('out/same/final')

def counted_pass(reports):
    counted = [report for report in reports if report['counted']]
    return bool(counted) and all(report['passed'] for report in counted)

def run():
    import probe_sadi_final
    with compare.using_parameters(probe_sadi_final.checked_parameters):
        return run_cases()

def run_cases():
    OUT.mkdir(parents=True, exist_ok=True)
    cases = [('1567881', 'C1 > C5', 'C7', '', 100),
             ('1566848', 'C3 > C8', 'C10', '', 100),
             ('2333601', None, None, '', 0), ('2333601', None, None, '', 1)]
    reports = []
    for number, reference, target, sigma, cycles in cases:
        dep = cifref.read_deposit(next(Path('tests/data').rglob(number+'.cif')))
        if reference:
            drop = p.base.scenarios.OUTPUT_ONLY | p.DROP | {'EXTI', 'TWIN', 'BASF'}
        else:
            drop = {'ACTA', 'MORE'}
        text = shelxl.edited(dep.res_text, drop=drop, ls_cycles=cycles, add=['MORE 3'])
        dispersion = {el:(0.,0.) for el in insfile.read(text).sfac} if reference else dep.reference.dispersion
        text = shelxl.with_disp(text, dispersion)
        if reference:
            if number == '1566848':
                text = shelxl.edited(text, add=['SADI .02 C3 C4 C4 C5', 'SADI .03 C3 C4 C10 C11'])
            text, count = re.subn(r'(?im)^('+target+r'\s+)', 'SAME '+sigma+reference+'\n'+r'\1', text, count=1)
            if count != 1:
                raise RuntimeError('Target atom not found')
        name = number+'_'+str(cycles)
        result = final.run_case(OUT, name, text, dep.hkl_text, reuse=True,
                                statistics_only=cycles < 2)
        compared = sum(row.get('ok') is True and not row.get('summary') for row in result['rows'])
        payload = {'name':name, 'counted':bool(reference), 'converged':result['converged'], 'compared':compared,
                   'failures':result['failures'], 'shelxl_n':result['shelxl']['n_restraints'],
                   'takanawa_n':result['n_restraints'], 'shelxl_g':result['shelxl']['restrained_goof'],
                   'takanawa_g':result['restrained_goof'], 'shift':result['last_shift'],
                   'shelxl_shift':result['shelxl_last_shift']}
        if reference:
            lst = (OUT/'shelxl'/name/'t.lst').read_text(encoding='latin-1')
            section = lst.split('Sigma and equivalent (non)bonds for SAME, SADI and NCSY', 1)[1].split('\n\n', 1)[0]
            printed = []
            for line in section.splitlines():
                match = re.match(r'\s*(0\.\d+)\s+(.*)', line)
                if match:
                    printed.append((float(match.group(1)), frozenset(frozenset(pair) for pair in
                        re.findall(r'([A-Za-z0-9]+)\s*-\s*([A-Za-z0-9]+)', match.group(2)))))
            model = build.build(text)
            expected = [(group.sigma, frozenset(frozenset(model.ins.atoms[ref.index].name for ref in pair)
                        for pair in group.pairs)) for group in compile_sadi(model.ins, model.xray_structure)]
            payload['group_count'] = len(expected)
            payload['groups_match'] = Counter(canonical_groups(printed)) == Counter(canonical_groups(expected))
        payload['passed'] = bool(result['converged'] and compared and not result['failures'] and
                                 result['n_restraints'] > 0 and result['n_restraints']==result['shelxl']['n_restraints'] and payload.get('groups_match', True))
        reports.append(payload)
        (OUT/'results.json').write_text(json.dumps(reports,indent=2)+'\n')
        print(name,json.dumps(payload),flush=True)
    return counted_pass(reports)

def canonical_groups(groups):
    """Hash-seed independent form of (sigma, set of atom pairs) groups."""
    return [(round(sigma, 6), tuple(sorted(tuple(sorted(pair)) for pair in pairs))) for sigma, pairs in groups]

if __name__ == '__main__':
    raise SystemExit(0 if run() else 1)
