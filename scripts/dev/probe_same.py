"""Observe SHELXL SAME groups on synthetic structures; outputs remain under out/."""
from pathlib import Path
import json
import re
import numpy as np
import probe_restraint_weight_rule as weight
import probe_restraints_survey as survey
from takanawa.dev import shelxl

OUT = Path('out/same/observations')
CASES = {
    'explicit': ('SAME .02 .04 C1 C2 C3', 'C4'),
    'range': ('SAME .02 .04 C1 > C3', 'C4'),
    'backwards': ('SAME .02 .04 C3 < C1', 'C4'),
    'default': ('SAME C1 > C3', 'C4'),
    'one_sigma': ('SAME .03 C1 > C3', 'C4'),
    'defs': ('DEFS .03\nSAME C1 > C3', 'C4'),
    'chain': ('SAME .02 .04 C1 > C3', 'C4'),
    'chain_one_sigma': ('SAME .03 C1 > C3', 'C4'),
    'chain_defs': ('DEFS .03\nSAME C1 > C3', 'C4'),
    'chain_free_ref': ('FREE C1 C2\nSAME .02 .04 C1 > C3', 'C4'),
    'chain_free_target': ('FREE C4 C5\nSAME .02 .04 C1 > C3', 'C4'),
    'chain_free_last': ('FREE C5 C6\nSAME .02 .04 C1 > C3', 'C4'),
    'chain_bind_ref': ('FREE C1 C2\nFREE C2 C3\nSAME .02 .04 C1 > C3', 'C4'),
    'chain_zero': ('SAME 0 0 C1 > C3', 'C4'),
    'chain_negative': ('SAME -.02 -.04 C1 > C3', 'C4'),
    'chain_small': ('SAME .00001 .00002 C1 > C3', 'C4'),
    'chain_free_mid_rebind': ('FREE C4 C5\nBIND C4 C6\nSAME .02 .04 C1 > C3', 'C4'),
    'chain_s1_zero': ('SAME 0 .04 C1 > C3', 'C4'),
    'chain_s2_zero': ('SAME .02 0 C1 > C3', 'C4'),
    'chain_s1_negative': ('SAME -.02 .04 C1 > C3', 'C4'),
    'chain_s2_negative': ('SAME .02 -.04 C1 > C3', 'C4'),
    'chain_sadi': ('SADI .02 C1 C2 C2 C3\nSAME .02 .04 C1 > C3', 'C4'),
    'component_first_isolated': ('FREE C5 C6\nSAME .02 .04 C1 > C4', 'C5'),
    'component': ('SAME .02 .04 C1 > C4', 'C5'),
    'weight_a': ('SAME .0005 .001 C1 C2', 'C4'),
    'weight_b': ('SAME .001 .002 C1 C2', 'C4'),
    'short': ('SAME C1 > C3', 'C5'),
    'overlap_sadi': ('SADI .02 C1 C2 C4 C5\nSAME .02 .04 C1 > C3', 'C4'),
}

def main():
    text, hkl = weight.micro_inputs(survey.SITES, None, 1)
    OUT.mkdir(parents=True, exist_ok=True)
    results = {}
    for name, (instruction, before) in CASES.items():
        case_text = text
        case_hkl = hkl
        if name.startswith('chain'):
            sites = np.array([(2, 2, 2), (3.4, 2, 2), (4.7, 2.5, 2),
                              (8, 7, 6), (9.45, 7, 6), (10.8, 7.55, 6)])
            case_text, case_hkl = weight.micro_inputs(sites, None, 1)
        if name.startswith('component'):
            sites = np.array([(2, 2, 2), (3.4, 2, 2), (2, 6, 2), (3.4, 6, 2),
                              (7, 2, 6), (8.4, 2, 6), (7, 6, 6), (8.4, 6, 6)])
            case_text, case_hkl = weight.micro_inputs(sites, None, 1)
            case_text = case_text.replace('UNIT 12', 'UNIT 16')
        current = shelxl.edited(case_text, ls_cycles=1 if name.startswith('weight_') else 0, add=['MORE 3'])
        current = re.sub(r'(?m)^' + before + r' ', instruction + '\n' + before + ' ', current, count=1)
        try:
            result = survey.run_one(OUT, name, current, case_hkl, True)
            lst = (OUT/name/'t.lst').read_text(encoding='latin-1')
            section = lst.split('Sigma and equivalent (non)bonds for SAME, SADI and NCSY', 1)
            result['groups'] = section[1].split('\n\n', 2)[0:2] if len(section)>1 else []
        except Exception as exc:
            result = {'error': str(exc)}
        results[name] = result
        (OUT/'results.json').write_text(json.dumps(results, indent=2)+'\n')
        print(name, result, flush=True)

if __name__ == '__main__':
    main()
