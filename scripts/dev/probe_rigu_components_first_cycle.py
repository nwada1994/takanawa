"""Compare first-cycle esds and restraint statistics on held-out inputs."""
from pathlib import Path
import re

from takanawa.dev import compare, shelxl
import probe_dfix_final as final
import probe_restraint_weight_rule as synthetic
import probe_sadi_final

out = Path('out/rigu-components/first-cycle')

def su_failures(result):
    return sum(1 for item in result['failures'] if str(item.get('item', '')).upper().endswith(' SU'))

with compare.using_parameters(probe_sadi_final.checked_parameters):
    for number in ('1573263', '2023249', '2244206', '2023085'):
        source = Path('out/rigu-components/heldout/shelxl') / number
        if not (source / 't.ins').exists():
            continue
        text = (source / 't.ins').read_text(encoding='latin1')
        hkl = (source / 't.hkl').read_text(encoding='latin1')
        result = final.run_case(out, number, shelxl.edited(text, ls_cycles=1), hkl)
        print(number, 'first cycle:', len(result['failures']), 'failures,', su_failures(result), 'su', flush=True)
        control = re.sub(r'(?m)^RIGU.*\n', '', text)
        result = final.run_case(out, number + '-no-rigu', shelxl.edited(control, ls_cycles=1), hkl)
        print(number, 'first cycle without RIGU:', len(result['failures']), 'failures,', su_failures(result), 'su', flush=True)
    text, hkl = synthetic.micro_inputs(synthetic.SITES, {0: (.22, .24, .26, .04, .05, .06), 1: (.34, .16, .16, -.03, -.04, -.05)}, 20)
    text = text.replace('SFAC C', 'SFAC C N O S P CL FE')
    text = re.sub(r'(?m)^UNIT .*$', 'UNIT 12 2 2 2 2 2 2', text)
    text = re.sub(r'(?m)^C1\s+1\s+', 'C1 4 ', text)
    text = re.sub(r'(?m)^C2\s+1\s+', 'C2 3 ', text)
    text = shelxl.edited(text, ls_cycles=1, add=['MORE 3', 'BIND C1 C2', 'RIGU .004 .008 C1 C2'])
    result = final.run_case(out, 'synthetic-so', text, hkl)
    print('synthetic-so first cycle:', len(result['failures']), 'failures', flush=True)
