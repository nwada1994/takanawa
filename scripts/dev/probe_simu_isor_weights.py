"""First-cycle paired-sigma controls for SIMU and ISOR."""
from pathlib import Path
import json
import probe_restraint_weight_rule as p

u = {0: (.22, .24, .26, .04, .05, .06), 1: (.34, .16, .16, -.03, -.04, -.05)}
text, hkl = p.micro_inputs(p.SITES, u, 20)
out = Path('out/simu-isor/weights')
for cmd, atoms in [('SIMU', ['C1', 'C2']), ('ISOR', ['C2'])]:
    for kind, sigma in [('small', .0001), ('large', .0002), ('control', .003)]:
        def line(s):
            return f'{cmd} {s} {s} ' + ' '.join(atoms)
        p.run(out, f'{cmd}_{kind}', text, hkl, line, sigma, False)
    a = p.base.printed_shifts((out / f'{cmd}_small/t.lst').read_text(encoding='latin-1'))
    for kind in ('large', 'control'):
        b = p.base.printed_shifts((out / f'{cmd}_{kind}/t.lst').read_text(encoding='latin-1'))
        print(cmd, kind, json.dumps(p.compare(a, b, atoms)), flush=True)
