"""Compare one SUMP step with independently assembled normal equations."""
import json
from pathlib import Path
import re
import numpy as np
import probe_dfix_weights as p

out = Path('out/sump/weight').resolve()
out.mkdir(parents=True, exist_ok=True)
text = p.micro().replace('FVAR .8', 'FVAR .8 .6 .3').replace('11 0.025000', '21 0.025000').replace('11 0.028000', '31 0.028000')
hkl = p.data(text, dmin=1.7)
r, eq = p.state(text, hkl)
text = p.base.scenarios.with_osf(text, np.sqrt(eq['k']))
k0 = float(re.search(r'^FVAR\s+(\S+)', text, re.M)[1])**2
r, eq = p.state(text, hkl, k0)
gradients = r.free_variable_gradients()
row = np.r_[0., gradients[2] + gradients[3]]
test = p.shelxl.edited(text, ls_cycles=1, add=['MORE 3', 'DAMP .7 1000000', 'SUMP 1 .02 1 2 1 3'])
summary = p.survey.run_one(out, 'base', test, hkl)
lst = (out/'base'/'t.lst').read_text(encoding='latin-1')
printed = p.base.printed_shifts(lst)
initial = p.base.initial_values(r, np.sqrt(k0))
results = {}
for name, factor in [('Q/n',eq['Q']/eq['n']),('unit',1.),('none',0.)]:
    step, inverse = p.restrained(eq, [(row,.1,.02)],factor)
    results[name] = p.value_errors(r,.75*step,printed,initial)
print(json.dumps(dict(n=eq['n'],Q=eq['Q'],summary=summary,results=results),indent=2))
(out/'results.json').write_text(json.dumps(dict(n=eq['n'],Q=eq['Q'],summary=summary,results=results),indent=2)+'\n')
