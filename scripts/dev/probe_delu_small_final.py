"""Compare small-sigma synthetic DELU refinements after convergence."""
import json
from pathlib import Path
import numpy as np
import probe_dfix_final as final
import probe_dfix_weights as p
import probe_sadi_final
from takanawa.dev import compare
with compare.using_parameters(probe_sadi_final.checked_parameters):

    base = p.micro()
    hkl = p.data(base, dmin=1.1)
    _, eq = p.state(base, hkl)
    base = p.base.scenarios.with_osf(base, np.sqrt(eq['k']))
    out = Path('out/delu/small-final')
    out.mkdir(parents=True, exist_ok=True)
    for sigma in ('0', '.0008', '.0012'):
        text = p.shelxl.edited(base, ls_cycles=100,
                              add=['MORE 3', 'DELU '+sigma+' C2 C3'])
        name = 'sigma' + sigma.replace('.', 'p')
        result = final.run_case(out, name, text, hkl, reuse=True)
        (out/(name+'.json')).write_text(json.dumps(result, indent=2)+'\n')
