"""Compare the large-ADP first-cycle diagnostic after convergence."""
import json
from pathlib import Path
import numpy as np
import probe_dfix_final as final
import probe_dfix_weights as p
import probe_sadi_final
from takanawa.dev import compare
with compare.using_parameters(probe_sadi_final.checked_parameters):

    base = p.micro().replace('11 0.031000 0.039000 =\n 0.041000 0.004000 0.001000 0.001000',
                             '11 0.110000 0.015000 =\n 0.080000 0.012000 0.005000 0.018000')
    hkl = p.data(base, dmin=1.1)
    _, eq = p.state(base, hkl)
    base = p.base.scenarios.with_osf(base, np.sqrt(eq['k']))
    text = p.shelxl.edited(base, ls_cycles=100, add=['MORE 3', 'DAMP .7 1000000', 'DELU .0012 C2 C3'])
    out = Path('out/delu/large-final')
    out.mkdir(parents=True, exist_ok=True)
    result = final.run_case(out, 'sigma0012', text, hkl)
    (out/'result.json').write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps(result, indent=2))
