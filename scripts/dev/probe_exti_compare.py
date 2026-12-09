"""Compare a synthetic EXTI refinement while the command remains guarded."""
from pathlib import Path
import json
import math

from cctbx import xray
from takanawa.dev import shelxl
from takanawa.refine import Refinement
import probe_i28_scale as probe
import probe_restraints_survey as survey

root = Path('out/exti/compare').resolve()
root.mkdir(parents=True, exist_ok=True)
base = survey.micro().replace('L.S. 1', 'L.S. 40')
hkl = survey.probe.hkl_text(base, d_min=1.0, seed=14)
lines = []
for line in hkl.splitlines():
    try:
        h, k, l = (int(line[i:i+4]) for i in (0, 4, 8))
        intensity, sigma = float(line[12:20]), float(line[20:28])
        s = .71073 * math.sqrt((h/14)**2 + (k/15)**2 + (l/16)**2) / 2
        sin2 = 2 * s * math.sqrt(max(0, 1-s*s))
        intensity /= math.sqrt(1 + .00001 * max(intensity, 0) / sin2) if sin2 else 1
        lines.append(f'{h:4d}{k:4d}{l:4d}{intensity:8.2f}{sigma:8.2f}')
    except ValueError:
        lines.append(line)
hkl = '\n'.join(lines) + '\n'
ins = base.replace('FVAR .8', 'EXTI .02\nFVAR .8')
(root / 't.ins').write_text(ins, encoding='latin-1')
(root / 't.hkl').write_text(hkl, encoding='latin-1')
r = probe.refinement(base, hkl)
ext = xray.shelx_extinction_correction(r.model.xray_structure.unit_cell(), r.model.wavelength, .02)
ext.grad = True
r = Refinement(r.model, r.fo_sq, extinction=ext, may_parallelise=False)
for n in range(40):
    cycle = r.cycle()
    print('cycle', n + 1, 'exti', ext.value, 'max', cycle.max_shift_over_su, flush=True)
final = r.evaluate()
r.build_covariance()
variance = r.ls.covariance_matrix().matrix_packed_u_diagonal()[ext.grad_index]
uncertainty = math.sqrt(variance) * r.su_scale()
result = shelxl.run(root, 't', flags=('-t1',), mem='2g', timeout=180)
(root / 'stdout.txt').write_text(result.stdout + result.stderr)
lst = shelxl.read_listing((root / 't.lst').read_text(encoding='latin-1'))
summary = {'takanawa_exti': ext.value, 'takanawa_exti_su': uncertainty,
           'takanawa_n_parameters': r.n_parameters, 'takanawa_wr2': final.wr2,
           'shelxl_parameters': lst.parameters, 'shelxl_wr2': lst.wr2,
           'shelxl_n_parameters': lst.n_parameters, 'returncode': result.returncode}
(root / 'result.json').write_text(json.dumps(summary, indent=2) + '\n')
print(json.dumps(summary, indent=2), flush=True)
