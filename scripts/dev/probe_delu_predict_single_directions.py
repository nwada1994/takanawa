"""Check the stored monoclinic DELU listings against the proposed projection."""
import json
import math
from pathlib import Path
import re
import numpy as np
from cctbx import uctbx

out = Path('out/delu/directions')
import sys
name = sys.argv[1]
angles = {'alpha': (110,90,90), 'gamma': (90,90,120)}[name]
cell = uctbx.unit_cell((14, 15, 16, *angles))
O = np.array(cell.orthogonalization_matrix()).reshape(3, 3)
M = O @ np.diag(cell.reciprocal().parameters()[:3])
t2 = 3 * math.sin(math.radians(110 if name == 'alpha' else 120)) / (2 + math.sin(math.radians(110 if name == 'alpha' else 120)))
D = np.diag([math.sqrt(t2), math.sqrt(t2), 1])
pattern = re.compile(r'^\s+(-?\d+\.\d+)\s+\d+\.\d+\s+DELU\s+(C\d+)\s+(C\d+)', re.M)
observations = []
for k in range(7):
    text = (out / ('%s_%d' % (name,k)) / 't.lst').read_text(encoding='latin-1')
    observations.append({(a, b): float(v) for v, a, b in pattern.findall(text)})
data = json.loads((out / (name + '.json')).read_text())['data']
results = []
for entry in data:
    atom = entry['atom']
    pair = next(p for p in observations[0] if set(p) == {'C1', 'C%d' % atom})
    sign = 1 if pair[0] == 'C1' else -1
    e = np.array(entry['e'])
    w = M.T @ D @ e
    coeff = np.array([w[0]**2, w[1]**2, w[2]**2, 2*w[1]*w[2], 2*w[0]*w[2], 2*w[0]*w[1]])
    observed = np.array([(x[pair] - observations[0][pair]) * sign for x in observations[1:]])
    base = sign * observations[0][pair]
    prediction = 1.95 * sum(w*w)
    results.append(dict(atom=atom, base_error=base-prediction, max_coefficient_error=float(max(abs(observed-coeff))),
                        base_ok=bool(abs(base-prediction)<=0.0000501),
                        coefficients_ok=bool(all(abs(observed-coeff)<=0.0001001))))
print(json.dumps(results, indent=2))
(out / (name + '-prediction.json')).write_text(json.dumps(results, indent=2)+'\n')
