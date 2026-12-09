"""Save unrestrained and DFIX/DANG-only refinement states for bitwise parity."""
import argparse
import json
from pathlib import Path
import probe_dfix_baseline as baseline
import probe_dfix_weights as p

ap = argparse.ArgumentParser()
ap.add_argument('--output', type=Path, required=True)
args = ap.parse_args()
text = p.micro()
hkl = p.data(text, dmin=1.1)
commands = {'none': [], 'dfix': ['DFIX 1.50 .02 C1 C2'],
            'dang': ['DANG 2.50 .04 C1 C3'],
            'both': ['DFIX 1.50 .02 C1 C2', 'DANG 2.50 .04 C1 C3']}
results = {}
for name, lines in commands.items():
    current = p.shelxl.edited(text, ls_cycles=10, add=lines)
    results[name] = baseline.snapshot(current, hkl, 10)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(results, sort_keys=True, indent=2)+'\n')
    print(name, results[name]['count'], flush=True)
