"""Snapshot unchanged DFIX comparison inputs, including mixed legacy restraints."""
import argparse
import json
from pathlib import Path
import probe_dfix_baseline as baseline

ap = argparse.ArgumentParser()
ap.add_argument('--output', type=Path, required=True)
ap.add_argument('--cases', nargs='+', required=True)
args = ap.parse_args()
results = {}
for name, text, hkl in baseline.inputs(True):
    if name not in args.cases:
        continue
    results[name] = baseline.snapshot(text, hkl, 10)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(results, indent=2)+'\n')
    row = results[name]
    print(name, row['count'], row['stats']['wr2'], row['restrained_goof'], flush=True)
