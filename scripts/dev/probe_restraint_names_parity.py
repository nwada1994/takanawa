"""Snapshot COD refinements with each source tree and compare them exactly.

The input directory is pytest's retained --basetemp for test_cod.py. Its
takanawa inputs already contain the common DISP used in the SHELXL comparison.
Run this script with each tree on PYTHONPATH, then use --compare on the two
snapshot directories. No additional SHELXL process is needed.
"""
from __future__ import annotations

import argparse
from dataclasses import asdict
import io
import hashlib
import json
import os
from pathlib import Path
import re
import shutil

for key in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS'):
    os.environ[key] = '1'

from takanawa import job
from takanawa.dev import compare


def snapshot(inputs, output):
    output.mkdir(parents=True, exist_ok=True)
    names = []
    for directory in sorted(inputs.iterdir()):
        if directory.is_symlink() or not directory.is_dir():
            continue
        for ins in sorted((directory/'takanawa').glob('*.ins')):
            name = ins.stem
            if name in names:
                raise RuntimeError('Duplicate structure: '+name)
            names.append(name)
            target = output/name
            target.mkdir(parents=True, exist_ok=True)
            for suffix in ('.ins', '.hkl'):
                shutil.copyfile(ins.with_suffix(suffix), target/(name+suffix))
            result = job.refine_files(target/(name+'.ins'), strict=True)
            if len(result.cycles) != 10:
                raise RuntimeError('Expected ten refinement cycles: '+name)
            state = dict(final=asdict(result.final), fvar=result.fvar,
                         su=compare.takanawa_su(result.refinement))
            (target/'state.json').write_text(json.dumps(state, sort_keys=True, indent=2)+'\n')
            (target/(name+'.fcf')).write_text(job._fcf_text(result, name), encoding='latin-1')
            with io.StringIO() as stream:
                listing = job.Listing(target/(name+'.lst'), stream)
                try:
                    job._final(listing, result)
                finally:
                    listing.close()
            print(name, 'snapshotted', flush=True)
    if not names:
        raise RuntimeError('No retained COD inputs: '+str(inputs))
    (output/'manifest.json').write_text(json.dumps(names, indent=2)+'\n')


def verify(first, second):
    names = json.loads((first/'manifest.json').read_text())
    if names != json.loads((second/'manifest.json').read_text()):
        raise AssertionError('Structure manifests differ')
    rows = []
    inputs = []
    for name in names:
        for suffix in ('.ins', '.hkl'):
            hashes = [hashlib.sha256((root/name/(name+suffix)).read_bytes()).hexdigest()
                      for root in (first, second)]
            inputs.append(dict(structure=name, file=name+suffix, sha256=hashes,
                               identical=hashes[0] == hashes[1]))
    (first/'input-parity.json').write_text(json.dumps(inputs, indent=2)+'\n')
    if not all(row['identical'] for row in inputs):
        raise AssertionError('Refinement input hashes differ')
    for name in names:
        for filename in ('state.json', name+'.res', name+'.fcf', name+'.lst'):
            values = [(root/name/filename).read_bytes() for root in (first, second)]
            if filename.endswith('.res'):
                # Only the writer's creation clock differs between these runs.
                values = [re.sub(rb'^    created by takanawa [^\r\n]+$',
                                 b'    created by takanawa <clock>', value,
                                 flags=re.M) for value in values]
            identical = values[0] == values[1]
            rows.append(dict(structure=name, file=filename, identical=identical))
    print(json.dumps(rows, indent=2))
    (first/'parity.json').write_text(json.dumps(rows, indent=2)+'\n')
    if not all(row['identical'] for row in rows):
        raise AssertionError('Refinement snapshots differ')
    print(len(names), 'structures,', len(rows), 'matching artifacts')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('first', type=Path)
    parser.add_argument('second', type=Path)
    parser.add_argument('--compare', action='store_true')
    args = parser.parse_args()
    if args.compare:
        verify(args.first, args.second)
    else:
        snapshot(args.first, args.second)


if __name__ == '__main__':
    main()
