"""Compare a pre-final-cycle uncertainty hypothesis on synthetic structures."""
from pathlib import Path
import subprocess
import sys

from probe_twin_synth import case
from takanawa.dev import shelxl

root = Path('out/absolute/before')
for seed, cycles in ((79, 2), (73, 2), (79, 5), (73, 5)):
    ins, hkl = case(seed, 0, cycles=cycles)
    ins = ins.replace('TWIN\nBASF 0.2\n', '')
    path = root / ('s%d_c%d' % (seed, cycles))
    path.mkdir(parents=True, exist_ok=True)
    (path/'x.ins').write_text(ins)
    (path/'x.hkl').write_text(hkl)
    previous = ins.replace('L.S. %d' % cycles, 'L.S. %d' % (cycles - 1))
    (path/'prev.ins').write_text(previous)
    (path/'prev.hkl').write_text(hkl)
    result = shelxl.run(path.resolve(), 'x', flags=('-t1',), mem='2g', timeout=180)
    print(seed, cycles, result.returncode, flush=True)
    print('\n'.join(l for l in (path/'x.lst').read_text().splitlines() if 'Flack x' in l), flush=True)
    for filename in ('prev.ins', 'x.ins'):
        output = subprocess.run([sys.executable, 'scripts/dev/probe_absolute_fit.py', str(path/filename)], capture_output=True, text=True, check=True)
        print(filename, '\n'.join(l for l in output.stdout.splitlines() if l.startswith('shelx ') or 'classical residual su' in l), flush=True)
