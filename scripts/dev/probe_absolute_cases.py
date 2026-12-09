"""Run a small set of SHELXL absolute-structure output probes."""
from pathlib import Path
from probe_twin_synth import case
from takanawa.dev import shelxl

root = Path('out/absolute').resolve()
ins, hkl = case(79, 0.0, cycles=0)
ins = ins.replace('TWIN\nBASF 0.2\n', '')
for name, text in [('noncentric', ins), ('merg3', ins.replace('HKLF 4', 'MERG 3\nHKLF 4')), ('merg4', ins.replace('HKLF 4', 'MERG 4\nHKLF 4')), ('twin', ins.replace('FVAR 1.0', 'TWIN\nBASF 0.2\nFVAR 1.0'))]:
    directory = root / name
    directory.mkdir(parents=True, exist_ok=True)
    (directory / 'x.ins').write_text(text)
    (directory / 'x.hkl').write_text(hkl)
    result = shelxl.run(directory, 'x', flags=('-t1',), mem='2g', timeout=180)
    (directory / 'stdout.txt').write_text(result.stdout + result.stderr)
    print(name, result.returncode, flush=True)
