"""Compare previously generated EXTI cases through the candidate strict path."""
from pathlib import Path
from takanawa.dev import compare
from takanawa.shelx import insfile, policy

for name in ('adjusted', 'three', 'negative', 'inversion'):
    path = Path('out/twin/exti-experiment') / name / 'shelxl'
    ins = (path / 'cmp.ins').read_text()
    hkl = (path / 'cmp.hkl').read_text()
    print(name, 'policy', policy.check(insfile.read(ins)).errors, flush=True)
    report = compare.compare(ins, hkl, Path('out/twin/exti-experiment/strict') / name, mem='2g')
    print(compare.format_comparison(report), flush=True)
