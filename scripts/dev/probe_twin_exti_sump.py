"""Compare adjustment inputs with EXTI and SUMP references to twin fractions."""
from pathlib import Path
from takanawa.dev import compare

for name, instruction in [('adjusted', 'SUMP 0.3 0.05 1 2'),
                          ('three', 'SUMP 0.45 0.1 1 2 1 3')]:
    path = Path('out/twin/exti-experiment') / name / 'shelxl'
    ins = (path / 'cmp.ins').read_text().replace('TWIN ', instruction + '\nTWIN ')
    report = compare.compare(ins, (path / 'cmp.hkl').read_text(),
                             Path('out/twin/exti-experiment/sump') / name,
                             mem='2g', experimental_twin=True)
    print(name, compare.format_comparison(report), flush=True)
