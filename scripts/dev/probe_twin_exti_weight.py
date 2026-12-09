"""Compare nonzero WGHT b using the generated extinction adjustment input."""
from pathlib import Path
from takanawa.dev import compare

p = Path('out/twin/exti-experiment/adjusted/shelxl')
ins = (p / 'cmp.ins').read_text().replace('FVAR 1.0', 'WGHT 0.05 0.5\nFVAR 1.0')
report = compare.compare(ins, (p / 'cmp.hkl').read_text(),
                         Path('out/twin/exti-experiment/weight'), mem='2g', experimental_twin=True)
print(compare.format_comparison(report), flush=True)
