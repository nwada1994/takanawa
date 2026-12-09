"""Control for the tuning P1 origin and uncertainty differences."""
from pathlib import Path
from takanawa.dev import compare
root=Path('out/exti/synthetic/p114/takanawa')
ins=(root/'t.ins').read_text(encoding='latin-1').replace('EXTI .02\n','')
hkl=(root/'t.hkl').read_text(encoding='latin-1')
result=compare.compare(ins,hkl,'out/exti/p1-control',name='t',mem='2g')
print(compare.format_comparison(result,all_rows=True),flush=True)
