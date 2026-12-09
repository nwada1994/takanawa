"""Compare COD 2020000 with its original riding groups intact."""
from pathlib import Path
from takanawa.dev import compare
import compare_eadp_exyz as cases

out = Path('out/negative-part/cod2020000')
ins, hkl = cases._cod('stage3/2020000.cif', cycles=15)
result = compare.compare(ins, hkl, out, mem='2g')
(out / 'comparison.md').write_text(compare.format_comparison(result, all_rows=False))
print(cases.summary('cod2020000', result), flush=True)
