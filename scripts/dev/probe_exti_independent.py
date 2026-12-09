"""Compare the preselected COD validation structures through the product path."""
from pathlib import Path
from takanawa.dev import cifref, compare, shelxl
for number in ('2023100', '2023102'):
    deposit = cifref.read_deposit(Path('tests/data/cod/stage4') / (number + '.cif'))
    ins = shelxl.with_disp(shelxl.edited(deposit.res_text, drop={'ACTA'}, ls_cycles=100),
                           deposit.reference.dispersion)
    print('starting', number, flush=True)
    result = compare.compare(ins, deposit.hkl_text, Path('out/exti/independent') / number,
                             name='t', mem='2g')
    print(compare.format_comparison(result, all_rows=True), flush=True)
