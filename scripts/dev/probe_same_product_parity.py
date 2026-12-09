"""Compare output without ADP pair restraints against main 165c4f8."""
from pathlib import Path
import probe_restraints_survey as survey
from takanawa.dev import shelxl
from restraint_table_parity_runner import run

root = Path.cwd()
out = root/'out/same-order/parity'
base = survey.micro()
hkl = survey.probe.hkl_text(base, d_min=1, seed=14)
for name, commands in [('none', []), ('dfix', ['DFIX 1.6 C1 C2'])]:
    text = shelxl.edited(base, ls_cycles=1, add=commands)
    for variant, src in [('main', root/'out/same-order/main-baseline/src'), ('current', root/'src')]:
        dst = out/name/variant
        dst.mkdir(parents=True, exist_ok=True)
        (dst/'t.ins').write_text(text)
        (dst/'t.hkl').write_text(hkl)
        run(src, dst, fixed_time=True)
    for ext in ('res', 'fcf', 'lst'):
        a = (out/name/'main'/f't.{ext}').read_bytes()
        b = (out/name/'current'/f't.{ext}').read_bytes()
        print(name, ext, 'MATCH' if a == b else 'DIFF', flush=True)
        if a != b:
            raise SystemExit(1)
