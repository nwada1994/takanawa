"""Run tuning examples with BOND to inspect constraints and special positions."""
from pathlib import Path
import io
import sys
from takanawa import job
from takanawa.dev import shelxl

sys.path.insert(0, str(Path('scripts/dev').resolve()))
import compare_eadp_exyz as source

for name in ('t_exyz_same_site', 't_riding_eadp'):
    _, factory = source.CASES[name]
    text, hkl = factory()
    text = shelxl.edited(text, add=['BOND $H'])
    for program in ('shelxl', 'takanawa'):
        root = Path('out/bond-listing/constraint') / name / program
        root.mkdir(parents=True, exist_ok=True)
        (root / 't.ins').write_text(text)
        (root / 't.hkl').write_text(hkl)
        if program == 'shelxl':
            result = shelxl.run(root.resolve(), 't', flags=('-t1',), mem='2g', timeout=300)
            print(name, program, result.returncode, flush=True)
        else:
            stream = io.StringIO()
            result = job.run(root / 't', threads=1, stream=stream)
            print(name, program, result, stream.getvalue()[-500:], flush=True)
