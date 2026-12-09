"""Check tuning LIST 4 and 6 after converged extinction refinement."""
from pathlib import Path
from dataclasses import asdict
import json
from takanawa import job
from takanawa.dev import shelxl, fcf_check
root = Path('out/exti/fcf')
base = Path('out/exti/compare/t.ins').read_text(encoding='latin-1')
hkl = Path('out/exti/compare/t.hkl').read_text(encoding='latin-1')
for code in (4, 6):
    d = root / str(code); d.mkdir(parents=True, exist_ok=True)
    ins = base.replace('EXTI .02', 'LIST %d\nEXTI .02' % code)
    (d/'t.ins').write_text(ins, encoding='latin-1'); (d/'t.hkl').write_text(hkl, encoding='latin-1')
    x = shelxl.run(d, 't', flags=('-t1',), mem='2g', timeout=180)
    if x.returncode: raise RuntimeError(x.stdout+x.stderr)
    tk = job.refine_files(d/'t.ins', res_path=d/'tk.res', strict=False)
    text = job._fcf_text(tk, 't'); (d/'tk.fcf').write_text(text, encoding='latin-1')
    report = fcf_check.compare((d/'t.fcf').read_text(encoding='latin-1'), text)
    print(json.dumps(asdict(report)), flush=True)
