"""Compare twin LIST output in the still-guarded internal job path."""
from pathlib import Path
from probe_twin_synth import case
from takanawa import job, fcf
from takanawa.dev import fcf_check, shelxl

for code in (4, 6):
    ins, hkl = case(79, .3)
    ins = ins.replace('HKLF 4', 'LIST %d\nHKLF 4' % code)
    root = Path('out/inversion-twin/list%d' % code).resolve()
    root.mkdir(parents=True, exist_ok=True)
    (root / 't.ins').write_text(ins, encoding='latin-1')
    (root / 't.hkl').write_text(hkl, encoding='latin-1')
    shelxl.run(root, 't', flags=('-t1',), mem='2g')
    sf = (root / 't.fcf').read_text(encoding='latin-1')
    result = job.refine_files(root / 't.ins', strict=True)
    tf = fcf.write(fcf.document(result.refinement, result.refinement.model.ins, 't', code))
    (root / 'takanawa.fcf').write_text(tf, encoding='latin-1')
    rep = fcf_check.compare(sf, tf, 'list%d' % code)
    print(fcf_check.format_report(rep), flush=True)
