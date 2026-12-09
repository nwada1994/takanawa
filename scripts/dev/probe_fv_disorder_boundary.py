"""Probe the effect of zeroing the complementary atom and UNIT on SHELXL."""
from pathlib import Path
import re
from takanawa.dev import shelxl
ROOT = Path(str(Path.home()) + '/claude/takanawa/.claude/worktrees/sump/out/sump/candidates/shelxl/2023204_control')
OUT = Path('out/fv-disorder')
text = (ROOT/'t.ins').read_text(encoding='latin-1')
hkl = (ROOT/'t.hkl').read_text(encoding='latin-1')
variants = {'zero_complement': re.sub(r'^(ZQ1\s+\S+\s+\S+\s+\S+\s+\S+) -21', r'\1 10', text, flags=re.M),
            'unit_changed': re.sub(r'^UNIT .*$', 'UNIT 1 1 1 1 1', text, flags=re.M)}
for name, content in variants.items():
    path = OUT/name
    path.mkdir(parents=True,exist_ok=True)
    (path/'t.ins').write_text(content,encoding='latin-1')
    (path/'t.hkl').write_text(hkl,encoding='latin-1')
    proc = shelxl.run(path, 't', flags=['-t1'], mem='2g', timeout=600)
    (path/'stdout.txt').write_text(proc.stdout+'\n'+proc.stderr)
    if proc.returncode or not (path/'t.lst').exists():
        raise RuntimeError((name,proc.returncode,proc.stdout,proc.stderr))
    print(name, shelxl.read_listing((path/'t.lst').read_text(encoding='latin-1')), flush=True)
