"""Compare unchanged legacy input output with main."""
import os
import re
import subprocess
import sys
from pathlib import Path
from probe_afix_shapes_compare import case
from probe_afix_shapes_h import make_case

root = Path('out/afix-shapes/review-bytes').resolve()
main = Path(str(Path.home()) + '/claude/takanawa')
branch = Path.cwd()
text, hkl = case(6, 6, 'P -1', 173, .12)
htext, hhkl = make_case(False, 6, 'P -1', 173)
cases = {'rigid': (text.replace('AFIX 66', 'AFIX 6'), hkl),
         'hydrogen': (htext.replace('AFIX 66\n', ''), hhkl),
         'plain': (text.replace('AFIX 66\n', ''), hkl)}
for name, (ins, reflections) in cases.items():
    for label, source in [('main', main), ('branch', branch)]:
        dest = root / name / label
        dest.mkdir(parents=True, exist_ok=True)
        (dest / 'job.ins').write_text(ins)
        (dest / 'job.hkl').write_text(reflections)
        env = dict(os.environ, PYTHONPATH=str(source / 'src'), OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1')
        subprocess.run([sys.executable, '-c', 'from takanawa import job; job.run("job", threads=1)'], cwd=dest, env=env, check=True, stdout=subprocess.DEVNULL)
    for ext in ('res', 'lst', 'fcf'):
        def normalized(label):
            lines = (root / name / label / ('job.' + ext)).read_bytes().splitlines(keepends=True)
            return b''.join(line for line in lines if not re.search(rb'created by takanawa|started at|Date and time|Time of|seconds|[Mm]emory|[Ee]lapsed|[Tt]ime profile', line))
        print(name, ext, normalized('main') == normalized('branch'), flush=True)
