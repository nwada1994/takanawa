"""Observe a negative PART atom near a twofold axis."""
from pathlib import Path
import sys
from takanawa.dev import shelxl
import probe_restraints_survey as survey

out = Path('out/negative-part/special')
out.mkdir(parents=True, exist_ok=True)
base = survey.probe.npd_axis_ins_text(physical=True).replace('L.S. 1', 'L.S. 0\nBOND\nMORE 3')
line = next(x for x in base.splitlines() if x.startswith('SP1 '))
for name, offset, sof in [('near_11', .009, '11.0'), ('near_half', .009, '10.5'), ('exact', 0., '11.0'), ('near_default', .009, None)]:
    if len(sys.argv) > 1 and name not in sys.argv[1:]:
        continue
    fields = line.split()
    fields[2] = str(offset)
    fields[5] = sof or '11.0'
    replacement = ' '.join(fields) if sof is not None else ' '.join(fields[:5])
    d = out / name
    d.mkdir(exist_ok=True)
    continuation = '\n 0.02000 0.00000 0.00000 0.00000'
    (d / 't.ins').write_text(base.replace(line + continuation, 'PART -1\n' + replacement + (continuation if sof is not None else '') + '\nPART 0'))
    (d / 't.hkl').write_text(survey.probe.npd_axis_hkl_text())
    result = shelxl.run(d.resolve(), 't', flags=('-t1',), mem='2g', timeout=180)
    (d / 'stdout.txt').write_text(result.stdout + result.stderr)
    print(name, result.returncode, flush=True)
