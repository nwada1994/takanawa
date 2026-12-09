"""Run stage 4 instruction probes with SHELXL; outputs stay under out/."""
from pathlib import Path
import json
import sys
from takanawa.dev import shelxl
import probe_restraints_survey as survey

root = Path(__file__).resolve().parents[2]
out = root / 'out/stage4-survey/cases'
base = survey.micro().replace('L.S. 1', 'L.S. 1\nLIST 4')
hkl = survey.probe.hkl_text(survey.micro(), d_min=1.0, seed=14)
cases = {
    'base': '', 'exti_empty': 'EXTI', 'exti_zero': 'EXTI 0',
    'exti_negative': 'EXTI -0.1', 'exti_positive': 'EXTI 0.1',
    'swat_empty': 'SWAT', 'swat_values': 'SWAT 0.1 2',
    'both': 'EXTI 0.1\nSWAT 0.1 2', 'twin_only': 'TWIN',
    'twin_basf': 'TWIN\nBASF 0.2',
    'twin_axis': 'TWIN -1 0 0 0 1 0 0 0 -1 2\nBASF 0.2',
    'twin_negative': 'TWIN -1 0 0 0 1 0 0 0 -1 -4\nBASF 0.1 0.2 0.3',
    'twin_bad_basf': 'TWIN -1 0 0 0 1 0 0 0 -1 2\nBASF 0.1 0.2',
    'basf_only': 'BASF 0.2',
    'twin_sump': 'TWIN -1 0 0 0 1 0 0 0 -1 -4\nBASF 0.1 0.2 0.3\nSUMP 0.5 0.01 1 1 1 2',
}
for name in sys.argv[1:] or cases:
    directory = out / name
    directory.mkdir(parents=True, exist_ok=True)
    ins = base.replace('FVAR .8', cases[name] + '\nFVAR .8')
    (directory / 't.ins').write_text(ins, encoding='latin-1')
    (directory / 't.hkl').write_text(hkl, encoding='latin-1')
    result = shelxl.run(directory.resolve(), 't', flags=('-t1',), mem='2g', timeout=180)
    (directory / 'stdout.txt').write_text(result.stdout + result.stderr)
    lst = (directory / 't.lst').read_text(encoding='latin-1') if (directory / 't.lst').exists() else ''
    print(json.dumps({'case': name, 'returncode': result.returncode, 'errors': shelxl.read_listing(lst).errors}), flush=True)
