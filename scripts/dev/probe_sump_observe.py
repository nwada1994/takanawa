"""Observe bounded SUMP variants with sequential locked SHELXL runs."""
from pathlib import Path
import json
import re
import probe_restraints_survey as survey
from takanawa.dev import shelxl

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / 'out/sump/observe'
BASE = survey.micro().replace('FVAR .8', 'FVAR .8 .6 .3 .2').replace('C1 1', 'PART 1 21\nC1 1').replace('C2 1', 'PART 2 31\nC2 1').replace('C3 1', 'PART 0\nC3 1')
CASES = {
    'base': 'SUMP 1 .01 1 2 1 3',
    'negative': 'SUMP -.2 .05 -2 2 1 3',
    'duplicate': 'SUMP 1 .01 1 2 1 2 1 3',
    'osf': 'SUMP 1 .01 1 1 1 2',
    'missing': 'SUMP 1 .01 1 2 1 9',
    'unused': 'SUMP .7 .01 1 2 1 4',
    'zero_sigma': 'SUMP 1 0 1 2 1 3',
    'negative_sigma': 'SUMP 1 -.01 1 2 1 3',
    'small_sigma': 'SUMP 1 .000001 1 2 1 3',
    'omitted_sigma': 'SUMP 1 1 2 1 3',
    'defs': 'DEFS .2 .3 .4 .5\nSUMP 1 .01 1 2 1 3',
    'multiple': 'SUMP 1 .01 1 2 1 3\nSUMP .8 .02 1 2 1 4',
    'outside': 'SUMP 3 .01 1 2 1 3',
    'ls0': 'SUMP 1 .01 1 2 1 3',
    'more0': 'SUMP 1 .01 1 2 1 3',
}

def main():
    OUT.mkdir(parents=True, exist_ok=True)
    hkl = survey.probe.hkl_text(survey.micro(), d_min=1.0, seed=14)
    for name, instruction in CASES.items():
        d = OUT / name
        d.mkdir(exist_ok=True)
        text = shelxl.edited(BASE, ls_cycles=0 if name == 'ls0' else 1,
                             add=[instruction, 'MORE 0' if name == 'more0' else 'MORE 3'])
        (d/'t.ins').write_text(text, encoding='latin-1')
        (d/'t.hkl').write_text(hkl, encoding='latin-1')
        result = shelxl.run(d, 't', flags=('-t1',), mem='2g', timeout=240)
        (d/'stdout.txt').write_text(result.stdout + result.stderr)
        lst = (d/'t.lst').read_text(encoding='latin-1') if (d/'t.lst').exists() else ''
        res = (d/'t.res').read_text(encoding='latin-1') if (d/'t.res').exists() else ''
        parsed = shelxl.read_listing(lst)
        row = {'case': name, 'exit': result.returncode, 'errors': parsed.errors,
               'n_restraints': parsed.n_restraints, 'goof': parsed.goof,
               'restrained_goof': parsed.restrained_goof,
               'fvar': re.findall(r'^FVAR.*$', res, re.M),
               'finished': 'Total elapsed time:' in lst}
        (d/'summary.json').write_text(json.dumps(row, indent=2)+'\n')
        print(json.dumps(row), flush=True)
        if result.returncode: raise RuntimeError('launcher failed')

if __name__ == '__main__': main()
