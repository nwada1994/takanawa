"""Probe additional SUMP values and listing thresholds sequentially (SHELXL).

outside_only (`SUMP 2 .01 1 4`, deviation 1.8) and negative_only (`SUMP -1 .01 1 4`, deviation 1.2)
have a deviation of 1 or more: shelxl weights such a row in the normal equations with
sigma_eff = max(sigma', |deviation|/100) (docs/findings/sump.md, "SUMP with a deviation of 1 or
more"), and takanawa follows that rule.  The saved shelxl output is the evidence.  The same inputs
are also run in takanawa (<case>/takanawa/); the run must finish (a .res, no stop line in the
.lst), and the probe fails if it does not.  The output of takanawa from before the rule (a refusal
with the deviation error) is not kept here.
"""
from pathlib import Path
import json
import re
import probe_sump_observe as base
from takanawa import job
from takanawa.dev import shelxl

OUT = base.ROOT / 'out/sump/extra'
TAKANAWA_RUNS = ('outside_only', 'negative_only')
CASES = {
    'outside_only': ('SUMP 2 .01 1 4', 3, 'MORE 3'),
    'negative_only': ('SUMP -1 .01 1 4', 3, 'MORE 3'),
    'negative_sof': ('SUMP 1 .01 1 2 1 3', 1, 'MORE 3'),
    'threshold_small': ('SUMP .91 .01 1 2 1 3', 0, 'MORE 0'),
    'threshold_large': ('SUMP .93 .01 1 2 1 3', 0, 'MORE 0'),
    'duplicate': ('SUMP 1 .01 1 2 1 2 1 3', 1, 'MORE 3'),
    'combined': ('SUMP 1 .01 2 2 1 3', 1, 'MORE 3'),
}

def main():
    OUT.mkdir(parents=True, exist_ok=True)
    hkl = base.survey.probe.hkl_text(base.survey.micro(), d_min=1.0, seed=14)
    for name, (instruction, cycles, more) in CASES.items():
        d = OUT / name
        d.mkdir(exist_ok=True)
        model = base.BASE.replace('PART 1 21', 'PART 1 -21') if name == 'negative_sof' else base.BASE
        text = shelxl.edited(model, ls_cycles=cycles, add=[instruction, more])
        (d / 't.ins').write_text(text, encoding='latin-1')
        (d / 't.hkl').write_text(hkl, encoding='latin-1')
        result = shelxl.run(d, 't', flags=('-t1',), mem='2g', timeout=240)
        (d / 'stdout.txt').write_text(result.stdout + result.stderr)
        lst = (d / 't.lst').read_text(encoding='latin-1') if (d / 't.lst').exists() else ''
        res = (d / 't.res').read_text(encoding='latin-1') if (d / 't.res').exists() else ''
        parsed = shelxl.read_listing(lst)
        row = {'case': name, 'exit': result.returncode, 'errors': parsed.errors,
               'n_restraints': parsed.n_restraints, 'fvar': re.findall(r'^FVAR.*$', res, re.M),
               'finished': 'Total elapsed time:' in lst}
        if name in TAKANAWA_RUNS:
            t = d / 'takanawa'
            t.mkdir(exist_ok=True)
            for ext in ('ins', 'hkl'):
                (t / ('t.' + ext)).write_text((d / ('t.' + ext)).read_text(encoding='latin-1'), encoding='latin-1')
            job.run(str(t / 't'), threads=1)
            lst_t = (t / 't.lst').read_text(encoding='latin-1') if (t / 't.lst').exists() else ''
            row['takanawa_finished'] = 'Total elapsed time:' in lst_t and (t / 't.res').exists()
            if not row['takanawa_finished'] or 'refinement stopped' in lst_t or 'not verified' in lst_t:
                raise RuntimeError('takanawa did not run %s to the end' % name)
        (d / 'summary.json').write_text(json.dumps(row, indent=2) + '\n')
        print(json.dumps(row), flush=True)
        if result.returncode:
            raise RuntimeError('launcher failed')

if __name__ == '__main__':
    main()
