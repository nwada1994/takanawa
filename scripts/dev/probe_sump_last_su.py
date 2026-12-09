"""The su of a SUMP row after an unconverged cycle: takanawa and shelxl differ in which delta they use.

shelxl's esd is from the matrix of the last cycle (built with the delta before that cycle).  takanawa builds
the matrix for the su once more after the last cycle, so sigma_eff = max(sigma', |delta|/100) is taken from the
delta after the cycle.  At convergence the two deltas are the same; away from it the su of a free variable
that only SUMP names differs by this.  Input: out/sump/extra/outside_only (FVAR .8 .6 .3 .2, SUMP 2 .01 1 4,
delta 1.8 at the start), L.S. 1 on both sides.

PYTHONPATH=src:scripts/dev <main env>/bin/python scripts/dev/probe_sump_last_su.py
Output: out/sump/match/last_su/{shelxl,takanawa}/, last_su.json
"""
import json
from pathlib import Path
import re

from takanawa import job
from takanawa.dev import shelxl

SRC = Path('out/sump/extra/outside_only')
OUT = Path('out/sump/match/last_su')


def main():
    results = {}
    for who in ('shelxl', 'takanawa'):
        d = OUT / who
        d.mkdir(parents=True, exist_ok=True)
        text = re.sub(r'^L\.S\. \d+', 'L.S. 1', (SRC / 't.ins').read_text(encoding='latin-1'), flags=re.M)
        (d / 't.ins').write_text(text, encoding='latin-1')
        (d / 't.hkl').write_bytes((SRC / 't.hkl').read_bytes())
        for ext in ('res', 'lst', 'fcf'):
            (d / ('t.' + ext)).unlink(missing_ok=True)
        if who == 'shelxl':
            shelxl.run(d, 't', flags=('-t1',), mem='2g', timeout=240)
            lst = (d / 't.lst').read_text(encoding='latin-1')
            m = re.search(r'^\s+\d+\s+(\S+)\s+(\S+)\s+\S+\s+FVAR\s+4\s*$', lst, re.M)
            results[who] = dict(fv4=float(m.group(1)), su=float(m.group(2)))
        else:
            job.run(str(d / 't'), threads=1)
            lst = (d / 't.lst').read_text(encoding='latin-1')
            m = re.search(r'^ FVAR 4\s+(\S+)\s+(\S+)', lst, re.M)
            results[who] = dict(fv4=float(m.group(1)), su=float(m.group(2)))
    for who, r in results.items():
        r['delta_after'] = 2 - r['fv4']
        print(who, r)
    (OUT / 'last_su.json').write_text(json.dumps(results, indent=2) + '\n')


if __name__ == '__main__':
    main()
