"""After the sigma_eff rule: takanawa at L.S. 0 against shelxl on the 40 inputs of probe_sump_sigma_rule.py.

Compared: the su of FVAR 2, 3, 4 (takanawa's L.S. 0 table; shelxl's first-cycle esd, read by
probe_sump_sigma_rule from the L.S. 1 listing, out/sump/sigma-rule/summary.json) and the Restrained
GooF (the shelxl value from a shelxl L.S. 0 run of the same input, run here).  The relative
difference of a su is takanawa/shelxl - 1; the spread of F01 (a row with no deviation) is the
yardstick.  The run fails (non-zero exit) if a case has no value on either side, and
  - the Restrained GooF differs by more than a relative 1e-4 (the largest seen is 6.9e-5: A06 130.039 and 130.030;
    A05 and F11 too.  The cause is not SUMP: a difference in the Q of L.S. 0 shows up in the printed value as
    sqrt(1 + R/n) times larger), or the restraint counts differ;
  - the su of FVAR 4 (groups F and C, which SUMP alone names) differs from shelxl's esd by more than
    max(1e-4 relative, 6e-6) (the values are printed to 5 decimals and agree to the last digit).

PYTHONPATH=src:scripts/dev <main env>/bin/python scripts/dev/probe_sump_match_ls0.py
Output: out/sump/match/ls0/<name>/{shelxl,takanawa}/ and out/sump/match/ls0/summary.md, summary.json
"""
from pathlib import Path
import json
import re
import sys
from takanawa import job
from takanawa.dev import shelxl

SRC = Path('out/sump/sigma-rule')
OUT = Path('out/sump/match/ls0')
NUM = r'[-+]?(?:\d+\.?\d*|\.\d+)'
FVAR_LINE = re.compile(r'^\s*FVAR\s+(\d+)\s+(%s)\s+(%s)' % (NUM, NUM), re.M)
GOOF_RELATIVE = 1e-4
SU4_RELATIVE, SU4_ABSOLUTE = 1e-4, 6e-6
GOOF = re.compile(r'Restrained GooF =\s*(%s)\s+for\s+(\d+)\s+restraints' % NUM)


def setup(name, who):
    d = OUT / name / who
    d.mkdir(parents=True, exist_ok=True)
    text = (SRC / name / 't.ins').read_text(encoding='latin-1')
    text = re.sub(r'^L\.S\. \d+', 'L.S. 0', text, flags=re.M)
    (d / 't.ins').write_text(text, encoding='latin-1')
    (d / 't.hkl').write_bytes((SRC / name / 't.hkl').read_bytes())
    for ext in ('res', 'lst', 'fcf'):
        (d / ('t.' + ext)).unlink(missing_ok=True)
    return d


def read(d):
    lst = (d / 't.lst').read_text(encoding='latin-1') if (d / 't.lst').exists() else ''
    g = GOOF.search(lst)
    su = {int(m.group(1)): float(m.group(3)) for m in FVAR_LINE.finditer(lst)}
    return dict(goof=float(g.group(1)) if g else None, n=int(g.group(2)) if g else None, su=su)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    first = json.loads((SRC / 'summary.json').read_text())['rows']
    rows = []
    for ref in first:
        name = ref['name']
        d = setup(name, 'shelxl')
        shelxl.run(d, 't', flags=('-t1',), mem='2g', timeout=240)
        s = read(d)
        d = setup(name, 'takanawa')
        err = None
        try:
            job.run(str(d / 't'), threads=1)
        except Exception as exc:
            err = '%s: %s' % (type(exc).__name__, str(exc)[:200])
        t = read(d)
        row = dict(name=name, sump=ref['sump'], dev=ref['dev'], sigma=ref['sigma'], error=err,
                   shelxl_goof=s['goof'], takanawa_goof=t['goof'], shelxl_n=s['n'], takanawa_n=t['n'])
        for n in (2, 3, 4):
            e = ref['esd%d' % n]
            row['esd%d' % n] = e
            row['su%d' % n] = t['su'].get(n)
            row['rel%d' % n] = (t['su'][n] / e - 1) if (e and n in t['su']) else None
        rows.append(row)
        print(json.dumps(row), flush=True)
    (OUT / 'summary.json').write_text(json.dumps(rows, indent=2) + '\n')

    def f(x, p='%.5g'):
        return '' if x is None else p % x
    lines = ['# L.S. 0 comparison after the σ_eff rule of SUMP was put in (takanawa against shelxl)', '',
             'su is the su of FVAR (the L.S. 0 table of takanawa / the esd of the first cycle of shelxl), relative difference = takanawa/shelxl − 1. '
             'Restrained GooF is the L.S. 0 on both sides.', '',
             '| name | the SUMP line | deviation | σ | relative difference fv2 | relative difference fv3 | relative difference fv4 | GooF shelxl | GooF takanawa | count s/t | error |',
             '|---|---|---|---|---|---|---|---|---|---|---|']
    for r in rows:
        lines.append('| %s | %s | %s | %s | %s | %s | %s | %s | %s | %s/%s | %s |' % (
            r['name'], r['sump'], f(r['dev'], '%.4g'), f(r['sigma'], '%.4g'),
            f(r['rel2'], '%+.2e'), f(r['rel3'], '%+.2e'), f(r['rel4'], '%+.2e'),
            f(r['shelxl_goof']), f(r['takanawa_goof']), r['shelxl_n'], r['takanawa_n'], r['error'] or ''))
    (OUT / 'summary.md').write_text('\n'.join(lines) + '\n')
    print('\n'.join(lines))
    missing = [r['name'] for r in rows if r['error'] or r['shelxl_goof'] is None or r['takanawa_goof'] is None
               or any(r['rel%d' % n] is None for n in ((2, 3, 4) if r['name'][0] != 'A' else (2, 3)))]
    if missing or len(rows) != len(first):
        print('MISSING or error:', missing, len(rows))
        sys.exit(1)
    off = []
    for r in rows:
        if abs(r['takanawa_goof'] / r['shelxl_goof'] - 1) > GOOF_RELATIVE or r['takanawa_n'] != r['shelxl_n']:
            off.append((r['name'], 'Restrained GooF', r['shelxl_goof'], r['takanawa_goof'], r['shelxl_n'], r['takanawa_n']))
        if r['name'][0] in 'FC' and abs(r['su4'] - r['esd4']) > max(SU4_RELATIVE * r['esd4'], SU4_ABSOLUTE):
            off.append((r['name'], 'su of FVAR 4', r['esd4'], r['su4']))
    if off:
        print('OUT OF TOLERANCE:', *off, sep='\n  ')
        sys.exit(1)


if __name__ == '__main__':
    main()
