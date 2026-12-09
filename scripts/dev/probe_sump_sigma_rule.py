"""The esd of FVAR 4 that shelxl gives for SUMP rows with a deviation, to compare with a sigma rule.

Groups (all with L.S. 1, one least-squares cycle):
  F, C  the template out/sump/extra/outside_only/t.ins, FVAR and SUMP lines replaced;
        the SUMP row has one term in FVAR 4 (the coefficient |coef4| is read from it);
  A     the template out/sump/observe/base/t.ins, FVAR and SUMP lines replaced; the atoms
        use FVAR 2 and 3 (occupancy), the SUMP row has the two terms FVAR 2 and FVAR 3.
Each case is run with shelxl as in probe_sump_forms.py (shelxl.run(d, 't', flags=('-t1',),
mem='2g', timeout=240)).  From the first least-squares table of t.lst the esd of FVAR 2, 3 and 4
is read, with the first Restrained GooF and the first number of restraints.  The estimated sigma
is esd(FVAR 4) * |coef4| / k, with k = esd(FVAR 4 of F01) / 0.01.  The two formulas
  A: max(sigma, .0001) * max(1, |deviation|)
  B: max(max(sigma, .0001), |deviation| / 100)
are printed beside it (groups F and C).

Two more forms (--extra, L.S. 1 once each, and takanawa at L.S. 0 beside them), the ones that the 36 inputs do
not cover:
  N01  FVAR .8 .6 .3 .2, SUMP -.1 .0001 -1 4 (a negative coefficient; delta .1): by the rule esd(fv4) = .00100
       k; a reading that adds |coef| would give .00301.
  M01  FVAR .8 .6 .3 .2 .2, SUMP .5 .0001 1 4 -1 5 and SUMP .2 .01 1 5 (terms with different coefficients; fv4 and
       fv5 are named by SUMP alone): by the rule sigma_eff = .005 and .01, esd(fv4) = sqrt(.005^2 + .01^2) k = .01122 k,
       esd(fv5) = .01004 k; a sum-of-|c fv| reading would give esd(fv4) = .01009.
  (k = 1.004.)  Output: out/sump/sigma-rule/<name>/{t.*,takanawa/}, extra.json.  The script exits 1 if
  shelxl's esd is not within 1% of the rule (and in M01 not within 1% of the rule for both fv4 and fv5).

PYTHONPATH=src:scripts/dev <main env>/bin/python scripts/dev/probe_sump_sigma_rule.py [--extra]
Output: out/sump/sigma-rule/<name>/ and out/sump/sigma-rule/summary.md, summary.json
"""
from pathlib import Path
import json
import re
import subprocess
import sys
from takanawa.dev import shelxl

OUT = Path('out/sump/sigma-rule')
TEMPLATE = {
    'F': Path('out/sump/extra/outside_only'),
    'C': Path('out/sump/extra/outside_only'),
    'A': Path('out/sump/observe/base'),
}

# (name, group, FVAR values, SUMP line, deviation as written in the probe table)
CASES = [
    ('F01', 'F', '.8 .6 .3 .2', 'SUMP .2 .01 1 4', 0),
    ('F02', 'F', '.8 .6 .3 .2', 'SUMP .2 .002 1 4', 0),
    ('F03', 'F', '.8 .6 .3 .2', 'SUMP .2 .001 1 4', 0),
    ('F04', 'F', '.8 .6 .3 .2', 'SUMP .2 .0005 1 4', 0),
    ('F05', 'F', '.8 .6 .3 .2', 'SUMP .2 .0001 1 4', 0),
    ('F06', 'F', '.8 .6 .3 .2', 'SUMP .02 .0001 .1 4', 0),
    ('F07', 'F', '.8 .6 .3 .2', 'SUMP .002 .0001 .01 4', 0),
    ('F08', 'F', '.8 .6 .3 .2', 'SUMP .02 .0005 .1 4', 0),
    ('F09', 'F', '.8 .6 .3 .2', 'SUMP .02 .001 .1 4', 0),
    ('F10', 'F', '.8 .6 .3 .2', 'SUMP .3 .0001 1 4', .1),
    ('F11', 'F', '.8 .6 .3 .2', 'SUMP .5 .0001 1 4', .3),
    ('F12', 'F', '.8 .6 .3 .2', 'SUMP .25 .0005 1 4', .05),
    ('F13', 'F', '.8 .6 .3 .2', 'SUMP .3 .0005 1 4', .1),
    ('F14', 'F', '.8 .6 .3 .2', 'SUMP .3 .001 1 4', .1),
    ('F15', 'F', '.8 .6 .3 .2', 'SUMP .7 .01 1 4', .5),
    ('F16', 'F', '.8 .6 .3 .2', 'SUMP 1.1 .01 1 4', .9),
    ('F17', 'F', '.8 .6 .3 .2', 'SUMP 1.3 .01 1 4', 1.1),
    ('F18', 'F', '.8 .6 .3 .2', 'SUMP .9 .05 1 4', .7),
    ('F19', 'F', '.8 .6 .3 .2', 'SUMP 1.7 .05 1 4', 1.5),
    ('F20', 'F', '.8 .6 .3 .2', 'SUMP 1.7 .2 1 4', 1.5),
    ('F21', 'F', '.8 .6 .3 .2', 'SUMP .21 .0001 .05 4', .2),
    ('F22', 'F', '.8 .6 .3 .2', 'SUMP .12 .0001 .1 4', .1),
    ('C01', 'C', '.8 .6 .3 .9', 'SUMP 1.8 .01 2 4', 0),
    ('C02', 'C', '.8 .6 .3 .9', 'SUMP .2 .005 1 4', -.7),
    ('C03', 'C', '.8 .6 .3 .9', 'SUMP .4 .01 2 4', -1.4),
    ('C04', 'C', '.8 .6 .3 .9', 'SUMP .2 .01 1 4', -.7),
    ('C05', 'C', '.8 .6 .3 .9', 'SUMP .4 .02 2 4', -1.4),
    ('C06', 'C', '.8 .6 .3 .9', 'SUMP .1 .005 .5 4', -.35),
    ('A01', 'A', '.8 .6 .4 .2', 'SUMP 1 .01 1 2 1 3', 0),
    ('A02', 'A', '.8 .6 .4 .2', 'SUMP 1 .0001 1 2 1 3', 0),
    ('A03', 'A', '.8 .6 .4 .2', 'SUMP 1 .0005 1 2 1 3', 0),
    ('A04', 'A', '.8 .6 .4 .2', 'SUMP 1 .001 1 2 1 3', 0),
    ('A05', 'A', '.8 .6 .3 .2', 'SUMP 1 .0001 1 2 1 3', .1),
    ('A06', 'A', '.8 .6 .1 .2', 'SUMP 1 .0001 1 2 1 3', .3),
    ('A07', 'A', '.8 .6 .4 .2', 'SUMP 2.5 .05 1 2 1 3', 1.5),
    ('A08', 'A', '.8 .6 .4 .2', 'SUMP 2.5 .01 1 2 1 3', 1.5),
]

NUM = r'[-+]?(?:\d+\.?\d*|\.\d+)'
FIRST_TABLE = re.compile(r'^N\s+value\s+esd')
ROW = re.compile(r'^\s*\d+\s+(%s)\s+(%s)\s+%s\s+(.*?)\s*$' % (NUM, NUM, NUM))
FVAR_NAME = re.compile(r'^FVAR\s+(\d+)$')
RESTRAINED = re.compile(r'Restrained GooF =\s*(%s)\s+for\s+(\d+)\s+restraints' % NUM)


def sump_terms(line):
    """(c, sigma, [(coef, FVAR n), ...]) of a SUMP line."""
    tok = line.split()[1:]
    c, sigma = float(tok[0]), float(tok[1])
    terms = [(float(tok[i]), int(tok[i + 1])) for i in range(2, len(tok), 2)]
    return c, sigma, terms


def fvar_values(text):
    """The numbers of an FVAR line; FVAR n is the n-th (the first is the scale, FVAR 1)."""
    return [float(t) for t in text.split()]


def make_input(group, fvar, sump):
    lines = (TEMPLATE[group] / 't.ins').read_text(encoding='latin-1').split('\n')
    for prefix, new in (('SUMP', sump), ('FVAR', 'FVAR ' + fvar), ('L.S.', 'L.S. 1')):
        idx = [i for i, line in enumerate(lines) if line.startswith(prefix)]
        assert len(idx) == 1, (group, prefix, idx)
        lines[idx[0]] = new
    return '\n'.join(lines)


def first_cycle(lst):
    """esd and value of FVAR 2, 3, 4 in the first least-squares table, and the first
    Restrained GooF with its restraint count; None where the listing does not have them."""
    out = dict(esd={}, value={}, goof=None, n_restraints=None)
    lines = lst.splitlines()
    m = next((RESTRAINED.search(line) for line in lines if RESTRAINED.search(line)), None)
    if m:
        out['goof'], out['n_restraints'] = float(m.group(1)), int(m.group(2))
    start = next((i for i, line in enumerate(lines) if FIRST_TABLE.match(line.strip())), None)
    if start is None:
        return out
    rows = []
    for line in lines[start + 1:]:
        row = ROW.match(line)
        if row:
            rows.append(row)
        elif rows:
            break               # the table ends with a blank line or the Mean shift line
    for row in rows:
        fvar = FVAR_NAME.match(row.group(3))
        if fvar:
            n = int(fvar.group(1))
            out['value'][n] = float(row.group(1))
            out['esd'][n] = float(row.group(2))
    return out


def run_case(name, group, fvar, sump, dev_table):
    d = OUT / name
    d.mkdir(parents=True, exist_ok=True)
    text = make_input(group, fvar, sump)
    (d / 't.ins').write_text(text, encoding='latin-1')
    (d / 't.hkl').write_bytes((TEMPLATE[group] / 't.hkl').read_bytes())
    for ext in ('res', 'lst', 'fcf'):
        (d / ('t.' + ext)).unlink(missing_ok=True)
    row = dict(name=name, group=group, fvar=fvar, sump=sump, dev_table=dev_table, error=None)
    c, sigma, terms = sump_terms(sump)
    values = fvar_values(fvar)
    dev = c - sum(k * values[n - 1] for k, n in terms)
    coef4 = [k for k, n in terms if n == 4]
    row.update(c=c, sigma=sigma, dev=dev, coef4=coef4[0] if coef4 else None,
               dev_match=abs(dev - dev_table) < 1e-9)
    try:
        shelxl.run(d, 't', flags=('-t1',), mem='2g', timeout=240)
    except subprocess.TimeoutExpired:
        row['error'] = 'timeout'
    lst = (d / 't.lst').read_text(encoding='latin-1') if (d / 't.lst').exists() else ''
    if not lst:
        row['error'] = (row['error'] or '') + ' no t.lst'
    got = first_cycle(lst)
    row.update(esd2=got['esd'].get(2), esd3=got['esd'].get(3), esd4=got['esd'].get(4),
               goof=got['goof'], n_restraints=got['n_restraints'])
    return row


def fmt(x, unit=None):
    if x is None:
        return ''
    return '%.5g' % x


EXTRA = [
    # (name, FVAR values, SUMP lines, {fv: expected esd / k by the rule}, {fv: the esd / k of a rival reading})
    ('N01', '.8 .6 .3 .2', ['SUMP -.1 .0001 -1 4'], {4: .001}, {4: .00301}),
    ('M01', '.8 .6 .3 .2 .2', ['SUMP .5 .0001 1 4 -1 5', 'SUMP .2 .01 1 5'],
     {4: (.005 ** 2 + .01 ** 2) ** .5, 5: .01}, {4: .01009}),
]


def extra_main():
    """The two forms of EXTRA: shelxl L.S. 1 (first-cycle esd) and takanawa L.S. 0 (su)."""
    from takanawa import job
    k = json.loads((OUT / 'summary.json').read_text())['k']
    out, bad = [], []
    for name, fvar, sumps, rule, rival in EXTRA:
        d = OUT / name
        d.mkdir(parents=True, exist_ok=True)
        text = make_input('F', fvar, '\n'.join(sumps))
        (d / 't.ins').write_text(text, encoding='latin-1')
        (d / 't.hkl').write_bytes((TEMPLATE['F'] / 't.hkl').read_bytes())
        for ext in ('res', 'lst', 'fcf'):
            (d / ('t.' + ext)).unlink(missing_ok=True)
        shelxl.run(d, 't', flags=('-t1',), mem='2g', timeout=240)
        got = first_cycle((d / 't.lst').read_text(encoding='latin-1'))
        t = d / 'takanawa'
        t.mkdir(exist_ok=True)
        (t / 't.ins').write_text(re.sub(r'^L\.S\. \d+', 'L.S. 0', text, flags=re.M), encoding='latin-1')
        (t / 't.hkl').write_bytes((d / 't.hkl').read_bytes())
        for ext in ('res', 'lst', 'fcf'):
            (t / ('t.' + ext)).unlink(missing_ok=True)
        job.run(str(t / 't'), threads=1)
        lst = (t / 't.lst').read_text(encoding='latin-1')
        su = {int(n): float(x) for n, v, x in re.findall(r'^ FVAR (\d+)\s+(\S+)\s+(\S+)', lst, re.M)}
        row = dict(name=name, fvar=fvar, sump=sumps, k=k, goof=got['goof'], n_restraints=got['n_restraints'])
        for n, expected in rule.items():
            esd = got['esd'].get(n)
            row['fv%d' % n] = dict(shelxl_esd=esd, takanawa_su=su.get(n), rule=expected * k,
                                   shelxl_over_rule=esd / (expected * k) if esd else None,
                                   takanawa_over_shelxl=su[n] / esd if esd and n in su else None,
                                   rival=rival.get(n))
            if esd is None or abs(esd / (expected * k) - 1) > .01:
                bad.append((name, n))
        out.append(row)
        print(json.dumps(row), flush=True)
    (OUT / 'extra.json').write_text(json.dumps(out, indent=2) + '\n')
    print('not by the rule:', bad)
    if bad:
        sys.exit(1)


def main():
    if '--extra' in sys.argv[1:]:
        return extra_main()
    OUT.mkdir(parents=True, exist_ok=True)
    rows = []
    for name, group, fvar, sump, dev_table in CASES:
        row = run_case(name, group, fvar, sump, dev_table)
        rows.append(row)
        print(json.dumps(row), flush=True)

    f01 = next(r for r in rows if r['name'] == 'F01')
    k = f01['esd4'] / 0.01 if f01['esd4'] is not None else None
    for r in rows:
        r['k'] = k
        r['sigma_eff'] = None
        r['formula_a'] = r['formula_b'] = r['ratio_a'] = r['ratio_b'] = None
        if r['group'] in ('F', 'C') and r['esd4'] is not None and r['coef4'] is not None and k:
            r['sigma_eff'] = r['esd4'] * abs(r['coef4']) / k
            sp = max(r['sigma'], 0.0001)
            r['formula_a'] = sp * max(1.0, abs(r['dev']))
            r['formula_b'] = max(sp, abs(r['dev']) / 100)
            r['ratio_a'] = r['sigma_eff'] / r['formula_a']
            r['ratio_b'] = r['sigma_eff'] / r['formula_b']

    (OUT / 'summary.json').write_text(json.dumps(dict(k=k, rows=rows), indent=2) + '\n')

    def cell(r, key, text=None):
        if text is not None:
            return text
        return 'unreadable' if r.get(key) is None else fmt(r[key])

    lines = [
        '# probe of the σ rule of SUMP: the esd of FVAR of the first cycle (shelxl)',
        '',
        'L.S. 1, the table of the first cycle of shelxl. Groups F and C have the same template (out/sump/extra/outside_only), '
        'group A is out/sump/observe/base.',
        '',
        'k = esd(FVAR 4 of F01) / 0.01 = %s' % ('unreadable' if k is None else '%.6f' % k),
        '',
        '| name | the SUMP line | deviation | σ | |coefficient| | esd(fv2) | esd(fv3) | esd(fv4) | estimated σ_eff '
        '| formula A | formula B | σ_eff/formula A | σ_eff/formula B | Restrained GooF | number of restraints |',
        '|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|',
    ]
    for r in rows:
        ab = r['group'] in ('F', 'C')
        coef = fmt(abs(r['coef4'])) if ab and r['coef4'] is not None else ''
        if ab and r['coef4'] is None:
            coef = 'unreadable'
        lines.append('| %s | %s | %s | %s | %s | %s | %s | %s | %s | %s | %s | %s | %s | %s | %s |' % (
            r['name'], r['sump'], '%.4g' % r['dev'], '%.4g' % r['sigma'], coef,
            cell(r, 'esd2'), cell(r, 'esd3'), cell(r, 'esd4'),
            fmt(r['sigma_eff']) if ab and r['sigma_eff'] is not None else ('unreadable' if ab else ''),
            fmt(r['formula_a']) if ab else '',
            fmt(r['formula_b']) if ab else '',
            fmt(r['ratio_a']) if ab else '',
            fmt(r['ratio_b']) if ab else '',
            '%g' % r['goof'] if r['goof'] is not None else 'unreadable',
            r['n_restraints'] if r['n_restraints'] is not None else 'unreadable'))
    bad = [r['name'] for r in rows if not r['dev_match']]
    errs = [(r['name'], r['error']) for r in rows if r['error']]
    lines += ['', 'recalculation of the deviations: ' + ('matches the table' if not bad else 'differs from the table: ' + ', '.join(bad)),
              'errors of the runs: ' + (', '.join('%s %s' % e for e in errs) if errs else 'none')]
    (OUT / 'summary.md').write_text('\n'.join(lines) + '\n')
    print('\n'.join(lines))


if __name__ == '__main__':
    main()
