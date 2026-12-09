"""Compare the parameters that turn and size a rigid group (SHELXL's rotX, rotY, rotZ, size, and tors of a rotating
group) in takanawa's tables with SHELXL's saved listings (step L-6c, docs/findings/listing-atoms.md section 2.4).
shelxl is not run: the listings are the saved ones of the main checkout's out/ (SHELXL 2025/1) with their .ins and
.hkl in one directory.

usage: probe_listing_rigid.py collect OUT.json     the listings with rotX, rotY, rotZ, size or tors in a table
       probe_listing_rigid.py run LABEL OUT.json [--every K]     takanawa on their inputs into out/LABEL/<n>/
       probe_listing_rigid.py compare LABEL OUT.json [--details]  per name: rows with the same number and the same
           esd, and the signs and sizes of the correlations the parameters have with others

SHELXL's tables of MORE 1 list the rows with |shift/esd| above 3 (and 1 in the last cycle): rows are compared where
both tables have the same name.  The correlation tables (|r| above 0.5, at most 24) are compared pair by pair on the
pairs of both programs, which tells the sign convention of each rotation: the same sign, or the opposite one.
"""
from collections import Counter, defaultdict
from pathlib import Path
import json
import re
import sys

from takanawa.dev import listing_atoms_check as lac
import probe_listing_atoms_past as past

ROOT = Path(__file__).resolve().parents[2]
MAIN = past.MAIN
NAMES = ('rotX', 'rotY', 'rotZ', 'size', 'tors')


def collect(out_json, max_hkl_kb=3000):
    import probe_listing_atoms_rules as rules
    found = []
    for lst, text in rules.shelxl_listings(MAIN / 'out'):
        if not re.search(r'^ +\d+ +-?\d+\.\d+ +-?\d+\.\d+ +-?\d+\.\d+ +(?:' + '|'.join(NAMES) + r')\b', text, re.M) \
                and not re.search(r'(?:' + '|'.join(NAMES) + r') \S+ */|/ (?:' + '|'.join(NAMES) + r')', text):
            continue
        ins, hkl = lst.with_suffix('.ins'), lst.with_suffix('.hkl')
        if not ins.exists() or not hkl.exists() or hkl.stat().st_size > max_hkl_kb * 1024:
            continue
        echo = text.split('\n HKLF', 1)[0]
        found.append({'lst': str(lst), 'ins': str(ins), 'hkl': str(hkl), 'id': len(found), 'name': lst.stem,
                      'path': str(lst.parent.relative_to(MAIN / 'out')), 'more': rules.more_class(rules.more_of(text)),
                      'afix': sorted(set(re.findall(r'^ AFIX +(\d+)', echo, re.M)))})
    Path(out_json).write_text(json.dumps(found, indent=1))
    print(len(found), 'runs', dict(Counter((f['more'], tuple(f['afix'])) for f in found).most_common(12)))


def compare(label, out_json, details=False):
    items = json.loads(Path(out_json).read_text())
    rows = Counter()
    corr = defaultdict(Counter)
    shown = []
    for item in items:
        t = ROOT / 'out' / label / ('%04d' % item['id']) / 't.lst'
        if not t.exists():
            continue
        s_text = Path(item['lst']).read_text(encoding='latin-1')
        t_text = t.read_text(encoding='latin-1')
        if ' Final Structure Factor' not in t_text:
            rows['takanawa did not finish'] += 1
            continue
        rows['compared'] += 1
        s_tables, t_tables = lac.read_parameter_tables(s_text), lac.read_parameter_tables(t_text)
        for s_rows, t_rows in zip(s_tables, t_tables):
            by_name = {name: (n, value, esd, shift) for n, value, esd, shift, name in t_rows}
            for n, value, esd, shift, name in s_rows:
                kind = name.split()[0] if name.split()[0] in NAMES else 'other'
                other = by_name.get(name)
                if other is None:
                    rows[kind + ' row only in shelxl'] += 1
                    continue
                rows[kind + ' same row'] += 1
                rows[kind + ' same number'] += int(other[0] == n)
                if esd >= 0.0005:
                    rows[kind + ' esd judged'] += 1
                    rows[kind + ' esd within 5%'] += int(abs(other[2] - esd) <= 0.05 * esd)
                if kind in NAMES and details and abs(other[2] - esd) > 0.05 * esd and len(shown) < 20:
                    shown.append((item['path'], name, n, other[0], esd, other[2]))
        s_corr = lac.read_correlations(s_text)
        t_corr = lac.read_correlations(t_text)
        if s_corr and t_corr and s_corr[-1][0] and t_corr[-1][0]:
            ours = {frozenset((a.strip(), b.strip())): r for r, a, b in t_corr[-1][0]}
            for r, a, b in s_corr[-1][0]:
                for name in (a, b):
                    if name.split()[0] in NAMES:
                        kind = name.split()[0]
                        mine = ours.get(frozenset((a.strip(), b.strip())))
                        if mine is None:
                            corr[kind]['pair only in shelxl'] += 1
                        else:
                            corr[kind]['pairs'] += 1
                            corr[kind]['same sign' if r * mine > 0 else 'opposite sign'] += 1
                            corr[kind]['within 0.02'] += int(abs(r - mine) <= 0.02)
    print(dict(sorted(rows.items())))
    for kind in NAMES:
        print(kind, dict(corr[kind]))
    for line in shown:
        print(line)


if __name__ == '__main__':
    mode = sys.argv[1]
    if mode == 'collect':
        collect(sys.argv[2])
    elif mode == 'run':
        every = int(sys.argv[sys.argv.index('--every') + 1]) if '--every' in sys.argv else 1
        past.run(sys.argv[2], sys.argv[3], every=every)
    elif mode == 'compare':
        compare(sys.argv[2], sys.argv[3], '--details' in sys.argv)
