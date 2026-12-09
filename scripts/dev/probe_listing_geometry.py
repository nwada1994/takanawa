"""Count the tables of the geometry in SHELXL's past listings and run takanawa on their inputs (step L-6d,
docs/findings/listing-geometry.md).  shelxl is not run: the listings and the inputs are the saved ones of the main
checkout's out/ (SHELXL 2025/1).

usage: probe_listing_geometry.py count                       count the listings that have each table and kind of
                                                             instruction (one copy of each content)
       probe_listing_geometry.py collect OUT.json [--max-hkl-kb N] [--per-structure K]
                                                             find the runs: a listing with a table of the geometry
                                                             and its .ins and .hkl; at most K runs of each cell
                                                             and set of tables
       probe_listing_geometry.py run LABEL OUT.json [--limit N] [--every K]   run takanawa (4 at a time) into
                                                             out/LABEL/<id>/
       probe_listing_geometry.py compare LABEL OUT.json [--details] [--kind conf|DIST|...]
                                                             the tables against shelxl's
       probe_listing_geometry.py rules                       the rules of CONF and of the HTAB search against the
                                                             past listings, by atoms (shelxl is read, takanawa is
                                                             not run): needs the .res beside the listing
The criteria are those of docs/spec.md section 2 (takanawa/dev/listing_geometry_check.py).
"""
from collections import Counter
from pathlib import Path
import hashlib
import json
import re
import sys

from takanawa.dev import listing_geometry_check as lgc

ROOT = Path(__file__).resolve().parents[2]
MAIN = Path(str(Path.home()) + '/claude/takanawa')
KINDS = {'conf': r'^ Selected torsion angles', 'DIST': r'^ Distance DIST', 'CONT': r'^ Distance CONT',
         'ANGL': r'^ Angle ANGL', 'TORS': r'^ Dihedral angle TORS', 'specified': r'^ Specified hydrogen bonds',
         'mpla': r'^ Least-squares planes', 'htab': r'^ Hydrogen bonds with'}


def shelxl_listings(root=MAIN / 'out'):
    """(path, text) of each saved SHELXL listing, one per content."""
    seen = set()
    for lst in sorted(Path(root).rglob('*.lst')):
        try:
            text = lst.read_text(encoding='latin-1')
        except OSError:
            continue
        if 'SHELXL' not in text[:2500] or 'takanawa' in text[:800]:
            continue
        key = hashlib.md5(text.split('\n', 6)[-1].encode('latin-1')).hexdigest()
        if key in seen:
            continue
        seen.add(key)
        yield lst, text


def kinds_of(text):
    return [kind for kind, rx in KINDS.items() if re.search(rx, text, re.M)]


def count():
    tables, instructions, total, with_table, cells = Counter(), Counter(), 0, 0, set()
    for lst, text in shelxl_listings():
        total += 1
        kinds = kinds_of(text)
        for kind in kinds:
            tables[kind] += 1
        ins = lst.with_suffix('.ins')
        if ins.exists():
            before = ins.read_text(encoding='latin-1').split('HKLF')[0]
            for keyword in ('CONF', 'RTAB', 'MPLA', 'HTAB'):
                if re.search(r'^' + keyword + r'\b', before, re.M | re.I):
                    instructions[keyword] += 1
            if kinds:
                cell = re.search(r'^CELL\s+\S+\s+(.*)$', before, re.M)
                cells.add(' '.join(cell.group(1).split()) if cell else None)
        with_table += bool(kinds)
    print('SHELXL listings (one copy of each content):', total)
    print('with a table of each kind:', dict(tables), '(%d listings have at least one)' % with_table)
    print('whose .ins has the instruction:', dict(instructions))
    print('distinct cells (a b c alpha beta gamma as written) among the listings with a table (the structures):', len(cells))


def collect(out_json, max_hkl_kb=1500, per_structure=2):
    found, seen, per = [], set(), Counter()
    for lst, text in shelxl_listings():
        kinds = kinds_of(text)
        ins, hkl = lst.with_suffix('.ins'), lst.with_suffix('.hkl')
        if not kinds or not ins.exists() or not hkl.exists() or hkl.stat().st_size > max_hkl_kb * 1024:
            continue
        key = hashlib.md5(ins.read_bytes() + hkl.read_bytes()).hexdigest()
        if key in seen:
            continue
        seen.add(key)
        cell = re.search(r'^CELL\s+\S+\s+(.*)$', ins.read_text(encoding='latin-1'), re.M)
        group = (cell.group(1).strip() if cell else '', tuple(sorted(kinds)))
        if per[group] >= per_structure:
            continue
        per[group] += 1
        found.append({'lst': str(lst), 'ins': str(ins), 'hkl': str(hkl), 'id': len(found), 'kinds': kinds,
                      'path': str(lst.parent.relative_to(MAIN / 'out'))})
    Path(out_json).write_text(json.dumps(found, indent=1))
    print(len(found), 'runs;', dict(Counter(k for item in found for k in item['kinds'])))


def run(label, out_json, limit=None, every=1):
    from concurrent.futures import ProcessPoolExecutor
    from probe_listing_atoms_past import run_one
    items = json.loads(Path(out_json).read_text())[::every][:limit]
    with ProcessPoolExecutor(4) as pool:
        for i, rc, seconds in pool.map(run_one, [(label, item) for item in items]):
            print('%04d rc=%s %.0fs' % (i, rc, seconds), flush=True)


def compare(label, out_json, details=False, only=None):
    items = json.loads(Path(out_json).read_text())
    totals, classes, per_kind, by_kind = Counter(), Counter(), {}, Counter()
    for item in items:
        t = ROOT / 'out' / label / ('%04d' % item['id']) / 't.lst'
        if not t.exists():
            continue
        s_text = Path(item['lst']).read_text(encoding='latin-1')
        t_text = t.read_text(encoding='latin-1')
        if ' Final Structure Factor' not in t_text:
            classes['takanawa did not finish'] += 1
            continue
        diffs, counts = lgc.differences(s_text, t_text)
        if only:
            diffs = [d for d in diffs if d[0] == only]
        form = [d for d in diffs if d[1] in ('table', 'number of lines', 'form')]
        classes['forms ok' if not form else 'form differs'] += 1
        for k, v in counts.items():
            if k == 'by_kind':
                for kind, c in v.items():
                    for name, n in c.items():
                        by_kind[(kind, name)] += n
            else:
                totals[k] += v
        for d in diffs:
            per_kind.setdefault((d[0], d[1]), []).append((item['id'], item['path'], d[2:]))
        if details and diffs:
            print(item['id'], item['path'], [d[:3] for d in diffs[:3]])
    print(dict(classes))
    print(dict(totals))
    kinds = sorted({k for k, _ in by_kind})
    print('per kind (tables, form ok, values ok / values, su ok / su):')
    for kind in kinds:
        print('  %-10s %3d %3d %5d / %5d %5d / %5d' % (kind, by_kind[(kind, 'tables')], by_kind[(kind, 'form_ok')],
                                                       by_kind[(kind, 'values_ok')], by_kind[(kind, 'values')],
                                                       by_kind[(kind, 'su_ok')], by_kind[(kind, 'su')]))
    for key, rows in sorted(per_kind.items()):
        print(key, len(rows), rows[0])


if __name__ == '__main__':
    mode = sys.argv[1]
    option = lambda name, default=None: (sys.argv[sys.argv.index(name) + 1] if name in sys.argv else default)  # noqa: E731
    if mode == 'count':
        count()
    elif mode == 'collect':
        collect(sys.argv[2], int(option('--max-hkl-kb', 1500)), int(option('--per-structure', 2)))
    elif mode == 'run':
        run(sys.argv[2], sys.argv[3], int(option('--limit')) if option('--limit') else None, int(option('--every', 1)))
    elif mode == 'compare':
        compare(sys.argv[2], sys.argv[3], '--details' in sys.argv, option('--kind'))
