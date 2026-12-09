"""Count and compare the diagnostic sections of SHELXL's listings (step L-6e, docs/findings/listing-diagnostics.md).

usage: probe_listing_diagnostics.py count
           how many of SHELXL's saved listings (one of each content, the main checkout's out/) have each section
       probe_listing_diagnostics.py compare LABEL
           takanawa's listing of the 40 saved inputs (run by probe_listing_format.py LABEL, in out/LABEL/<case>/takanawa)
           against SHELXL's, section by section, by the criteria of takanawa.dev.listing_diagnostics_check
       probe_listing_diagnostics.py aov [N]
           the rule of the boundaries of the groups of the analysis of variance against the listings that have a
           .fcf next to them (N of them, 400 by default): how many boundaries the rule gives as SHELXL does
       probe_listing_diagnostics.py qpeaks [N]
           the nearest atoms of the Q peaks (peaks_listing.nearest_atoms) against the listings that have a .res next to
           them (N of them, 300 by default): the rows whose four distances agree within 0.015 A, and the names
       probe_listing_diagnostics.py pairs [N]
           the table of the shortest distances between peaks (peaks_listing.peak_pairs) against the listings: the
           tables that have the same pairs with the same distances (within 0.015 A), by pair
       probe_listing_diagnostics.py hydrogens [N]
           the atoms that determine the conformation of a hydrogen atom (hydrogen_listing.conformation) against the
           first table of the listings that have a .res next to them (N of them, 300 by default), by AFIX m
       probe_listing_diagnostics.py wrap
           the line breaks of the pairs of the first Summary of restraints against the rule `12 less the longest name`
       probe_listing_diagnostics.py floating
           the line `Floating origin restraints generated` of the saved listings that have an .ins next to them, by the
           conditions of listing_values.floating_origin_of (polar space group, L.S., CGLS, an atom with all three
           coordinates fixed), the blank lines around the line, and the MORE

SHELXL is not run."""
from collections import Counter
from pathlib import Path
import re
import sys

from takanawa.dev import listing_diagnostics_check as ldc
import listing_diagnostics as ld

ROOT = Path(__file__).resolve().parents[2]
MAIN = Path(str(Path.home()) + '/claude/takanawa')
PATTERNS = {'31 Analysis of variance': r'^ Analysis of variance for reflections',
            '34i Fourier peaks': r'^ Fourier peaks appended to .res file',
            '34k Shortest distances between peaks': r'^ Shortest distances between peaks',
            '7 Summary of restraints for': r'^ Summary of restraints for ',
            '14 Idealized hydrogen atom generation': r'^ Idealized hydrogen atom generation',
            '34j Molecule': r'^ Molecule +\d+ +scale'}


def count():
    total, found = 0, Counter()
    for _, text in ld.shelxl_listings():
        total += 1
        for name, rx in PATTERNS.items():
            if re.search(rx, text, re.M):
                found[name] += 1
    print('SHELXL listings (one copy of each content):', total)
    for name in PATTERNS:
        print('%-40s %6d' % (name, found[name]))


def cases(label):
    base = ROOT / 'out' / label
    for case in sorted(p.name for p in base.iterdir() if p.is_dir()):
        mine = base / case / 'takanawa' / 't.lst'
        theirs = None
        for src in (MAIN / 'out/l6survey', MAIN / 'out/listing-survey'):
            if (src / case / 'shelxl' / 't.lst').exists():
                theirs = src / case / 'shelxl' / 't.lst'
                break
        if mine.exists() and theirs is not None:
            yield case, theirs.read_text(encoding='latin-1'), mine.read_text(encoding='latin-1')


def compare(label, details=False):
    total = Counter()
    print('%-16s %9s %9s %12s %12s %9s %9s %9s' % ('case', 'sections', 'form ok', 'edges', 'groups n', 'values', 'peaks', 'pairs'))
    for case, shelxl, takanawa in cases(label):
        if 'Final Structure Factor Calculation' not in takanawa:
            continue
        diffs, counts = ldc.differences(shelxl, takanawa)
        total.update(counts)
        print('%-16s %9d %9d %6d/%-5d %6d/%-5d %4d/%-4d %4d/%-4d %4d/%-4d  diffs %d' % (
            case, counts['sections'], counts['form_ok'], counts['edges_ok'], counts['edges'], counts['n_ok'],
            counts['groups'], counts['values_ok'], counts['values'], counts['peaks_ok'], counts['peaks'],
            counts['pairs_ok'], counts['pairs'], len(diffs)))
        if details:
            for d in diffs[:8]:
                print('    ', d)
    print('total', dict(total))


def aov(limit):
    import hashlib
    import numpy as np
    from takanawa import variance
    from cctbx import uctbx
    from cctbx.array_family import flex
    rows, seen = [], set()
    for lst, text in ld.shelxl_listings():
        table = ld.analysis_of_variance(text)
        fcf = lst.with_suffix('.fcf')
        if not table or 'fc' not in table or not fcf.exists():
            continue
        key = hashlib.md5(fcf.read_bytes()).hexdigest()
        if key in seen:
            continue
        seen.add(key)
        data = ld.fcf_reflections(fcf)
        if data is None or abs(sum(table['fc']['n']) - len(data[0])) > 0:
            continue
        rows.append((table, data))
        if len(rows) >= limit:
            break
    stat = Counter()
    for table, (arr, fmax, cell, _) in rows:
        n = len(arr)
        ratio = np.abs(arr[:, 5]) / fmax
        cells = variance._cells(ratio)
        edges = variance.boundaries(cells, n, True)
        wanted = [int(round(x * 1000)) for x in table['fc']['edges'][1:-1]]
        stat['fc edges'] += 9
        stat['fc edges as SHELXL'] += sum(1 for a, b in zip(edges, wanted) if a == b)
        uc = uctbx.unit_cell(cell)
        d = np.array(list(uc.d(flex.miller_index([tuple(int(v) for v in r[:3]) for r in arr]))))
        cells = variance._cells(1 / (2 * d))
        edges = variance.boundaries(cells, n, False)
        mine = [variance.GRID / (2.0 * c) for c in edges]
        stat['res edges'] += 9
        stat['res edges as SHELXL'] += sum(1 for a, b in zip(mine, table['res']['edges'][1:-1]) if abs(a - b) < 0.0051)
    print('listings', len(rows), dict(stat))


def _listings_with_res(having, limit, seed=3):
    import random
    found = []
    for lst, text in ld.shelxl_listings():
        if having(text) is not None and lst.with_suffix('.res').exists():
            found.append((lst, text))
    random.Random(seed).shuffle(found)
    return found[:limit]


def qpeaks(limit):
    from takanawa import peaks_listing
    from takanawa.shelx import build
    stat = Counter()
    for lst, text in _listings_with_res(ld.q_table, limit):
        try:
            model = build.build(lst.with_suffix('.res').read_text(encoding='latin-1'))
        except Exception:
            stat['listings that takanawa cannot read'] += 1
            continue
        xs = model.xray_structure
        labels = [s.label.upper() + peaks_listing.mark(model.ins.atoms[i].part) for i, s in enumerate(xs.scatterers())]
        stat['listings'] += 1
        for name, x, y, z, sof, u, peak, near in ld.q_table(text):
            mine = peaks_listing.nearest_atoms(xs, (x, y, z), labels)
            stat['rows'] += 1
            same = len(mine) >= len(near) and all(abs(a[0] - b[0]) < 0.0151 for a, b in zip(mine, near))
            stat['rows with the distances of SHELXL'] += same
            stat['rows with the distances and the names'] += same and all(
                a[1].split('^')[0] == b[1].split('^')[0] for a, b in zip(mine, near)
                if all(abs(a[0] - o[0]) > 0.0151 for o in mine if o is not a))
    print(dict(stat))


def pairs(limit):
    import collections
    from takanawa import peaks_listing
    from takanawa.shelx import build
    stat = Counter()
    for lst, text in _listings_with_res(ld.peak_distances, limit):
        try:
            model = build.build(lst.with_suffix('.res').read_text(encoding='latin-1'))
        except Exception:
            stat['listings that takanawa cannot read'] += 1
            continue
        rows = ld.q_table(text)
        mine, _ = peaks_listing.peak_pairs(model.xray_structure, [(r[1], r[2], r[3]) for r in rows])
        a, b = collections.defaultdict(list), collections.defaultdict(list)
        for i, j, d in mine:
            a[(i, j)].append(d)
        for i, j, d in ld.peak_distances(text):
            b[(i, j)].append(d)
        stat['tables'] += 1
        stat['pairs in SHELXL'] += sum(len(v) for v in b.values())
        stat['tables with the same pairs'] += set(a) == set(b) and all(
            len(a[k]) == len(b[k]) and all(abs(x - y) < 0.0151 for x, y in zip(sorted(a[k]), sorted(b[k]))) for k in a)
    print(dict(stat))


def hydrogens(limit):
    from takanawa import hydrogen_listing
    from takanawa.shelx import build, connectivity
    stat = Counter()
    for lst, text in _listings_with_res(lambda t: re.search(r'^ Idealized hydrogen atom generation', t, re.M), limit):
        try:
            model = build.build(lst.with_suffix('.res').read_text(encoding='latin-1'))
            graph = connectivity.build(model.ins, model.xray_structure)
        except Exception:
            stat['listings that takanawa cannot read'] += 1
            continue
        lines = text.split('\n')
        k = next(i for i, l in enumerate(lines) if l.startswith(' Idealized hydrogen atom generation'))
        rows = {}
        j = k + 3
        while j < len(lines) and lines[j].strip():
            m = re.match(r'^ (\S+)\s+(-?\d\.\d{4})\s+(-?\d\.\d{4})\s+(-?\d\.\d{4})\s+(\d+)\s+(\d\.\d{3})\s+(\d+\.\d{3})\s+(\S+)\s*(.*)$',
                         lines[j])
            if m:
                rows[m.group(1).upper()] = (int(m.group(5)), m.group(8), m.group(9).split())
            j += 1
        stat['listings'] += 1
        ins = model.ins
        for group in model.afix_groups:
            for index in group.atoms:
                atom = ins.atoms[index]
                key = atom.name.upper()
                if key not in rows or group.pivot is None:
                    continue
                mn, parent, conf = rows[key]
                m = mn // 10
                stat['m=%d rows' % m] += 1
                try:
                    names, _ = hydrogen_listing.conformation(graph, ins, group, index)
                except Exception:
                    continue
                strip = lambda n: n.split('^')[0].split('_')[0].upper()
                stat['m=%d agree' % m] += [strip(n) for n in names] == [strip(n) for n in conf]
                stat['m=%d AFIX agree' % m] += group.mn == mn
    print(sorted(stat.items()))


def wrap():
    HEADS = {'DELU': 'rigid bond (DELU)', 'RIGU': 'rigid perpendicular motion (RIGU)', 'SIMU': 'similar-Uij (SIMU)'}
    stat = Counter()
    for _, text in ld.shelxl_listings():
        lines = text.split('\n')
        starts = [k for k, l in enumerate(lines) if l.startswith(' Summary of restraints for ')]
        if not starts:
            continue
        k = starts[0]
        j = k + 1
        while j < len(lines) and not re.search(r'Why rejected|Reflections read|Idealized hydrogen|Default effective|'
                                                r'^ Unit-cell|Least-squares cycle', lines[j]):
            j += 1
        groups, cur = [], None
        for line in lines[k + 1:j]:
            for key, head in HEADS.items():
                if head in line:
                    cur = key
                    break
            else:
                if cur and line.startswith('  ') and ' - ' in line:
                    sigma = line.split()[0]
                    items = re.findall(r'(\S+) - (\S+)', line)
                    if groups and groups[-1][0] == cur and groups[-1][1] == sigma:
                        groups[-1][2].append(items)
                    else:
                        groups.append([cur, sigma, [items]])
        for kind, sigma, lns in groups:
            flat = [it for ln in lns for it in ln]
            lengths, current, predicted = [], [], []
            for it in flat:
                room = 12 - max(len(n) for p in current + [it] for n in p)
                if current and len(current) >= room:
                    predicted.append(len(current))
                    current = []
                current.append(it)
            if current:
                predicted.append(len(current))
            stat['groups'] += 1
            stat['groups as the rule'] += predicted == [len(ln) for ln in lns]
    print(dict(stat))


def floating():
    from takanawa import listing_values
    from takanawa.shelx import build, insfile
    stat, around, more_of, wrong = Counter(), Counter(), Counter(), []
    for lst, text in ld.shelxl_listings():
        stat['listings'] += 1
        has = ' Floating origin restraints generated' in text
        ins_path = lst.with_suffix('.ins')
        if not ins_path.exists():
            stat['no .ins beside it'] += 1
            continue
        try:
            ins = insfile.read(ins_path.read_text(encoding='latin-1'))
            group = build.crystal_symmetry(ins).space_group()
            polar = listing_values.origin_directions(group)
            predicted = listing_values.floating_origin_of(ins, group)
        except Exception:
            stat['.ins that takanawa cannot read'] += 1
            stat['  of them with the line'] += has
            continue
        stat['read'] += 1
        stat['polar space group'] += polar > 0
        stat['polar, line written by SHELXL'] += polar > 0 and has
        stat['not polar, line written by SHELXL'] += polar == 0 and has
        if polar > 0 and (ins.ls_cycles or 0) == 0:
            stat['polar, L.S. 0'] += 1
            stat['  with the line'] += has
        if predicted != has:
            wrong.append((str(lst), polar, ins.ls_cycles, listing_values.conjugate_gradient(ins), has))
        stat['rule agrees'] += predicted == has
        if has:
            lines = text.split('\n')
            k = next(i for i, line in enumerate(lines) if line.startswith(' Floating origin restraints generated'))
            before = after = 0
            while not lines[k - 1 - before].strip():
                before += 1
            while not lines[k + 1 + after].strip():
                after += 1
            around[(before, after)] += 1
            more = [r.words[0] for r in ins.by_keyword('MORE') if r.words]
            more_of[more[-1] if more else '(none)'] += 1
    print(dict(stat))
    print('blank lines (before, after) of the line:', sorted(around.items()))
    print('MORE of the listings with the line:', sorted(more_of.items()))
    print('listings where the rule and SHELXL differ (path, directions, L.S., CGLS, line):')
    for row in wrong:
        print('  ', row)


if __name__ == '__main__':
    mode = sys.argv[1] if len(sys.argv) > 1 else 'count'
    if mode == 'count':
        count()
    elif mode == 'compare':
        compare(sys.argv[2], '--details' in sys.argv)
    elif mode == 'aov':
        aov(int(sys.argv[2]) if len(sys.argv) > 2 else 400)
    elif mode == 'qpeaks':
        qpeaks(int(sys.argv[2]) if len(sys.argv) > 2 else 300)
    elif mode == 'pairs':
        pairs(int(sys.argv[2]) if len(sys.argv) > 2 else 300)
    elif mode == 'hydrogens':
        hydrogens(int(sys.argv[2]) if len(sys.argv) > 2 else 300)
    elif mode == 'wrap':
        wrap()
    elif mode == 'floating':
        floating()
