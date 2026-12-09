"""The rules of CONF and of the HTAB search against SHELXL's past listings (step L-6d,
docs/findings/listing-geometry.md).  shelxl is not run, nor is takanawa's refinement: for each saved SHELXL listing
with the table and its .res beside it, the atoms of the final structure are read from the .res and the functions of
takanawa.geometry_listing choose the torsion angles (CONF) and the hydrogen bonds (the HTAB search); the names (and for
HTAB the donor, the hydrogen atom, the acceptor and its operation) are compared with the listing's.  The order of the neighbours in the connectivity
table comes from the coordinates of the .ins in SHELXL, from those of the .res here, so a row order that differs
where two bonds are of nearly equal length is counted apart ("order").

usage: probe_listing_geometry_rules.py [conf|htab|res] [--details] [--limit N]

`res` compares the REM and HTAB lines that takanawa would append to the .res (geometry_listing.res_htab_lines, the EQIV
lines of the .ins as the numbers) with the lines at the end of SHELXL's .res.

The listings are those of the main checkout's out/ (one copy of each content, one per .res and set of rows).
"""
from collections import Counter
from pathlib import Path
import hashlib
import re
import sys

from takanawa import bond_listing, geometry_listing as gl
from takanawa.dev import listing_geometry_check as lgc
from takanawa.shelx import build

sys.path.insert(0, str(Path(__file__).resolve().parent))
from probe_listing_geometry import shelxl_listings  # noqa: E402


def conf_rows(text):
    section = lgc.sections(text).get('conf')
    if section is None:
        return None
    rows = []
    for line in section[2:]:
        m = re.search(r'(\S+ - \S+ - \S+ - \S+) *$', line)
        if m:
            rows.append(m.group(1))
    return rows


def htab_rows(text):
    section = lgc.sections(text).get('htab')
    if section is None:
        return None
    rows = []
    for line in section[4:]:
        m = re.match(r'^ (\S+)-(\S+)\s+\d\.\d+\s+(\d\.\d+)\s+\d+\.\d+\s+\d\.\d+\s+(\S+) ?(\[.*\])?', line)
        if m:
            rows.append((m.group(1).upper(), m.group(2).upper(), re.sub(r'\^.*', '', m.group(4)).upper(),
                         (m.group(5) or '').replace(' ', '')))
    return rows


def conf_limit(ins_text):
    """None when the .ins has no CONF the rules cover (a CONF with atom names, or two CONF), else the limit."""
    before = ins_text.split('HKLF')[0]
    lines = [l.split() for l in re.findall(r'^CONF\b.*$', before, re.M | re.I)]
    if len(lines) != 1 or len(lines[0]) > 2:
        return None
    try:
        return float(lines[0][1]) if len(lines[0]) == 2 else gl.CONF_BOND
    except ValueError:
        return None


def run(kind, details=False, limit=None):
    classes, seen, shown = Counter(), set(), 0
    totals = Counter()
    for lst, text in shelxl_listings():
        ins, res = lst.with_suffix('.ins'), lst.with_suffix('.res')
        if not ins.exists() or not res.exists():
            continue
        listed = conf_rows(text) if kind == 'conf' else htab_rows(text)
        if listed is None:
            continue
        key = (hashlib.md5(res.read_bytes()).hexdigest(), repr(listed))
        if key in seen:
            continue
        seen.add(key)
        if limit and len(seen) > limit:
            break
        ins_text = ins.read_text(encoding='latin-1')
        if kind == 'conf':
            maxd = conf_limit(ins_text)
            if maxd is None:
                classes['not covered (CONF with names or twice)'] += 1
                continue
        try:
            graph = build.build(res.read_text(encoding='latin-1')).bond_table()
            if kind == 'conf':
                operators = bond_listing.Operators(graph.ins)
                predicted = [' - '.join(operators.name(r) for r in refs) for refs in gl.conf_torsions(graph, maxd)]
                names = listed
            else:
                bonds, _ = gl.find_hydrogen_bonds(graph)
                nm = lambda i: re.sub(r'\^.*', '', graph.ins.atoms[i].name.upper())  # noqa: E731
                predicted = [(nm(b.donor), nm(b.hydrogen), nm(b.acceptor.index),
                              '' if b.acceptor.operation == 'x,y,z' else '[%s]' % gl.operation_text(b.acceptor.operation)[2:-2].replace(' ', ''))
                             for b in bonds]
                names = list(listed)
        except Exception as error:      # noqa: BLE001
            classes['takanawa cannot read the .res'] += 1
            continue
        if kind == 'conf':
            names = [re.sub(r'_\$\d+', '_$', n) for n in names]
            predicted = [re.sub(r'_\$\d+', '_$', n) for n in predicted]
        else:
            # the rows by their atoms; the operation is counted apart (an acceptor on a special position has more
            # than one operation, and SHELXL's choice among them is not known)
            if predicted != names and [p[:3] for p in predicted] == [n[:3] for n in names]:
                totals['listings with the same rows and another operation'] += 1
            predicted = [p[:3] for p in predicted]
            names = [n[:3] for n in names]
        if predicted == names:
            label = 'exact'
        elif sorted(predicted) == sorted(names):
            label = 'order'
        else:
            label = 'set'
        classes[label] += 1
        totals['rows listed'] += len(names)
        totals['rows predicted'] += len(predicted)
        totals['rows in both'] += len(set(names) & set(predicted))
        if details and label == 'set' and shown < 30:
            shown += 1
            print(lst.relative_to(str(Path.home()) + '/claude/takanawa/out'), len(names), len(predicted),
                  sorted(set(names) - set(predicted))[:2], sorted(set(predicted) - set(names))[:2])
    print(kind, dict(classes), dict(totals))


def res_lines(limit=None, details=False):
    marker = 'REM Instructions for potential hydrogen bonds'
    classes, seen = Counter(), set()
    for lst, text in shelxl_listings():
        ins, res = lst.with_suffix('.ins'), lst.with_suffix('.res')
        if not ins.exists() or not res.exists() or ' Hydrogen bonds with' not in text:
            continue
        lines = res.read_text(encoding='latin-1').split('\n')
        if marker not in lines:
            continue
        key = hashlib.md5(res.read_bytes() + ins.read_bytes()).hexdigest()
        if key in seen:
            continue
        seen.add(key)
        if limit and len(seen) > limit:
            break
        i = len(lines) - 1 - lines[::-1].index(marker)
        j = i
        while j < len(lines) and lines[j].startswith(('REM', 'HTAB', 'EQIV')):
            j += 1
        shelxl_lines = lines[i - 1:j]
        try:
            ins_text = ins.read_text(encoding='latin-1')
            graph = build.build(res.read_text(encoding='latin-1')).bond_table()
            bonds, _ = gl.find_hydrogen_bonds(graph)
            mine = gl.res_htab_lines(graph, bonds, gl.Names(build.build(ins_text).ins)) if bonds else None
        except Exception:       # noqa: BLE001
            classes['takanawa cannot read the input'] += 1
            continue
        same = mine == shelxl_lines
        rows_same = mine is not None and [l for l in mine if l.startswith('HTAB')] == [l for l in shelxl_lines if l.startswith('HTAB')]
        classes['same lines' if same else ('same HTAB lines, other EQIV' if rows_same else 'differs')] += 1
        if details and not same and rows_same:
            print(lst, [l for l in mine if l not in shelxl_lines][:2], [l for l in shelxl_lines if l not in mine][:2])
    print('res', dict(classes))


if __name__ == '__main__':
    kinds = [a for a in sys.argv[1:] if a in ('conf', 'htab', 'res')] or ['conf', 'htab', 'res']
    limit = int(sys.argv[sys.argv.index('--limit') + 1]) if '--limit' in sys.argv else None
    for k in kinds:
        if k == 'res':
            res_lines(limit, '--details' in sys.argv)
        else:
            run(k, '--details' in sys.argv, limit)
