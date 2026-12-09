"""Compare rules for the numbers of the generated operations with the SHELXL .lst files that
are already in out/bond-listing (tuning inputs only; the held-out directories are skipped)."""
from pathlib import Path
import re
import sys

from takanawa import bond_listing
from takanawa.shelx import build, connectivity
from takanawa.shelx.restraints import IDENTITY

ROOT = Path.cwd()
SKIP = ('holdout',)


def edges(graph):
    return [(i, ref) for i in range(len(graph.ins.atoms))
            for ref in bond_listing.display_neighbours(graph, i) if ref.operation != IDENTITY]


def current(graph, operators):
    """The rule before the review fixes."""
    e = edges(graph)
    for i, ref in e:
        if ref.index < i:
            operators.name(ref)
    for _, ref in e:
        operators.name(ref)


def by_index(graph, operators):
    for i, ref in sorted(edges(graph), key=lambda item: (item[0], item[1].index)):
        operators.name(ref)


def by_display(graph, operators):
    for _, ref in edges(graph):
        operators.name(ref)


def by_partner(graph, operators):
    """Reverse edges first, in the order of the partner (the atom the operation is applied to)."""
    e = edges(graph)
    for i, ref in sorted(((i, ref) for i, ref in e if ref.index < i), key=lambda item: item[1].index):
        operators.name(ref)
    for _, ref in e:
        operators.name(ref)


PRODUCT = bond_listing.assign_operators
RULES = {'product': PRODUCT, 'old': current, 'by_index': by_index, 'by_display': by_display, 'by_partner': by_partner}


def shelxl_section(text):
    if 'Covalent radii and connectivity table' not in text:
        return None
    section = text.split(' Covalent radii and connectivity table', 1)[1]
    table = section.split('\n\n\n', 1)[0]
    rows = [l for l in table.splitlines() if re.match(r'^ \S+ - ', l)]
    legend = []
    if 'Operators for generating equivalent atoms:' in section:
        block = section.split('Operators for generating equivalent atoms:', 1)[1]
        for line in block.splitlines():
            if re.match(r'^ \$\d+ ', line):
                legend.append(line)
            elif line.strip():
                break
    return rows, legend


def mine(ins_text, rule):
    model = build.build(ins_text)
    graph = connectivity.build(model.ins, model.xray_structure)
    operators = bond_listing.Operators(model.ins)
    saved = bond_listing.assign_operators
    bond_listing.assign_operators = RULES[rule]
    try:
        lines = bond_listing.connectivity_lines(graph, operators)
    finally:
        bond_listing.assign_operators = saved
    table = '\n'.join(lines).split('\n\n\n', 1)[0]
    rows = [l for l in table.splitlines() if re.match(r'^ \S+ - ', l)]
    legend = [l for l in lines if re.match(r'^ \$\d+ ', l)]
    return rows, legend


def main():
    results = {rule: [] for rule in RULES}
    for lst in sorted((ROOT / 'out/bond-listing').rglob('shelxl/t.lst')):
        if any(skip in lst.parts for skip in SKIP):
            continue
        ins = lst.parent / 't.ins'
        if not ins.exists():
            continue
        theirs = shelxl_section(lst.read_text(encoding='latin-1'))
        if theirs is None or not theirs[1]:
            continue
        for rule in RULES:
            try:
                ours = mine(ins.read_text(encoding='latin-1'), rule)
            except Exception as error:      # noqa: BLE001
                results[rule].append((str(lst.parent.parent.name), 'error: %s' % error))
                continue
            # compare the rows as sets of (centre, neighbours) with the numbers, and the legend
            same = [a.split() for a in ours[0]] == [b.split() for b in theirs[0]]
            legend = [a.split() for a in ours[1]] == [b.split() for b in theirs[1]]
            # the legend of SHELXL may carry operations that no printed row uses
            used = {int(m) for row in theirs[0] for m in re.findall(r'_\$(\d+)', row)}
            legend_used = ([a.split() for a in ours[1] if int(a.split()[0][1:]) in used] ==
                           [b.split() for b in theirs[1] if int(b.split()[0][1:]) in used])
            results[rule].append((lst.parent.parent.name, same, legend, legend_used))
    for rule, rows in results.items():
        ok = sum(1 for r in rows if len(r) == 4 and r[1] and r[3])
        print('%-11s rows+used-legend ok %d of %d; full legend ok %d' % (
            rule, ok, len(rows), sum(1 for r in rows if len(r) == 4 and r[2])))
        if rule == 'product':
            for r in rows:
                if len(r) == 4 and r[3] and not r[2]:
                    print('    legend has other operations:', r[0])
        for r in rows:
            if not (len(r) == 4 and r[1] and r[3]):
                print('   ', r)


main()
