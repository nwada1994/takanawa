"""Two phenyl rings of a COD structure as two residues of one class (and PART 1 and 2), or as AFIX 66 groups, compared with shelxl.

    PYTHONPATH=src:scripts/dev env/bin/python scripts/dev/probe_cod_residues.py residues 1566848 1571068
    PYTHONPATH=src:scripts/dev env/bin/python scripts/dev/probe_cod_residues.py rings 1566848

`residues`: the first two rings (six carbon atoms in a row, 1.30 to 1.48 A apart) become RESI 1 PH and RESI 2 PH (the second
renamed like the first, and its hydrogen atoms), and the restraints SAME_PH, FLAT_PH, SADI_PH, DFIX_PH, DANG_PH, SIMU_PH, RIGU_PH,
DELU_PH and ISOR_PH are added; `residues-part` puts the rings in PART 1 and PART 2 as well.  `rings`: AFIX 66 on the first ring and
on the first two, with AFIX 65 where the hydrogen atoms (AFIX 43) interrupt it.  The restraints of the structure and the
instructions that name atoms of the rings (RTAB, CONF, MPLA, HTAB) are dropped.  Work files go to out/cod-residues/ (not in git).
The results are in docs/findings/owner-reports.md.
"""
import math
import sys
from pathlib import Path

import numpy as np
from takanawa.dev import cifref, compare, shelxl
from takanawa.shelx import insfile

ROOT = Path(__file__).resolve().parents[2]
WORK = ROOT / 'out' / 'cod-residues'
DROP = {'DFIX', 'DANG', 'SADI', 'SAME', 'FLAT', 'CHIV', 'DELU', 'SIMU', 'RIGU', 'ISOR', 'EADP', 'EXYZ', 'SUMP', 'DEFS', 'CONN',
        'BIND', 'FREE', 'SHEL', 'ACTA', 'RTAB', 'CONF', 'MPLA', 'HTAB'}
RESTRAINTS = ['SAME_PH 0.02 @A > @B', 'FLAT_PH @A > @B', 'SADI_PH 0.02 @1 @2 @2 @3', 'DFIX_PH 1.39 0.02 @1 @2',
              'DANG_PH 2.4 0.04 @1 @3', 'SIMU_PH', 'RIGU_PH', 'DELU_PH', 'ISOR_PH 0.05']


def rings(ins):
    """Runs of six carbon atoms in a row with C-C distances of 1.30 to 1.48 A, all without PART and in one residue."""
    a, b, c, al, be, ga = ins.cell
    al, be, ga = map(math.radians, (al, be, ga))
    matrix = np.array([[a, b * math.cos(ga), c * math.cos(be)],
                       [0, b * math.sin(ga), c * (math.cos(al) - math.cos(be) * math.cos(ga)) / math.sin(ga)], [0, 0, 0]])
    matrix[2, 2] = math.sqrt(max(c * c - matrix[0, 2] ** 2 - matrix[1, 2] ** 2, 0))
    heavy = [x for x in ins.atoms if x.element.upper() not in ('H', 'D')]
    xyz = {x.index: matrix @ np.array([cc.value(ins.fvar) for cc in x.site]) for x in heavy}
    found, k = [], 0
    while k < len(heavy) - 5:
        g = heavy[k:k + 6]
        ok = all(x.element.upper() == 'C' for x in g) and not any(x.part for x in g) and len({x.residue_number for x in g}) == 1
        if ok:
            ok = all(1.30 < np.linalg.norm(xyz[g[i].index] - xyz[g[(i + 1) % 6].index]) < 1.48 for i in range(6))
        if ok:
            found.append(g)
            k += 6
        else:
            k += 1
    return found


def as_residues(text, part=False):
    """The first two rings as RESI 1 PH and RESI 2 PH; returns the text and the names of the first ring."""
    ins = insfile.read(text)
    r1, r2 = rings(ins)[:2]
    lines = text.splitlines()
    first = {a.index: a.record.first_line - 1 for a in ins.atoms}

    def block(g):
        last = g[-1].index
        end_atom, j = last, last + 1
        while j < len(ins.atoms) and ins.atoms[j].element.upper() in ('H', 'D'):
            end_atom, j = j, j + 1
        end = first[end_atom] + len(ins.atoms[end_atom].record.lines)
        while end < len(lines) and lines[end].upper().startswith('AFIX') and lines[end].split()[1:2] == ['0']:
            end += 1
        return first[g[0].index], end

    (s1, e1), (s2, e2) = block(r1), block(r2)
    assert e1 <= s2
    names1 = [x.name for x in r1]
    rename = {n2.name.upper(): n1 for n1, n2 in zip(names1, r2)}
    hydrogens1 = [a.name for a in ins.atoms if a.element.upper() == 'H' and s1 <= first[a.index] < e1]
    hydrogens2 = [a for a in ins.atoms if a.element.upper() == 'H' and s2 <= first[a.index] < e2]
    for k, a in enumerate(hydrogens2):
        rename[a.name.upper()] = hydrogens1[k] if k < len(hydrogens1) else 'H%d' % (90 + k)
    out = []
    for i, line in enumerate(lines):
        if s2 <= i < e2:
            words = line.split()
            if words and words[0].upper() in rename and not line.upper().startswith('AFIX'):
                line = rename[words[0].upper()] + line[len(words[0]):]
        if i == s1:
            out += ['RESI 1 PH'] + (['PART 1'] if part else [])
        if i == s2:
            out += (['PART 2'] if part else []) + ['RESI 2 PH']
        if i in (e1, e2):
            out += (['PART 0'] if part else []) + ['RESI 0']
        out.append(line)
    return '\n'.join(out) + '\n', names1


def as_afix_rings(text, which, code=66):
    """AFIX 66 before the first atom of each ring, AFIX 65 for the AFIX 0 between its atoms, AFIX 0 after the last."""
    ins = insfile.read(text)
    found = rings(ins)
    lines = text.splitlines()
    first = {a.index: a.record.first_line - 1 for a in ins.atoms}
    inserts, replaced = {}, {}
    for w in which:
        g = found[w]
        index = [first[x.index] for x in g]
        inserts.setdefault(index[0], []).append('AFIX %d' % code)
        for a, b in zip(index, index[1:]):
            for k in range(a + 1, b):
                if lines[k].split()[:2] == ['AFIX', '0']:
                    replaced[k] = 'AFIX %d' % (code // 10 * 10 + 5)
        k = index[-1] + len(g[-1].record.lines)
        if not lines[k].upper().startswith('AFIX'):
            inserts.setdefault(k, []).append('AFIX 0')
    out = []
    for i, line in enumerate(lines):
        out += inserts.get(i, [])
        out.append(replaced.get(i, line))
    return '\n'.join(out) + '\n'


def compare_one(tag, cif, make, cycles=25):
    d = cifref.read_deposit(ROOT / 'tests' / 'data' / 'cod' / (cif + '.cif'))
    text = shelxl.edited(d.res_text, drop=DROP, ls_cycles=cycles)
    text, add = make(text)
    c = compare.compare(shelxl.edited(text, add=add), d.hkl_text, WORK / tag, name='t', mem='2g')
    print('%s: %d rows, %d outside the criteria' % (tag, len(c.rows), len(c.failures)))
    for row in c.failures[:6]:
        print('   ', row.item, row.shelxl, row.takanawa, row.tolerance)
    return c


def main(argv):
    kind, cifs = argv[1], argv[2:]
    for cif in cifs:
        if kind.startswith('residues'):
            def make(text):
                converted, names = as_residues(text, part=kind.endswith('part'))
                add = [r.replace('@A', names[0]).replace('@B', names[-1]).replace('@1', names[0]).replace('@2', names[1])
                       .replace('@3', names[2]) for r in RESTRAINTS]
                return converted, add
            compare_one('%s_%s' % (kind, cif), cif, make)
        elif kind == 'rings':
            for which in ((0,), (0, 1)):
                compare_one('rings%d_%s' % (len(which), cif), cif, lambda t, w=which: (as_afix_rings(t, w), []))


if __name__ == '__main__':
    main(sys.argv)
