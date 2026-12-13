"""Small synthetic inputs of residues, PART and rigid rings for the comparisons with shelxl (nothing here is a real structure).

`Builder` writes a P1 structure of carbon atoms (and hydrogen atoms) from fragments placed in a cell; the reflections come from the
model itself (tests/shelxl/probe.hkl_text).
"""
import math
import random

import numpy as np

CELL = (18., 17., 19., 90., 90., 90.)


def rotation(axis, angle):
    axis = np.array(axis, float)
    axis /= np.linalg.norm(axis)
    a = math.cos(angle / 2)
    b, c, d = axis * math.sin(angle / 2)
    return np.array([[a*a+b*b-c*c-d*d, 2*(b*c-a*d), 2*(b*d+a*c)],
                     [2*(b*c+a*d), a*a+c*c-b*b-d*d, 2*(c*d-a*b)],
                     [2*(b*d-a*c), 2*(c*d+a*b), a*a+d*d-b*b-c*c]])


def chiral_centre(names=('C1', 'C2', 'C3', 'C4', 'C5', 'C6'), six=False):
    """A carbon C1 with three carbon partners at 1.53 A in a tetrahedral pattern; with `six`, C2 has two more (C5, C6)."""
    d = 1.53 / math.sqrt(3)
    directions = [(0, 0, 0), (1, 1, 1), (1, -1, -1), (-1, 1, -1)]
    atoms = [(n, 'C', np.array(v, float) * d) for n, v in zip(names, directions)]
    if six:
        atoms += [(names[4], 'C', (np.array((1, 1, 1)) + np.array((1, -1, 1))) * d),
                  (names[5], 'C', (np.array((1, 1, 1)) + np.array((-1, 1, 1))) * d)]
    return atoms


def toluene(hydrogen=True, methyl_h=False):
    """Ring C1 (ipso) to C6, methyl C7 on C1, and the ring hydrogen atoms H2 to H6 (the names of their carbon atoms plus one)."""
    atoms = [('C%d' % (i + 1), 'C', 1.39 * np.array([math.cos(math.radians(60 * i)), math.sin(math.radians(60 * i)), 0.]))
             for i in range(6)]
    atoms.append(('C7', 'C', np.array([1.39 + 1.51, 0., 0.])))
    if hydrogen:
        atoms += [('H%d' % (i + 1), 'H', 2.32 * np.array([math.cos(math.radians(60 * i)), math.sin(math.radians(60 * i)), 0.]))
                  for i in range(1, 6)]
    if methyl_h:
        # C7-H 0.96 A, C1-C7-H 109.5 degrees, one hydrogen atom perpendicular to the ring
        c7 = np.array([1.39 + 1.51, 0., 0.])
        for k, phi in enumerate((90., 210., 330.)):
            direction = np.array([math.cos(math.radians(70.5)), math.sin(math.radians(70.5)) * math.cos(math.radians(phi)),
                                  math.sin(math.radians(70.5)) * math.sin(math.radians(phi))])
            atoms.append(('H7' + 'ABC'[k], 'H', c7 + 0.96 * direction))
    return atoms


def cyclopentadienyl():
    """Ring C1 (ipso) to C5 with C-C 1.42 A, the substituent C6 on C1 and the hydrogen atoms H2 to H5."""
    radius = 1.42 / (2 * math.sin(math.pi / 5))
    unit = [np.array([math.cos(math.radians(72 * i)), math.sin(math.radians(72 * i)), 0.]) for i in range(5)]
    atoms = [('C%d' % (i + 1), 'C', radius * unit[i]) for i in range(5)]
    atoms.append(('C6', 'C', np.array([radius + 1.50, 0., 0.])))
    atoms += [('H%d' % (i + 1), 'H', (radius + 0.93) * unit[i]) for i in range(1, 5)]
    return atoms


def placed(fragment, matrix=None, shift=(0., 0., 0.), names=None):
    matrix = np.eye(3) if matrix is None else matrix
    return [((names or {}).get(n, n), e, matrix @ x + np.array(shift)) for n, e, x in fragment]


def atom_line(name, element, xyz, sof='11', u=0.05, jitter=None, cell=CELL):
    if jitter is not None:
        xyz = xyz + jitter
    sfac = {'C': 1, 'H': 2}[element]
    f = (xyz[0] / cell[0], xyz[1] / cell[1], xyz[2] / cell[2])
    head = '%-5s %d %.6f %.6f %.6f %s' % (name, sfac, f[0], f[1], f[2], sof)
    if isinstance(u, float):
        return head + ' %.5f' % u
    # six numbers: two on the line, four on its continuation (a line is at most 80 characters)
    return head + ' %.5f %.5f =\n    %.5f %.5f %.5f %.5f' % tuple(u[:2] + u[2:])


class Builder:
    """Lines of an input: `raw` lines and `atoms` placed with a small random shift (the same for the reflections' model)."""

    def __init__(self, title='synthetic', shake=0.0, seed=7, cycles=0, fvar='1 0.5', extra=(), latt=-1):
        self.lines, self.rng, self.shake, self.latt = [], random.Random(seed), shake, latt
        self.title, self.cycles, self.fvar, self.extra = title, cycles, fvar, list(extra)

    def raw(self, *lines):
        self.lines.extend(lines)
        return self

    def atoms(self, fragment, sof='11', u=0.05, aniso=False):
        for name, element, xyz in fragment:
            jitter = np.array([self.rng.uniform(-self.shake, self.shake) for _ in range(3)])
            if not np.any(xyz):
                jitter = jitter * 0          # an atom written with the coordinates 0 0 0 stays there
            value = u
            if aniso and element != 'H':
                value = [u + self.rng.uniform(-.012, .012) for _ in range(3)] + [self.rng.uniform(-.006, .006) for _ in range(3)]
            elif element == 'H':
                value = -1.2
            self.lines.append(atom_line(name, element, xyz, sof, value, jitter))
        return self

    def text(self, restraints=(), more=3):
        atoms = [l.split() for l in self.lines if len(l.split()) > 5 and l[0] != ' ' and not l.startswith(('PART', 'RESI', 'AFIX'))]
        n_c = sum(1 for w in atoms if w[1] == '1')
        n_h = sum(1 for w in atoms if w[1] == '2')
        head = ['TITL ' + self.title, 'CELL 0.71073 %g %g %g %g %g %g' % CELL, 'ZERR 1 .001 .001 .001 0 0 0', 'LATT %d' % self.latt,
                'SFAC C H', 'DISP C 0 0 0', 'DISP H 0 0 0', 'UNIT %d %d' % (n_c, n_h), 'L.S. %d' % self.cycles, 'WGHT .1 0',
                'FVAR ' + self.fvar, 'MORE %d' % more, 'BOND', *self.extra, *restraints]
        return '\n'.join(head + self.lines + ['HKLF 4', 'END', '']) + '\n'


SEPARATION = 1.0     # the factor of the shift between the two components (1.0: 0.8 A)


def guest(variant=0, methyl_h=False, five=False):
    """Toluene with the ring hydrogen atoms in an orientation of its own (variant 0, 1, 2 …): the second differs from the first by
    a turn about the ring normal and a shift of 0.8 A, which keeps the two sets of atoms apart and close."""
    base = cyclopentadienyl() if five else toluene(methyl_h=methyl_h)
    turn = rotation((0, 0, 1), math.radians(25 * variant))
    tilt = rotation((1, 0, 0), math.radians(5 * variant))
    return placed(base, tilt @ turn, (7.0 + 0.7 * SEPARATION * variant, 7.5 - 0.4 * SEPARATION * variant, 8.0 + 0.2 * SEPARATION * variant))


def disordered_guests(layout, restraints=(), shake=0.04, cycles=0, anisotropic=True, occupancy=(0.6, 0.4), names=None, hydrogen=True,
                      afix=True, latt=-1, inside=(), rigid=0, methyl=False, ring_start=0, ring_line='', after_ring='', five=False, zero=(), sump=False, ring_sof=None):
    """The input of two components of one guest. layout:
    `two_residues`  RESI 1 TOL with PART 1 (sof 21), RESI 2 TOL with PART 2 (sof -21)
    `one_residue`   RESI 1 TOL with PART 1 and PART 2 in it
    `no_residues`   PART 1 and PART 2 without RESI
    `numbered_negative`  as two_residues with PART -1 and -2
    The riding hydrogen atoms are written as AFIX 43 groups (ring) with their ideal coordinates."""
    b = Builder('two guests', shake=shake, cycles=cycles,
                fvar=('1 %g %g' % occupancy) if sump else ('1 %g' % occupancy[0]), latt=latt)
    second_sof = '31' if sump else '-21'

    def one(fragment, sof):
        ring = [a for a in fragment if a[0][0] == 'C']
        hs = {a[0]: a for a in fragment if a[0][0] == 'H'}
        size = len(ring) - 1 if five else 6
        if rigid:
            # AFIX 66 on the ring, its hydrogen atoms between the carbon atoms (AFIX 43 and AFIX 65 as shelxl writes them)
            b.raw(('AFIX %d %s' % (rigid, ring_line)).strip())
            order = ring[:size][ring_start:] + ring[:size][:ring_start]
            last = order[-1][0]
            for name, element, xyz in order:
                # `ring_sof`: the sof written on the ring atoms (11 where the AFIX line has the one that counts)
                b.atoms([(name, element, np.zeros(3) if name in zero else xyz)], sof=ring_sof or sof, u=0.06, aniso=anisotropic)
                h = hs.get('H' + name[1:])
                if h is not None and hydrogen:
                    b.raw('AFIX 43').atoms([h], sof=sof)
                    if name != last:
                        b.raw('AFIX %d' % (rigid // 10 * 10 + 5))
                    else:
                        b.raw('AFIX 0')
                elif name == last:
                    b.raw('AFIX 0')
            for name, element, xyz in ring[size:]:
                b.atoms([(name, element, xyz)], sof=sof, u=0.06, aniso=anisotropic)
                if methyl and not five:
                    b.raw('AFIX 137').atoms([hs[n] for n in ('H7A', 'H7B', 'H7C')], sof=sof).raw('AFIX 0')
            return
        for name, element, xyz in ring:
            b.atoms([(name, element, xyz)], sof=sof, u=0.06, aniso=anisotropic)
            h = hs.get('H' + name[1:])
            if h is not None and hydrogen:
                if afix:
                    b.raw('AFIX 43')
                b.atoms([h], sof=sof)
                if afix:
                    b.raw('AFIX 0')
            if name == 'C7' and methyl:
                b.raw('AFIX 137').atoms([hs[n] for n in ('H7A', 'H7B', 'H7C')], sof=sof).raw('AFIX 0')

    first, second = guest(0, methyl, five), guest(1, methyl, five)
    if layout == 'two_residues':
        b.raw('RESI 1 TOL', 'PART 1 21'); one(first, '21')
        b.raw('RESI 2 TOL', 'PART 2 ' + second_sof, *inside); one(second, second_sof)
        b.raw('PART 0', 'RESI 0')
    elif layout == 'numbered_negative':
        b.raw('RESI 1 TOL', 'PART -1 21'); one(first, '21')
        b.raw('RESI 2 TOL', 'PART -2 -21', *inside); one(second, '-21')
        b.raw('PART 0', 'RESI 0')
    elif layout == 'one_residue':
        b.raw('RESI 1 TOL', 'PART 1 21'); one(first, '21')
        b.raw('PART 2 -21', *inside); one(second, '-21')
        b.raw('PART 0', 'RESI 0')
    elif layout == 'single':
        one(first, '11')
    elif layout == 'single_partial':
        one(first, '21')
    elif layout == 'no_residues':
        b.raw('PART 1 21'); one(first, '21')
        b.raw('PART 2 -21', *inside); one(second, '-21')
        b.raw('PART 0')
    return b


def disordered_chain(layout='distinct', shake=0.0, cycles=0, latt=1, restraints=()):
    """A zigzag chain of carbon atoms (anisotropic, no hydrogen) with a disordered stretch, for the ranges `A > B` over PARTs.
    layout:
    `distinct`     A1 A2 A3 (PART 0), B1 B2 B3 B4 (PART 1), C1 C2 C3 C4 (PART 2), D1 D2 D3 (PART 0): no name in two PARTs
    `interleaved`  A1 A2 A3, B1 B2 (PART 1), C1 C2 (PART 2), B3 B4 (PART 1), C3 C4 (PART 2), D1 D2 D3
    `repeated`     A1 A2 A3, B1 B2 B3 B4 (PART 1), B1 B2 B3 B4 (PART 2), D1 D2 D3: the names of both PARTs are the same
    """
    points = [np.array((4., 5., 5.)) + np.array((1.25 * i, 0.55 * (i % 2), 0.12 * (i % 3))) for i in range(10)]
    shift = np.array((0.3, 0.55, 0.3))
    b = Builder('part ranges', shake=shake, cycles=cycles, fvar='1 0.5', latt=latt)

    def atom(name, k, sof='11', moved=False):
        b.atoms([(name, 'C', points[k] + (shift if moved else 0))], sof=sof, u=0.05, aniso=True)

    for i in range(3):
        atom('A%d' % (i + 1), i)
    first, second = ('B', 'B') if layout == 'repeated' else ('B', 'C')
    if layout == 'interleaved':
        order = [(1, '21', 'B', (0, 1), False), (2, '-21', 'C', (0, 1), True), (1, '21', 'B', (2, 3), False),
                 (2, '-21', 'C', (2, 3), True)]
    else:
        order = [(1, '21', first, (0, 1, 2, 3), False), (2, '-21', second, (0, 1, 2, 3), True)]
    for part, sof, prefix, which, moved in order:
        b.raw('PART %d %s' % (part, sof))
        for i in which:
            atom('%s%d' % (prefix, i + 1), 3 + i, sof, moved)
    b.raw('PART 0')
    for i in range(3):
        atom('D%d' % (i + 1), 7 + i)
    return b
