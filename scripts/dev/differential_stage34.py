"""Differential cases against SHELXL for stages 3 and 4 (step 29, D57, third round).

Run from the repository root with PYTHONPATH=src:scripts/dev and the main checkout's Python.  Every seed
makes one synthetic .ins and .hkl: a crystal system, one main feature of stage 3 or 4 (F1 .. F12), a
second feature, stage 2 restraints and a few other instructions (the plan table PLAN below is written out
and registered before the first SHELXL run; docs/findings/differential-stage34.md).  The reflections come
from the "true" model (twin fraction, extinction, solvent), the refinement starts from a shifted copy.
All output is under out/diff29/; the programs always get separate directories.

    differential_stage34.py --list                      seed -> system, features, restraints
    differential_stage34.py --check [--seeds ...]       what takanawa accepts (no SHELXL)
    differential_stage34.py --seeds 0 1 2 --cycles 0    run SHELXL and takanawa and compare
"""
from __future__ import annotations

import argparse
import json
import math
import os
import random
import re
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(ROOT / 'tests/shelxl'))

import probe_dfix_final as final                       # noqa: E402
import probe_dfix_weights as p                         # noqa: E402
import probe_silent_input_3 as audit                   # noqa: E402
from cctbx import sgtbx, uctbx                         # noqa: E402
from takanawa import fourier_data, job                 # noqa: E402
from takanawa.dev import shelxl                        # noqa: E402
from takanawa.shelx import build, insfile, policy      # noqa: E402

OUT = ROOT / 'out/diff29'
RUN_LOG = OUT / 'shelxl_runs.txt'

# ---------------------------------------------------------------------------------------------
# systems: Hermann-Mauguin symbol and cell.  Only space groups with the centre of symmetry at the
# origin, so that LATT 1 and the proper operations as SYMM describe them.

CELLS = dict(tri=(14, 15, 16, 75, 105, 80), mono=(14, 15, 16, 90, 110, 90), orth=(14, 15, 16, 90, 90, 90),
             tet=(18, 18, 20, 90, 90, 90), hex=(18, 18, 19, 90, 90, 120), cub=(18, 18, 18, 90, 90, 90),
             pseudo_tet=(11.0, 11.0, 12.5, 90, 90, 90), pseudo_hex=(9.0, 9.0, 12.0, 90, 90, 60))
SYSTEMS = {
    'P-1': ('P -1', 'tri'), 'P1': ('P 1', 'tri'),
    'P21/c': ('P 1 21/c 1', 'mono'), 'P21': ('P 1 21 1', 'mono'), 'P2': ('P 1 2 1', 'mono'),
    'Pm': ('P 1 m 1', 'mono'), 'P2/m': ('P 1 2/m 1', 'mono'),
    'Pbca': ('P b c a', 'orth'), 'P212121': ('P 21 21 21', 'orth'), 'P222': ('P 2 2 2', 'orth'),
    'P4/m': ('P 4/m', 'tet'), 'P41212': ('P 41 21 2', 'tet'), 'P4': ('P 4', 'tet'),
    'P-3': ('P -3', 'hex'), 'P3': ('P 3', 'hex'), 'P6/m': ('P 6/m', 'hex'),
    'Pa-3': ('P a -3', 'cub'), 'P213': ('P 21 3', 'cub'),
    'P212121t': ('P 21 21 21', 'pseudo_tet'), 'P-1h': ('P -1', 'pseudo_hex'),
}
CRYSTAL_SYSTEM = dict(tri='triclinic', mono='monoclinic', orth='orthorhombic', tet='tetragonal',
                      hex='hexagonal', cub='cubic', pseudo_tet='orthorhombic (a = b)',
                      pseudo_hex='triclinic (a = b, gamma 60)')


class System:
    def __init__(self, key, as_symm=False, cell=None):
        symbol, cell_key = SYSTEMS[key]
        self.key = key
        self.group = sgtbx.space_group_info(symbol).group()
        self.cell = cell or CELLS[cell_key]
        self.crystal = CRYSTAL_SYSTEM[cell_key]
        self.centric = self.group.is_centric()
        assert not self.centric or self.group.is_origin_centric(), key
        self.as_symm = as_symm
        ops = [str(op).upper() for op in self.group if str(op).lower() != 'x,y,z']
        if self.centric and not as_symm:
            ops = [str(op).upper() for op in self.group
                   if op.r().determinant() == 1 and str(op).lower() != 'x,y,z']
        self.latt = 1 if (self.centric and not as_symm) else -1
        self.symm = ops
        self.z = self.group.order_z()
        self.uc = uctbx.unit_cell(self.cell)
        self.full_ops = [(np.array(op.r().as_double()).reshape(3, 3), np.array(op.t().as_double()))
                         for op in self.group]
        self.polar = any(m == 0 for _, m in
                         ((tuple(v.v), v.m) for v in sgtbx.structure_seminvariants(self.group)
                          .vectors_and_moduli()))

    def label(self):
        s = SYSTEMS[self.key][0]
        return s + (' (centre written as SYMM)' if self.as_symm else '')


# ---------------------------------------------------------------------------------------------
# the molecule: the 6-atom motif of the earlier surveys (C1 .. C5 and O6; C3 has three neighbours),
# once or twice, placed at random off every symmetry element

MOTIF = np.array([(2, 2, 2), (3.45, 2, 2), (4.25, 3.2, 2.18), (5.5, 3.1, 2), (4.25, 4.6, 2.5), (6, 5, 5)])
COPY_SHIFT = np.array((5.88, 5.25, 4.96))
NAMES = ['C1', 'C2', 'C3', 'C4', 'C5', 'O6', 'C7', 'C8', 'C9', 'C10', 'C11', 'O12']
MIN_IMAGE = 2.5          # A, between any atom and a symmetry image of any atom


def random_rotation(rng):
    q = np.array([rng.gauss(0, 1) for _ in range(4)])
    q /= np.linalg.norm(q)
    a, b, c, d = q
    return np.array([[a*a+b*b-c*c-d*d, 2*(b*c-a*d), 2*(b*d+a*c)],
                     [2*(b*c+a*d), a*a-b*b+c*c-d*d, 2*(c*d-a*b)],
                     [2*(b*d-a*c), 2*(c*d+a*b), a*a-b*b-c*c+d*d]])


SHIFTS = [np.array((i, j, k)) for i in (-1, 0, 1) for j in (-1, 0, 1) for k in (-1, 0, 1)]


def image_matrix(system, frac):
    """D[i, j]: the smallest distance (A) between atom i and a symmetry image of atom j (any operation
    of the space group with any lattice translation, except the identity at the molecule's own
    translation, which is the atom itself).  Coordinates are not wrapped: the molecule may cross the
    cell edge, and the identity compares atoms of the molecule only through other lattice translations."""
    orth = np.array(system.uc.orthogonalization_matrix()).reshape(3, 3)
    n = len(frac)
    best = np.full((n, n), 1e9)
    for r, t in system.full_ops:
        images = frac @ r.T + t
        delta = frac[:, None, :] - images[None, :, :]
        base = np.round(delta)
        delta0 = delta - base
        identity = np.allclose(r, np.eye(3)) and np.allclose(t, 0)
        for shift in SHIFTS:
            vec = delta0 + shift
            dist = np.linalg.norm(vec @ orth.T, axis=2)
            if identity:
                own = np.all(np.isclose(base + shift, 0), axis=2)        # i and j as placed
                dist = np.where(own, 1e9, dist)
            best = np.minimum(best, dist)
    return best


def closest_image(system, frac):
    return float(image_matrix(system, np.asarray(frac)).min())


def place(system, template, rng, trials=4000, minimum=MIN_IMAGE):
    """Fractional sites of the template (A, orthogonal frame) at a random orientation and place in
    the cell, with every image farther than `minimum`."""
    centre = template.mean(axis=0)
    for _ in range(trials):
        rot = random_rotation(rng)
        cart = (template - centre) @ rot.T
        frac0 = np.array(system.uc.fractionalize((0, 0, 0)))
        shift = np.array([rng.random() for _ in range(3)])
        frac = np.array([system.uc.fractionalize(tuple(c)) for c in cart]) + shift
        if closest_image(system, frac) >= minimum:
            return frac
    raise ValueError('no placement found in %s' % system.key)


def template_for(n_atoms, ring=False):
    if n_atoms <= 6:
        base = MOTIF.copy()
    else:
        base = np.vstack([MOTIF, MOTIF + COPY_SHIFT])
    return base


def jitter_cart(rng, n, size):
    return np.array([[rng.gauss(0, size) for _ in range(3)] for _ in range(n)])


def aniso_u(i, scale):
    return ['%.6f' % (v * scale) for v in (.025 + i*.003, .035 + i*.002, .045 - i*.002,
                                            .002 + i*.001, .003 - i*.001, -.001 + i*.001)]


class Atom(dict):
    """name, sfac (1-based index), xyz (3 numbers or codes), sof, u (strings), pre, post (lines)."""


def new_atom(name, sfac, xyz, u, sof='11', pre=(), post=()):
    return Atom(name=name, sfac=sfac, xyz=list(xyz), sof=sof, u=list(u), pre=list(pre), post=list(post),
                free_site=[True, True, True], free_u=True, same_site_as=None)


def atom_line(a, xyz=None, u=None):
    xyz = xyz if xyz is not None else a['xyz']
    u = u if u is not None else a['u']
    fields = ['%s %d' % (a['name'], a['sfac'])]
    fields += [('%.6f' % v) if not isinstance(v, str) else v for v in xyz]
    fields.append(a['sof'])
    if len(u) == 1:
        return ' '.join(fields + list(u))
    return ' '.join(fields + list(u[:2])) + ' =\n ' + ' '.join(u[2:])


def plain(value):
    """True for a coordinate or U that is a plain number (not a code 10 + p, 20 + p ..., not -k)."""
    try:
        v = float(value)
    except (TypeError, ValueError):
        return False
    return -4.0 < v < 4.0


# ---------------------------------------------------------------------------------------------
# the context of one seed

ELEMENTS = ['C', 'O', 'H']
DEFAULT_DISP = {'C': (0.0, 0.0), 'O': (0.0, 0.0), 'H': (0.0, 0.0)}
ANOMALOUS = {'C': (.2, .5), 'O': (.4, .9), 'H': (0.0, 0.0)}


class Ctx:
    def __init__(self, seed, spec):
        self.seed, self.spec = seed, spec
        self.rng = random.Random(1000 + seed)
        self.system = System(spec['sys'], as_symm=spec.get('symm_inversion', False),
                             cell=spec.get('cell'))
        self.atoms = []
        self.model_lines = []        # constraints that define the model (EADP, EXYZ, HFIX, TEMP, ...)
        self.refine_lines = []       # restraints and the instructions that only drive the refinement
        self.fvar_true = [.8]
        self.fvar_start = [.8]
        self.hklf = 'HKLF 4'
        self.wght = 'WGHT .03 .5'
        self.disp = dict(DEFAULT_DISP)
        self.data = dict(kind='plain', dmin=1.1)
        self.short = 0               # the cycles of the short run: 0 or 1 (1 where L.S. 0 is refused)
        self.start_jitter = 0.05     # A, rms of the shift of the start
        self.features = []
        self.restraints = []
        self.misc = []
        self.expect_refused = False
        self.noisy_sites = None
        self.eadp_pairs = []
        self.exyz_pairs = []
        self.twin_start = None
        self.twin_true = None
        self.extra_text = {}
        self.exact_replace = []

    # ---- the atoms ----
    def atom(self, name):
        for a in self.atoms:
            if a['name'] == name:
                return a
        raise KeyError(name)

    def sfac_line(self):
        return 'SFAC C O H'

    # ---- rendering ----
    def unit_line(self):
        z = self.system.z
        n = {1: 0.0, 2: 0.0, 3: 0.0}
        for a in self.atoms:
            if a['sfac'] == 3:
                n[3] += 1
                continue
            w = 1.0
            if a['sof'] in ('10.5',):
                w = .5
            elif a['sof'] in ('10.25',):
                w = .25
            elif a['sof'].startswith(('2', '3')) and len(a['sof']) == 2:
                idx = int(a['sof'][0]) - 1
                w = abs(self.fvar_true[idx]) if idx < len(self.fvar_true) else 1.0
            elif a['sof'].startswith('-'):
                w = 1.0 - self.fvar_true[min(int(a['sof'][1]) - 1, len(self.fvar_true) - 1)]
            n[a['sfac']] += w
        hydrogens = sum(2 if 'HFIX 23' in l else 1 if 'HFIX 43' in l else 0
                        for l in self.model_lines)
        n[3] += hydrogens
        return 'UNIT ' + ' '.join(str(max(0, int(round(z * v)))) for v in (n[1], n[2], n[3]))

    def exact_text(self, cycles):
        """The input started from the true model (no shift of the atoms, the true free variables and
        the true values of BASF, EXTI): the first cycle moves almost nothing, so that L.S. 1 can be
        compared (docs/findings/differential-stage34.md, the supplement of the short run)."""
        saved = (self.start_atoms, self.fvar_start)
        self.start_atoms = lambda: self.atoms
        self.fvar_start = self.fvar_true
        try:
            text = self.render('start', cycles)
        finally:
            self.start_atoms, self.fvar_start = saved
            del self.__dict__['start_atoms']
        for old, new in self.exact_replace:
            assert old in text, (old, text)
            text = text.replace(old, new, 1)
        return text

    def render(self, version, cycles, with_refine=True):
        """version 'true' or 'start'.  The true text has no restraints and no refinement-only lines."""
        s = self.system
        true = version == 'true'
        lines = ['TITL differential stage34 seed %d' % self.seed,
                 'CELL .71073 ' + ' '.join('%g' % v for v in s.cell),
                 'ZERR %d .001 .001 .001 0 0 0' % max(1, s.z // 2),
                 'LATT %d' % s.latt]
        lines += ['SYMM ' + op for op in s.symm]
        lines += [self.sfac_line()]
        for el in ELEMENTS:
            f1, f2 = self.disp[el]
            lines.append('DISP %s %g %g 0' % (el, f1, f2))
        lines += [self.unit_line(), 'L.S. %d' % cycles]
        if with_refine and not true:
            lines += self.refine_lines
        lines.append(self.wght)
        lines += self.model_lines
        fvar = self.fvar_true if true else self.fvar_start
        lines.append('FVAR ' + ' '.join('%g' % v for v in fvar))
        atoms = self.atoms if true else self.start_atoms()
        for a in atoms:
            lines += a['pre']
            lines.append(atom_line(a))
            lines += a['post']
        lines += [self.hklf if not true else 'HKLF 4', 'END', '']
        text = '\n'.join(lines)
        for old, new in self.extra_text.get(version, []):
            assert old in text, (old, text)
            text = text.replace(old, new, 1)
        return text

    def start_atoms(self):
        if hasattr(self, '_start'):
            return self._start
        rng = random.Random(5000 + self.seed)
        uc = self.system.uc
        out = []
        by_name = {}
        for a in self.atoms:
            b = Atom(a)
            b['xyz'] = list(a['xyz'])
            b['u'] = list(a['u'])
            if a.get('same_site_as'):
                master = by_name[a['same_site_as']]
                b['xyz'] = list(master['xyz'])
            elif a['sfac'] != 3 and self.start_jitter:
                shift = np.array([rng.gauss(0, self.start_jitter) for _ in range(3)])
                frac = np.array(uc.fractionalize(tuple(shift)))
                for k in range(3):
                    if a['free_site'][k] and plain(b['xyz'][k]):
                        b['xyz'][k] = float(b['xyz'][k]) + float(frac[k])
            if a['free_u'] and a['sfac'] != 3:
                f = 1 + rng.gauss(0, .08)
                b['u'] = [('%.6f' % (float(v) * f)) if plain(v) and float(v) > 0 and a.get('scale_u', True)
                          and not a.get('keep_u') else v for v in a['u']]
            out.append(b)
            by_name[a['name']] = b
        for b in out:
            if b.get('same_u_as'):
                b['u'] = list(by_name[b['same_u_as']]['u'])
        self._start = out
        return out

    def true_text(self):
        return self.render('true', 0)

    def start_text(self, cycles):
        return self.render('start', cycles)


# ---------------------------------------------------------------------------------------------
# features.  Each one edits the context: atoms, model lines (constraints that define the model),
# refine lines (restraints and instructions that only drive the refinement), free variables and data.

def code(m, p_value):
    """The code of free variable m with the number p: 10 m + p (e.g. 20.05)."""
    return '%g' % (10 * m + p_value)


def new_fv(ctx, true, start):
    ctx.fvar_true.append(true)
    ctx.fvar_start.append(start)
    return len(ctx.fvar_true)


def U6(*values):
    return ['%s' % v for v in values]


def f_eadp(ctx, names=('C1', 'C2'), iso=False, chain=False, rng_form=False):
    if iso:
        for k, n in enumerate(names):
            a = ctx.atom(n)
            a['u'] = ['%.4f' % (0.030 + 0.006 * k)]
    if rng_form:
        ctx.model_lines.append('EADP %s > %s' % (names[0], names[-1]))
    elif chain:
        for a, b in zip(names, names[1:]):
            ctx.model_lines.append('EADP %s %s' % (a, b))
    else:
        ctx.model_lines.append('EADP ' + ' '.join(names))
    ctx.eadp_pairs.append(tuple(names))
    for n in names[1:]:
        ctx.atom(n)['same_u_as'] = names[0]


def f_cu(ctx, name='C1', kind='aniso', fv=None, true=.6, start=.55, p_diag=.05):
    """Free-variable U (D-94): aniso with the diagonal on one variable and the rest fixed at 0, or iso."""
    m = fv or new_fv(ctx, true, start)
    a = ctx.atom(name)
    if kind == 'iso':
        a['u'] = [code(m, .05)]
    elif kind == 'aniso':
        a['u'] = [code(m, p_diag)] * 3 + ['10', '10', '10']
    elif kind == 'aniso2':
        m2 = new_fv(ctx, .7, .65)
        a['u'] = [code(m, p_diag), code(m2, .05), code(m, p_diag), '10', '10', '10']
    elif kind == 'aniso_fixed':       # coded diagonal, one off-diagonal fixed at a value
        a['u'] = [code(m, p_diag), code(m, .06), code(m, .07), '10', '10.002', '10']
    a['keep_u'] = True
    return m


def f_pfu(ctx, name='C4', fixed=('U23',)):
    """A Uij fixed (10 + p) and the others free (D-94)."""
    a = ctx.atom(name)
    idx = dict(U11=0, U22=1, U33=2, U23=3, U13=4, U12=5)
    u = list(a['u'])
    for field in fixed:
        i = idx[field]
        u[i] = '%.3f' % (10 + float(u[i]))
    a['u'] = u
    a['keep_fixed'] = [idx[f] for f in fixed]


def f_pfx(ctx, name='C2', fixed='x'):
    """Coordinates partly fixed at their values (10 + p), D-101."""
    a = ctx.atom(name)
    for ch in fixed:
        k = 'xyz'.index(ch)
        v = float(a['xyz'][k])
        a['xyz'][k] = '%.6f' % (10 + v)
        a['free_site'][k] = False


def _frac_of(ctx, cart):
    return list(ctx.system.uc.fractionalize(tuple(cart)))


def ensure_part_layout(ctx, kind):
    """'dis': C7 PART 1 (fv), C8 PART 2 (fv), C9 PART 0 and SUMP; 'fix': PART 1 10.5 / PART 2 10.5."""
    a7, a8, a9 = ctx.atom('C7'), ctx.atom('C8'), ctx.atom('C9')
    if kind == 'dis':
        m2 = new_fv(ctx, .6, .55)
        m3 = new_fv(ctx, .4, .45)
        a7['pre'] += ['PART 1 %d' % (10 * m2 + 1)]
        a8['pre'] += ['PART 2 %d' % (10 * m3 + 1)]
        a9['pre'] += ['PART 0']
        ctx.refine_lines.append('SUMP 1 .01 1 %d 1 %d' % (m2, m3))
    elif kind == 'fix':
        a7['pre'] += ['PART 1 10.5']
        a8['pre'] += ['PART 2 10.5']
        a9['pre'] += ['PART 0']
    elif kind == 'one':           # C3 alone in PART 1, the rest PART 0 (the pairs table's form)
        a3, a4 = ctx.atom('C3'), ctx.atom('C4')
        a3['pre'] += ['PART 1']
        a4['pre'] += ['PART 0']


def f_part(ctx, kind='dis'):
    ensure_part_layout(ctx, kind)


def f_fvsof(ctx, name='O12', true=.7, start=.65, fv=None):
    m = fv or new_fv(ctx, true, start)
    ctx.atom(name)['sof'] = '%d1' % m
    return m


def f_hfix(ctx, parent='C2', code_='23'):
    ctx.model_lines.append('HFIX %s %s' % (code_, parent))
    ctx.hfix = True


def f_exyz(ctx, occ='fix', pair=('C5', 'O6'), eadp=True, parts=False):
    """A mixed site: the second atom on the first one's site, EXYZ and EADP (D-95, D-112)."""
    a, b = ctx.atom(pair[0]), ctx.atom(pair[1])
    b['xyz'] = list(a['xyz'])
    b['same_site_as'] = a['name']
    if occ == 'fix':
        a['sof'], b['sof'] = '10.5', '10.5'
    elif occ == 'fv':
        m = new_fv(ctx, .6, .5)
        a['sof'], b['sof'] = '%d1' % m, '-%d1' % m
    elif occ == 'part':
        m2 = new_fv(ctx, .6, .55)
        m3 = new_fv(ctx, .4, .45)
        a['pre'] += ['PART 1']
        b['pre'] += ['PART 2']
        a['sof'], b['sof'] = '%d1' % m2, '%d1' % m3
        ctx.refine_lines.append('SUMP 1 .01 1 %d 1 %d' % (m2, m3))
        # the atom after the pair goes back to PART 0
        nxt = ctx.atoms[ctx.atoms.index(b) + 1] if ctx.atoms.index(b) + 1 < len(ctx.atoms) else None
        if nxt is not None:
            nxt['pre'] += ['PART 0']
        else:
            b['post'] += ['PART 0']
    ctx.model_lines.append('EXYZ %s %s' % pair)
    ctx.exyz_pairs.append(pair)
    if eadp:
        ctx.model_lines.append('EADP %s %s' % pair)
        b['same_u_as'] = a['name']
        # the atoms of one site: iso pairs get a common U
    ctx.short = 1


def f_anis_base(ctx, names=('C5', 'O6'), u=.035):
    """Atoms that start isotropic (ANIS makes them anisotropic)."""
    for n in names:
        ctx.atom(n)['u'] = ['%.4f' % u]


def f_misc(ctx, what):
    if what == 'omit_hkl':
        ctx.refine_lines.append('OMIT 1 0 0')
    elif what == 'omit_s':
        ctx.refine_lines.append('OMIT -3 100')
    elif what == 'shel':
        ctx.refine_lines.append('SHEL 10 1.3')
    elif what == 'xnpd':
        ctx.refine_lines.append('XNPD .001')
    elif what == 'anis':
        ctx.refine_lines.append('ANIS C5 O6')
    elif what == 'anis_all':
        ctx.refine_lines.append('ANIS')
    elif what == 'temp':
        ctx.model_lines.append('TEMP -100')
    elif what == 'conn':
        ctx.refine_lines.append('CONN 12 C3')
    elif what == 'bind':
        ctx.refine_lines.append('BIND C4 C5')
    elif what == 'damp':
        ctx.refine_lines.append('DAMP 5 10')
    elif what == 'hklf_s':
        ctx.hklf = 'HKLF 4 .5'
    elif what == 'wght_ab':
        ctx.wght = 'WGHT .1 2'
    elif what == 'bond':
        ctx.refine_lines.append('BOND')
    else:
        raise KeyError(what)
    ctx.misc.append(what)


# ---- stage 2 restraints (the lines of differential_stage2) ----

def restraint_line(name, copy=1):
    """The stage 2 restraint on copy 1 (atoms C1 .. O6) or copy 2 (C7 .. O12)."""
    d = 0 if copy == 1 else 6

    def n(i):
        return NAMES[i - 1 + d]
    lines = {
        'DFIX': 'DFIX 1.6 .04 %s %s' % (n(1), n(2)),
        'DANG': 'DANG 2.5 .08 %s %s' % (n(1), n(3)),
        'SADI': 'SADI .04 %s %s %s %s' % (n(1), n(2), n(2), n(3)),
        'FLAT': 'FLAT .1 %s %s %s %s' % (n(1), n(2), n(3), n(4)),
        'SIMU': 'SIMU .01 .02 2 %s %s %s' % (n(1), n(2), n(3)),
        'ISOR': 'ISOR .02 .04 %s' % n(5),
        'DELU': 'DELU .01 .02 %s %s' % (n(1), n(2)),
        'RIGU': 'RIGU .004 .008 %s %s' % (n(1), n(2)),
        'CHIV': 'CHIV 0 .1 %s' % n(3),
    }
    return lines[name]


def add_restraints(ctx, names):
    for item in names:
        name, copy = (item, 1) if isinstance(item, str) else item
        if name == 'SAME':
            a = ctx.atom('C7')
            a['pre'] = ['SAME C1 > O6'] + a['pre']
            ctx.restraints.append('SAME')
            continue
        ctx.refine_lines.append(restraint_line(name, copy))
        ctx.restraints.append(name if copy == 1 else '%s(2)' % name)



# ---- special positions: explicit chains (A, orthogonal frame, element through the origin) ----

CHAIN_AXIS = np.array([(0, 2, 0), (1.4, 2.2, .5), (2.6, 3.0, .9), (3.9, 3.4, 1.5), (5.0, 4.4, 1.7), (6.1, 5.0, 2.5)])
CHAIN_MIRROR = np.array([(0, 0, 0), (.7, 1.25, .45), (1.9, 2.0, .8), (3.2, 2.45, 1.3), (4.2, 3.4, 1.5), (5.3, 4.0, 2.2)])
# the first atom general at 1.3 A from the axis, the second (the negative PART) 0.06 A from it
CHAIN_NEAR = np.array([(1.2, 1.9, .35), (.06, 2.85, .04), (1.3, 3.7, .1), (2.5, 4.4, .6), (3.7, 5.2, 1.0), (4.9, 5.9, 1.6)])
CHAIN_NEARM = CHAIN_NEAR[:, [1, 0, 2]]       # the same chain with the near atom 0.06 A from the plane y = 0


def rotate_about_y(cart, phi):
    c, s = math.cos(phi), math.sin(phi)
    r = np.array([[c, 0, s], [0, 1, 0], [-s, 0, c]])
    return cart @ r.T


def special_molecule(ctx, element, chain=None, special=(0,), rotate=True, shift=None):
    """The 6 atoms on an explicit chain; element 'axis' (2 along b), 'mirror' (y = 0), 'inversion'
    (centre at the origin), 'near' (negative-PART atom near the axis)."""
    s = ctx.system
    if chain is None:
        chain = dict(axis=CHAIN_AXIS, mirror=CHAIN_MIRROR, inversion=CHAIN_AXIS - np.array((0, 2, 0)),
                     near=CHAIN_NEAR, near_mirror=CHAIN_NEARM)[element]
    cart = chain.copy()
    phi = ctx.rng.uniform(0, 2 * math.pi) if rotate else 0.0
    cart = rotate_about_y(cart, phi)
    if shift is not None:
        cart = cart + np.array(shift)
    frac = np.array([s.uc.fractionalize(tuple(c)) for c in cart])
    for i in special:
        if element == 'axis':
            frac[i][0], frac[i][2] = 0.0, 0.0
        elif element == 'mirror':
            frac[i][1] = 0.0
        elif element == 'inversion':
            frac[i][:] = 0.0
    ctx.special_idx = set(special)
    ctx.special_frac = frac
    for i, f in enumerate(frac):
        elem_o = NAMES[i].startswith('O')
        u = aniso_u(i, ctx.spec.get('uscale', 1.0))
        a = new_atom(NAMES[i], 2 if elem_o else 1, f, u)
        ctx.atoms.append(a)
    if element in ('axis', 'mirror', 'inversion'):
        a = ctx.atoms[special[0]]
        a['sof'] = '10.5'
        a['xyz'] = [float(v) for v in frac[special[0]]]
        if element == 'inversion':
            a['xyz'] = [0.0, 0.0, 0.0]
            a['free_site'] = [False] * 3
        elif element == 'axis':
            a['u'] = ['0.025', '0.035', '0.045', '0', '0.001', '0']
            a['free_site'] = [False, True, False]
            a['free_u'] = False
        else:
            a['u'] = ['0.025', '0.035', '0.045', '0', '0.001', '0']
            a['free_site'] = [True, False, True]
            a['free_u'] = False
    return frac


def f_sp(ctx, element='axis'):
    special_molecule(ctx, element)
    ctx.natoms = 6


def f_np(ctx, element='near', name='C2', sof='11'):
    """The negative-PART atom near a special position (D-99).  The near atom is C2: iso, PART -1;
    C3 starts PART 0 again."""
    special_molecule(ctx, element, special=())
    a = ctx.atom(name)
    a['u'] = ['0.040']
    a['pre'] += ['PART -1']
    a['sof'] = sof
    # the start keeps the coordinates that fix the distance from the element: near it, not on it
    a['free_site'] = [False, True, False] if element == 'near' else [True, False, True]
    ctx.atom('C3')['pre'] += ['PART 0']
    a['keep_site'] = True
    ctx.natoms = 6


def f_afix_ring(ctx, m=6, n=6, d=None, hydrogen=False):
    """A fitted ring in a general position (AFIX m n).  m = 10, 11 are asked for but refused."""
    base = MOTIF.copy()
    if m in (5, 10):
        r = 1.42 / (2 * math.sin(math.pi / 5))
        ang = [2 * math.pi * i / 5 for i in range(5)]
        ring = [(r * math.cos(t), r * math.sin(t), 0.0) for t in ang]
        if m == 10:
            ring += [((r + 1.5) * math.cos(t), (r + 1.5) * math.sin(t), 0.0) for t in ang]
    elif m == 6:
        r = 1.39
        ring = [(r * math.cos(t), r * math.sin(t), 0.0) for t in (2 * math.pi * i / 6 for i in range(6))]
    else:                      # naphthalene (m = 11), perimeter order
        ring = [(0, .71, 0), (1.22, 1.40, 0), (2.44, .71, 0), (2.44, -.71, 0), (1.22, -1.40, 0), (0, -.71, 0),
                (-1.22, -1.40, 0), (-2.44, -.71, 0), (-2.44, .71, 0), (-1.22, 1.40, 0)]
    ring = np.array(ring)
    ax, ay = math.radians(20), math.radians(30)
    rx = np.array([[1, 0, 0], [0, math.cos(ax), -math.sin(ax)], [0, math.sin(ax), math.cos(ax)]])
    ry = np.array([[math.cos(ay), 0, math.sin(ay)], [0, 1, 0], [-math.sin(ay), 0, math.cos(ay)]])
    ring = ring @ rx.T @ ry.T + np.array((10.5, 9.5, 9.0))
    template = np.vstack([base, ring])
    frac = place(ctx.system, template, ctx.rng)
    for i in range(6):
        elem_o = NAMES[i].startswith('O')
        ctx.atoms.append(new_atom(NAMES[i], 2 if elem_o else 1, frac[i], aniso_u(i, 1.0)))
    ring_atoms = []
    for j in range(len(ring)):
        a = new_atom('C3%d' % (j + 1) if j < 9 else 'C40', 1, frac[6 + j], ['0.040'])
        ctx.atoms.append(a)
        ring_atoms.append(a)
    code_ = '%d%d' % (m, n)
    line = 'AFIX ' + code_ + ((' %g' % d) if d else '')
    ring_atoms[0]['pre'] += [line]
    ring_atoms[-1]['post'] += ['AFIX 0']
    if hydrogen:
        ring_atoms[-1]['post'] += ['AFIX 43', 'H%s 3 0 0 0 11 -1.2' % ring_atoms[-1]['name'][1:], 'AFIX 0']
    ctx.natoms = 6 + len(ring)
    ctx.afix = (m, n)
    if m in (10, 11):
        ctx.expect_refused = True
    ctx.start_jitter = 0.04


def f_itwin(ctx, true=.3, start=.2, basf=True, explicit=False):
    ctx.disp = dict(ANOMALOUS)
    ctx.refine_lines.append('TWIN -1 0 0 0 -1 0 0 0 -1 2' if explicit else 'TWIN')
    if basf:
        ctx.refine_lines.append('BASF %g' % start)
        ctx.exact_replace.append(('BASF %g' % start, 'BASF %g' % true))
    ctx.data = dict(kind='twin', fraction=true if basf else .5, dmin=1.2)
    ctx.short = 1
    ctx.twin_kind = 'inversion'


def f_exti(ctx, true=.05, start=.02):
    ctx.refine_lines.append('EXTI %g' % start)
    ctx.exact_replace.append(('EXTI %g' % start, 'EXTI %g' % true))
    if ctx.data.get('kind') == 'gtwin':       # the data are those of the twin, with the extinction
        ctx.data['exti'] = true
    else:
        ctx.data = dict(kind='exti', x=true, dmin=1.2)


def f_swat(ctx, g=.5, u=3.0, start=(.5, 3.0)):
    ctx.refine_lines.append('SWAT %g %g' % start)
    ctx.data = dict(kind='swat', g=g, u=u, dmin=1.2)


GTWIN = {
    'A2': dict(matrix=(0, 1, 0, 1, 0, 0, 0, 0, -1), n=2, line='TWIN 0 1 0 1 0 0 0 0 -1 2', basf=[.3], sys='P212121t'),
    'A2s': dict(matrix=(0, 1, 0, 1, 0, 0, 0, 0, -1), n=2, line='TWIN 0 1 0 1 0 0 0 0 -1', basf=[.3], sys='P212121t'),
    'A4': dict(matrix=(0, 1, 0, 1, 0, 0, 0, 0, -1), n=-4, line='TWIN 0 1 0 1 0 0 0 0 -1 -4',
               basf=[.3, .2, .1], sys='P212121t'),
    'B3': dict(matrix=(0, -1, 0, 1, -1, 0, 0, 0, 1), n=3, line='TWIN 0 -1 0 1 -1 0 0 0 1 3',
               basf=[.25, .2], sys='P-1h'),
}


def f_gtwin(ctx, form='A2', basf=True):
    spec = GTWIN[form]
    ctx.disp = dict(ANOMALOUS)
    ctx.refine_lines.append(spec['line'])
    start = [round(v * 0.8, 3) for v in spec['basf']]
    if basf:
        ctx.refine_lines.append('BASF ' + ' '.join('%g' % v for v in start))
        ctx.exact_replace.append(('BASF ' + ' '.join('%g' % v for v in start),
                                  'BASF ' + ' '.join('%g' % v for v in spec['basf'])))
    ctx.data = dict(kind='gtwin', form=form, basf=spec['basf'] if basf else None, dmin=1.1)
    ctx.short = 1
    ctx.twin_kind = 'general ' + form
    ctx.start_jitter = 0.03


def f_iso_molecule(ctx, scale=1.0):
    for a in ctx.atoms:
        if a['sfac'] != 3:
            a['u'] = ['%.4f' % (0.030 + 0.004 * (ord(a['name'][-1]) % 4))]
            a['u'] = ['%.4f' % 0.035]



# ---------------------------------------------------------------------------------------------
# the reflections of the true model

class TextFam:
    """What the data functions of probe_silent_input_3 want of a family: a name, text(), hkl()."""

    def __init__(self, name, text, base):
        self.name, self._text, self._base, self._hkl = name, text, base, None

    def text(self, extra=(), atoms=None, replace=(), pre_atoms=(), fvar=None, ls=None, post=()):
        out = self._text
        for old, new in replace:
            assert old in out, old
            out = out.replace(old, new)
        return out

    def hkl(self, d_min=1.2, seed=17):
        if self._hkl is None:
            self._hkl = self._base()
        return self._hkl


def gtwin_hkl(ctx):
    spec = GTWIN[ctx.data['form']]
    matrix = np.array(spec['matrix']).reshape(3, 3)
    n = spec['n']
    xs = build.build(ctx.true_text()).xray_structure
    cs = xs.crystal_symmetry()
    indices = [tuple(h) for h in xs.build_miller_set(anomalous_flag=True, d_min=ctx.data['dmin']).indices()]
    comps = []
    for k in range(abs(n)):
        if n > 0:
            mk = np.linalg.matrix_power(matrix, k)
            comps.append([tuple(int(v) for v in mk @ np.array(h)) for h in indices])
        else:
            sign = [(1, 0), (1, 1), (-1, 0), (-1, 1)][k]
            comps.append([tuple(int(v) for v in sign[0] * (matrix @ np.array(h) if sign[1] else np.array(h)))
                          for h in indices])
    intens = [np.abs(fourier_data.structure_factors(c, cs, xs)[0]) ** 2 for c in comps]
    fractions = ctx.data['basf']
    if fractions is None:
        weights = [1.0 / abs(n)] * abs(n)
    else:
        weights = [1.0 - sum(fractions)] + list(fractions)
    total = sum(w * i for w, i in zip(weights, intens))
    if ctx.data.get('exti') is not None:      # the extinction of the mixed intensity (spec 5: EXTI and twins)
        uc = xs.unit_cell()
        lam = 0.71073
        sin2 = [math.sin(2 * math.asin(lam / (2 * uc.d(h)))) for h in indices]
        total = np.array([v / math.sqrt(1 + 0.001 * ctx.data['exti'] * v * lam ** 3 / max(s2, 1e-6))
                          for v, s2 in zip(total, sin2)])
    total = total * (3000.0 / max(total))
    rng = random.Random(7000 + ctx.seed)
    lines = []
    for h, value in zip(indices, total):
        sigma = .03 * abs(value) + 2
        lines.append('%4d%4d%4d%8.2f%8.2f' % (*h, value + rng.gauss(0, sigma), sigma))
    lines.append('   0   0   0    0.00    0.00')
    return '\n'.join(lines) + '\n'


def plain_data(text, dmin, seed, relative=.10, absolute=5.0):
    """probe_dfix_weights.data with the noise as a parameter (the same with the defaults)."""
    import io
    from cctbx import miller
    from cctbx.array_family import flex
    xs = build.build(text).xray_structure
    ms = miller.build_set(xs.crystal_symmetry(), anomalous_flag=True, d_min=dmin)
    intensity = ms.structure_factors_from_scatterers(xs, algorithm='direct').f_calc().as_intensity_array()
    scale = 3000 / flex.max(intensity.data())
    rng = random.Random(seed)
    sigmas = flex.double(relative * scale * v + absolute for v in intensity.data())
    values = flex.double(scale * v + rng.gauss(0, s) for v, s in zip(intensity.data(), sigmas))
    stream = io.StringIO()
    intensity.customized_copy(data=values, sigmas=sigmas).export_as_shelx_hklf(file_object=stream)
    return stream.getvalue()


def make_hkl(ctx):
    kind, d = ctx.data['kind'], ctx.data
    seed = ctx.seed
    true = ctx.true_text()
    dmin = d.get('dmin', 1.1)
    base = lambda: p.data(true, dmin=dmin, seed=10000 + seed)       # noqa: E731
    if kind == 'plain':
        return base()
    if kind == 'swat':       # the dip of SWAT is in the few low-angle reflections: 3 % noise
        base = lambda: plain_data(true, dmin, 10000 + seed, .03, 2.0)       # noqa: E731
    fam = TextFam('d34-%03d' % seed, true, base)
    if kind == 'twin':
        return audit.twin_hkl(fam, d['fraction'], (), dmin, 3000 + seed)
    if kind == 'exti':
        return audit.exti_hkl(fam, d['x'], (), dmin, 4000 + seed)
    if kind == 'swat':
        return audit.swat_hkl(fam, d['g'], d['u'])
    if kind == 'gtwin':
        return gtwin_hkl(ctx)
    raise KeyError(kind)


# ---------------------------------------------------------------------------------------------
# the plan: seed -> system, features, restraints.  Registered before the first SHELXL run.

def S(system, feats=(), restr=(), natoms=12, **kw):
    return dict(sys=system, feats=list(feats), restr=list(restr), natoms=natoms, **kw)


PLAN = {}


def plan(seed, *args, **kw):
    PLAN[seed] = S(*args, **kw)


# F1  EADP (aniso and iso atoms, with simu/dfix/sump/part/riding H)
plan(0, 'P-1', [('eadp', {})], ['DELU', 'ISOR'])
plan(1, 'P21/c', [('eadp', dict(iso=True)), ('hfix', {}), ('part', 'one')], ['DFIX'])
plan(2, 'Pbca', [('eadp', {}), ('misc', 'xnpd')], ['SIMU'])
plan(3, 'P1', [('eadp', {}), ('misc', 'bind')], ['DFIX', 'DANG'])
plan(4, 'P212121', [('part', 'dis'), ('eadp', dict(names=('C7', 'C8'))), ('hfix', {})], ['RIGU'])
plan(5, 'P4/m', [('part', 'fix'), ('eadp', dict(names=('C7', 'C8')))], ['SADI', 'ISOR'])
plan(6, 'Pa-3', [('eadp', dict(iso=True))], ['DFIX', 'CHIV'], natoms=6, iso_atoms=True)
# F2  EXYZ + EADP: mixed sites (fixed, free variable, PART occupancies)
plan(7, 'P-1', [('exyz', dict(occ='fix'))], [('DFIX', 2)])
plan(8, 'P21/c', [('exyz', dict(occ='fv'))], ['ISOR'])
plan(9, 'Pbca', [('exyz', dict(occ='part'))], [('RIGU', 2)])
plan(10, 'P222', [('exyz', dict(occ='fix')), ('anisbase', {})], ['DELU'])
plan(11, 'P4/m', [('exyz', dict(occ='fv'))], ['DANG'])
plan(12, 'P-3', [('exyz', dict(occ='fv')), ('hfix', {})], [('SIMU', 2)])
plan(13, 'P212121', [('exyz', dict(occ='fix')), ('misc', 'omit_hkl')], [('DFIX', 2), ('ISOR', 2)])
# F3  free-variable U (aniso, iso), with delu/isor/dfix/simu/sump/hfix/fvsof/part/pfu/eadp; L.S. 0
plan(14, 'P-1', [('cu', {})], ['DELU'])
plan(15, 'P21/c', [('cu', {}), ('cui', dict(name='C2'))], ['ISOR'], symm_inversion=True)
plan(16, 'Pbca', [('cu', {}), ('fvsof', dict(fv=2))], ['DFIX'])
plan(17, 'P1', [('cu', dict(kind='aniso2')), ('hfix', {})], ['SIMU'])
plan(18, 'P21', [('cui', dict(name='C2', true=1.0, start=.9)), ('sump_u', {})], ['DFIX'])
plan(19, 'P41212', [('cu', {}), ('part', 'fix')], ['RIGU', 'SIMU', 'FLAT'])
plan(20, 'P-3', [('cu', {}), ('pfu', {})], ['ISOR'])
plan(21, 'P213', [('cui', dict(name='C2'))], ['DFIX', 'DANG'], natoms=6, iso_atoms=True)
# F4  partly fixed Uij, with cui/eadp/fvsof/part/delu/dfix/simu/isor/sump/hfix
plan(22, 'P-1', [('pfu', {}), ('cui', dict(name='C2'))], ['DELU'])
plan(23, 'P21/c', [('pfu', {}), ('eadp', dict(names=('C2', 'C3')))], ['DFIX'])
plan(24, 'Pbca', [('pfu', {}), ('fvsof', {})], ['SIMU .01 .02 2 C3 C4 C5'])
plan(25, 'P1', [('pfu', {}), ('part', 'fix')], ['DFIX 1.5 .04 C3 C4', 'DANG'])
plan(26, 'P21', [('pfu', dict(fixed=('U13', 'U12')))], ['DFIX', 'ISOR .02 .04 C4'])
plan(27, 'P4/m', [('pfu', {}), ('part', 'dis')], ['RIGU'])
plan(28, 'P-3', [('pfu', {}), ('hfix', {})], ['DELU .01 .02 C3 C4'])
plan(29, 'P222', [('pfu', {})], ['DELU', 'RIGU .004 .008 C3 C4'])
plan(30, 'P212121', [('pfu', {})], ['SIMU .01 .02 2 C3 C4 C5', 'ISOR .02 .04 C4'])
plan(31, 'P6/m', [('pfu', dict(fixed=('U22',)))], ['DFIX', 'SADI'], natoms=6)
plan(32, 'P41212', [('pfu', dict(fixed=('U23', 'U13')))], ['FLAT', 'DANG'])
# F5  partly fixed coordinates (non-polar groups only), with L.S. 0, dfix, delu, eadp, AFIX H, PART, special axis
plan(33, 'P-1', [('pfx', {})])
plan(34, 'P21/c', [('pfx', dict(fixed='xy'))], ['DFIX 1.5 .02 C2 C3'])
plan(35, 'Pbca', [('pfx', dict(fixed='yz'))], ['DELU .02 C2 C3'])
plan(36, 'P212121', [('pfx', dict(fixed='xz')), ('eadp', dict(names=('C2', 'C3')))])
plan(37, 'P4/m', [('pfx', {}), ('afix_h', {})])
plan(38, 'P-3', [('pfx', dict(fixed='y')), ('part_one_fv', {})])
plan(39, 'P222', [('sp', dict(element='axis')), ('pfx_axis', {})], [], natoms=6)
# F6  special positions with restraints (2-fold axis, mirror, inversion centre)
plan(40, 'P2', [('sp', dict(element='axis'))], ['DELU'], natoms=6)
plan(41, 'P2', [('sp', dict(element='axis'))], ['RIGU .004 .008 C1 C2 C3', 'ISOR .02 .04 C1'], natoms=6)
plan(42, 'P2', [('sp', dict(element='axis'))], ['SIMU .01 .02 2 C1 C2 C3', 'SAMEV'], natoms=6)
plan(43, 'P2', [('sp', dict(element='axis'))], ['FLAT', 'CHIV 0 .1 C2'], natoms=6)
plan(44, 'P-1', [('sp', dict(element='inversion'))], ['ISOR .02 .04 C1', 'DELU'], natoms=6)
plan(45, 'Pm', [('sp', dict(element='mirror'))], ['ISOR .02 .04 C1', 'SADI'], natoms=6)
plan(46, 'P2', [('sp', dict(element='axis')), ('hfix', {})], ['RIGU'], natoms=6)
# F7  negative PART near a special position
plan(47, 'P2', [('np', {})], ['DFIX 1.5 .02 C2 C3'], natoms=6)
plan(48, 'P2', [('np', {}), ('hfix', {})], [], natoms=6)
plan(49, 'Pm', [('np', dict(element='near_mirror'))], [], natoms=6)
plan(50, 'P2', [('np', dict(sof='10.5'))], [], natoms=6)
plan(51, 'P2', [('np', {}), ('exti', {})], [], natoms=6)
plan(52, 'P2', [('np', {}), ('swat', {})], [], natoms=6)
# F8  AFIX shape fits (m = 5, 6; 10 and 11 are asked for and refused)
plan(53, 'P-1', [('afix', dict(m=5, n=6))])
plan(54, 'P21/c', [('afix', dict(m=6, n=6))])
plan(55, 'Pbca', [('afix', dict(m=6, n=9))])
plan(56, 'P1', [('afix', dict(m=5, n=9))])
plan(57, 'P212121', [('afix', dict(m=6, n=6, hydrogen=True))])
plan(58, 'P4/m', [('afix', dict(m=6, n=9, d=1.40))])
plan(59, 'P-3', [('afix', dict(m=5, n=6))])
plan(60, 'P41212', [('afix', dict(m=6, n=6))])
plan(61, 'P-1', [('afix', dict(m=10, n=6))])
plan(62, 'P-1', [('afix', dict(m=11, n=6))])
# F9  inversion twin (TWIN/BASF), with PART/SHEL/OMIT/CONN/BIND/ANIS/TEMP
plan(63, 'P1', [('itwin', {})], ['DFIX'])
plan(64, 'P21', [('itwin', {}), ('part', 'fix')], ['RIGU', 'DELU'])
plan(65, 'P212121', [('itwin', {}), ('misc', 'shel')], ['DELU', 'SIMU'])
plan(66, 'P41212', [('itwin', {}), ('misc', 'omit_s')], ['ISOR'])
plan(67, 'P3', [('itwin', {}), ('misc', 'omit_hkl'), ('misc', 'conn')], ['SADI'])
plan(68, 'P213', [('itwin', {}), ('anisbase', {}), ('misc', 'anis'), ('hfix', {}), ('misc', 'temp')], ['DFIX'],
     natoms=6)
plan(69, 'P21', [('itwin', {}), ('misc', 'bind'), ('misc', 'damp')], ['DANG'])
plan(70, 'P1', [('itwin', {}), ('hfix', {}), ('sump_basf', {})], ['FLAT'])
plan(71, 'P3', [('itwin', {}), ('misc', 'hklf_s')], ['DFIX', 'ISOR'])
# F10 general twins (HKLF 4)
plan(72, 'P212121t', [('gtwin', dict(form='A2'))], natoms=6, iso_atoms=True)
plan(73, 'P212121t', [('gtwin', dict(form='A2s', basf=False))], natoms=6, iso_atoms=True)
plan(74, 'P212121t', [('gtwin', dict(form='A4')), ('exti', dict(start=.02, true=.03))], natoms=6, iso_atoms=True)
plan(75, 'P-1h', [('gtwin', dict(form='B3'))], natoms=6, iso_atoms=True)
plan(76, 'P-1h', [('gtwin', dict(form='B3')), ('sump_gtwin', {})], natoms=6, iso_atoms=True)
plan(77, 'P212121t', [('gtwin', dict(form='A2')), ('misc', 'damp')], natoms=6, iso_atoms=True)
# F11 EXTI, with PART/ANIS/OMIT/SHEL/HKLF s/WGHT a b and a centre written as SYMM
plan(78, 'P-1', [('exti', {}), ('part', 'one')], ['DFIX'])
plan(79, 'P21/c', [('exti', {}), ('anisbase', {}), ('misc', 'anis')], ['DELU'])
plan(80, 'P1', [('exti', {}), ('misc', 'omit_s')], ['DFIX'])
plan(81, 'Pbca', [('exti', {}), ('misc', 'shel')], ['SIMU'])
plan(82, 'P212121', [('exti', {}), ('misc', 'hklf_s')], ['RIGU'])
plan(83, 'P-1', [('exti', {})], ['DELU'], symm_inversion=True)
plan(84, 'P4/m', [('exti', {}), ('misc', 'wght_ab')], ['SIMU'])
plan(85, 'Pa-3', [('exti', {})], ['DFIX'], natoms=6, iso_atoms=True)
# F12 SWAT, with PART/ANIS/OMIT/SHEL/HKLF s/WGHT a b and a centre written as SYMM
plan(86, 'P-1', [('swat', {}), ('part', 'one')], ['DFIX'])
plan(87, 'P1', [('swat', {}), ('anisbase', {}), ('misc', 'anis')], ['DELU'])
plan(88, 'P21/c', [('swat', {}), ('misc', 'omit_s')], ['DFIX'], symm_inversion=True)
plan(89, 'Pbca', [('swat', {}), ('misc', 'shel')], ['SIMU'])
plan(90, 'P212121', [('swat', {}), ('misc', 'hklf_s')], ['DANG'])
plan(91, 'P4/m', [('swat', {}), ('misc', 'wght_ab')], ['SADI'])
plan(92, 'P21', [('swat', {}), ('eadp', {})], ['DELU', 'ISOR'])
plan(93, 'P2', [('sp', dict(element='axis')), ('swat', {})], ['DELU'], natoms=6)
plan(94, 'P-3', [('swat', {}), ('hfix', {})], ['DFIX'])
plan(95, 'P-1', [('swat', {})], ['DELU'], symm_inversion=True)
assert sorted(PLAN) == list(range(96))


# ---------------------------------------------------------------------------------------------
# putting a seed together

def f_cui(ctx, name='C2', **kw):
    return f_cu(ctx, name=name, kind='iso', **kw)


def f_afix_h(ctx, parent='C2'):
    """A riding CH2 written with coordinates after its parent (AFIX 23)."""
    i = ctx.atoms.index(ctx.atom(parent))
    a = ctx.atoms[i]
    uc = ctx.system.uc
    base = np.array(uc.orthogonalize(tuple(site_value(v) for v in a['xyz'])))
    h1 = new_atom('H2A', 3, uc.fractionalize(tuple(base + (0.6, 0.7, -0.6))), ['-1.2'], pre=['AFIX 23'])
    h2 = new_atom('H2B', 3, uc.fractionalize(tuple(base + (-0.6, 0.7, 0.6))), ['-1.2'], post=['AFIX 0'])
    ctx.atoms[i + 1:i + 1] = [h1, h2]


def f_part_one_fv(ctx):
    """The atom C2 alone in PART 1 with a free-variable occupancy (the form of pf_part_21)."""
    m = new_fv(ctx, .6, .55)
    a2, a3 = ctx.atom('C2'), ctx.atom('C3')
    a2['pre'] += ['PART 1']
    a2['sof'] = '%d1' % m
    a3['pre'] += ['PART 0']


def f_pfx_axis(ctx):
    a = ctx.atom('C1')
    a['xyz'][0], a['xyz'][2] = '10.0', '10.0'
    a['free_site'] = [False, True, False]


def f_sump_u(ctx):
    ctx.refine_lines.append('SUMP 1 .01 1 2')


def f_sump_basf(ctx):
    ctx.refine_lines.append('SUMP .3 .01 1 2')


def f_sump_gtwin(ctx):
    ctx.refine_lines.append('SUMP .45 .01 1 2 1 3')


def f_same_valid(ctx):
    ctx.atom('C4')['pre'].insert(0, 'SAME .02 .04 C1 > C3')
    ctx.restraints.append('SAME')


FEATURES = dict(eadp=f_eadp, cu=f_cu, cui=f_cui, pfu=f_pfu, pfx=f_pfx, part=f_part, fvsof=f_fvsof, hfix=f_hfix,
                exyz=f_exyz, sp=f_sp, np=f_np, afix=f_afix_ring, itwin=f_itwin, gtwin=f_gtwin, exti=f_exti,
                swat=f_swat, misc=f_misc, anisbase=f_anis_base, afix_h=f_afix_h, part_one_fv=f_part_one_fv,
                pfx_axis=f_pfx_axis, sump_u=f_sump_u, sump_basf=f_sump_basf, sump_gtwin=f_sump_gtwin)
BUILDERS = ('sp', 'np', 'afix')


def apply(ctx, name, opts):
    fn = FEATURES[name]
    if isinstance(opts, str):
        fn(ctx, opts)
    else:
        fn(ctx, **opts)
    ctx.features.append(name if not isinstance(opts, str) else '%s %s' % (name, opts))


def build_ctx(seed):
    spec = PLAN[seed]
    ctx = Ctx(seed, spec)
    feats = list(spec['feats'])
    builder = [f for f in feats if f[0] in BUILDERS]
    if builder:
        name, opts = builder[0]
        apply(ctx, name, opts)
        feats = [f for f in feats if f is not builder[0]]
    else:
        molecule(ctx, spec['natoms'])
    if spec.get('iso_atoms'):
        for a in ctx.atoms:
            a['u'] = ['0.035']
    for name, opts in feats:
        apply(ctx, name, opts)
    for item in spec['restr']:
        if item == 'SAMEV':
            f_same_valid(ctx)
        elif isinstance(item, str) and ' ' in item:
            ctx.refine_lines.append(item)
            ctx.restraints.append(item.split()[0])
        else:
            add_restraints(ctx, [item])
    return ctx


def molecule(ctx, natoms):
    template = template_for(natoms)
    last = None
    for minimum in (MIN_IMAGE, 2.3):
        try:
            frac = place(ctx.system, template, ctx.rng, minimum=minimum)
            break
        except ValueError as e:
            last = e
    else:
        raise last
    for i, f in enumerate(frac):
        elem_o = NAMES[i].startswith('O')
        ctx.atoms.append(new_atom(NAMES[i], 2 if elem_o else 1, f, aniso_u(i % 6, ctx.spec.get('uscale', 1.0))))
    ctx.natoms = natoms


def describe(seed):
    spec = PLAN[seed]
    feats = []
    for name, opts in spec['feats']:
        feats.append(name if not opts else '%s(%s)' % (name, opts if isinstance(opts, str) else
                                                       ','.join('%s=%s' % kv for kv in opts.items())))
    restr = [r if isinstance(r, str) else '%s%s' % r for r in spec['restr']]
    sysobj = System(spec['sys'], as_symm=spec.get('symm_inversion', False), cell=spec.get('cell'))
    return dict(seed=seed, system=sysobj.label(), crystal=sysobj.crystal,
                centric='centric' if sysobj.centric else 'non-centric', features=feats,
                restraints=[x.split(' ')[0] + ('*' if ' ' in x else '') for x in restr],
                natoms=spec['natoms'])


# ---------------------------------------------------------------------------------------------
# generation-time checks

def site_value(v):
    v = float(v)
    return v - 10 * round(v / 10) if abs(v) >= 5 else v


def geometry(ctx):
    """The checks of the generated model: (a) no unintended special position, (b) plausible bonds."""
    s = ctx.system
    atoms = [a for a in ctx.atoms if a['sfac'] != 3]
    frac = np.array([[site_value(v) for v in a['xyz']] for a in atoms])
    orth = np.array(s.uc.orthogonalization_matrix()).reshape(3, 3)
    names = [a['name'] for a in atoms]
    shared = [(names.index(a), names.index(b)) for a, b in {tuple(sorted(pair)) for pair in ctx.exyz_pairs}]
    # (b) distances inside the molecule: the shortest (a bond)
    cart = frac @ orth.T
    dist = np.linalg.norm(cart[:, None, :] - cart[None, :, :], axis=2)
    np.fill_diagonal(dist, 1e9)
    for i, j in shared:
        dist[i, j] = dist[j, i] = 1e9
    # (a) images; the atoms meant to be on a special position and the negative-PART atom near one
    # (its own image is 0.1 A away by intention) are left out of their own image
    special = {i for i, a in enumerate(atoms) if a['sof'] in ('10.5', '10.25') and a['name'] == 'C1'
               and ctx.spec['feats'] and ctx.spec['feats'][0][0] in ('sp',)}
    near = {i for i, a in enumerate(atoms) if any(x.startswith('PART -') for x in a['pre'])}
    d = image_matrix(s, frac)
    for i in special | near:
        d[i, i] = 1e9
    for i, j in shared:
        d[i, j] = d[j, i] = 1e9
    worst = np.unravel_index(d.argmin(), d.shape)
    return dict(min_atom_distance=round(float(dist.min()), 3),
                min_image_distance=round(float(d.min()), 3),
                closest_image_pair=[names[worst[0]], names[worst[1]]])


def special_atoms(ctx):
    xs = build.build(ctx.true_text()).xray_structure
    return [xs.scatterers()[i].label for i in xs.special_position_indices()]


def input_dir(seed, root=None):
    return (root or OUT / 'inputs') / ('%03d' % seed)


def write_inputs(seed, root=None):
    ctx = build_ctx(seed)
    d = input_dir(seed, root)
    d.mkdir(parents=True, exist_ok=True)
    hkl_path, true_path = d / 't.hkl', d / 'true.ins'
    true = ctx.true_text()
    if hkl_path.exists() and true_path.exists() and true_path.read_text(encoding='latin-1') == true:
        hkl = hkl_path.read_text(encoding='latin-1')       # the data of this very model
    else:
        hkl = make_hkl(ctx)
        hkl_path.write_text(hkl, encoding='latin-1')
        true_path.write_text(true, encoding='latin-1')
    for c in (ctx.short, 100):
        (d / ('start-%d.ins' % c)).write_text(ctx.start_text(c), encoding='latin-1')
    return ctx, hkl


def refine_probe(text, hkl, directory):
    """What takanawa does with an input (strict): refused, error, or the refinement."""
    directory.mkdir(parents=True, exist_ok=True)
    (directory / 't.ins').write_text(text, encoding='latin-1')
    (directory / 't.hkl').write_text(hkl, encoding='latin-1')
    try:
        tk = job.refine_files(directory / 't.ins', strict=True)
    except policy.Refused as exc:
        return dict(outcome='refused', message=str(exc)[:400])
    except Exception as exc:                                         # noqa: BLE001
        return dict(outcome='error', message='%s: %s' % (type(exc).__name__, str(exc)[:400]))
    last = tk.cycles[-1].max_shift_over_su if tk.cycles else None
    return dict(outcome='refined', n_restraints=tk.refinement.n_restraints, last_shift=last,
                converged=(last is not None and last < final.TAKANAWA_SHIFT_LIMIT))


def check(seed):
    ctx, hkl = write_inputs(seed)
    out = dict(describe(seed), short=ctx.short, expect_refused=ctx.expect_refused)
    out['geometry'] = geometry(ctx)
    try:
        out['special'] = special_atoms(ctx)
    except Exception as exc:                                         # noqa: BLE001
        out['special'] = 'error: %s' % exc
    out['takanawa'] = {}
    for c in (ctx.short, 100):
        out['takanawa'][c] = refine_probe(ctx.start_text(c), hkl, OUT / 'check' / ('%03d-%d' % (seed, c)))
    out['n_data'] = len(hkl.splitlines()) - 1
    return out


# ---------------------------------------------------------------------------------------------
# running against SHELXL

def count_shelxl_runs():
    """Count every SHELXL run of this process in out/diff29/shelxl_runs.txt."""
    original = shelxl.run
    if getattr(original, 'counted', False):
        return

    def counted(directory, name, *args, **kwargs):
        if 'PYTEST_CURRENT_TEST' not in os.environ:          # the runs of the tests are not counted
            RUN_LOG.parent.mkdir(parents=True, exist_ok=True)
            with open(RUN_LOG, 'a') as f:
                f.write('%s\n' % Path(directory).parent.name + '/' + Path(directory).name)
        return original(directory, name, *args, **kwargs)
    counted.counted = True
    shelxl.run = counted


def restraints_agree(result):
    """The `restraints` row of the comparison (spec section 2: the number of restraints is equal).
    result['n_restraints'] is takanawa's count at the end of the run; with SWAT the refinement object
    it holds after the last cycle has none, so the row is what is compared (the row of the
    comparison reads the same statistics as the .res)."""
    rows = [r for r in result['rows'] if r['item'] == 'restraints']
    return bool(rows) and all(r['ok'] is True for r in rows)


def run(seed, cycles, output=OUT / 'runs', inputs=None):
    ctx, hkl = write_inputs(seed, inputs)
    text = ctx.start_text(cycles)
    meta = describe(seed)
    name = '%03d-%d' % (seed, cycles)
    if ctx.expect_refused:
        probe = refine_probe(text, hkl, output / 'takanawa' / name)
        ok = probe['outcome'] == 'refused'
        return dict(metadata=meta, cycles=cycles, passed=False, refused_as_spec=ok, takanawa=probe,
                    compared=0, result=None)
    count_shelxl_runs()
    statistics_only = cycles <= 1
    result = final.run_case(output, name, text, hkl, statistics_only=statistics_only)
    compared = sum(row.get('ok') is True and (statistics_only or not row.get('summary'))
                   for row in result['rows'])
    good = (not result['failures'] and compared > 0 and restraints_agree(result) and
            (cycles <= 1 or result['converged']))
    return dict(metadata=meta, cycles=cycles, passed=good, compared=compared, result=result)


def best_osf(ctx, hkl, directory):
    """The scale takanawa refines to from the true model (6 cycles), to start the short run at the
    scale of the data: the first cycle then moves almost nothing."""
    text = ctx.exact_text(6)
    directory.mkdir(parents=True, exist_ok=True)
    (directory / 't.ins').write_text(text, encoding='latin-1')
    (directory / 't.hkl').write_text(hkl, encoding='latin-1')
    tk = job.refine_files(directory / 't.ins', strict=True)
    return float(tk.fvar[0])


def run_exact(seed, cycles, output=OUT / 'exact', scale=True):
    """The seed started from the true model (the supplement of the short run); with scale the first
    free variable is the scale takanawa refines to (named NNN-1o), without it the registered 0.8."""
    ctx, hkl = write_inputs(seed)
    text = ctx.exact_text(cycles)
    if scale:
        osf = best_osf(ctx, hkl, output / 'osf' / ('%03d' % seed))
        text = text.replace('FVAR %g' % ctx.fvar_true[0], 'FVAR %.5f' % osf, 1)
    count_shelxl_runs()
    name = '%03d-%d%s' % (seed, cycles, 'o' if scale else 'x')
    result = final.run_case(output, name, text, hkl, statistics_only=cycles <= 1)
    compared = sum(row.get('ok') is True for row in result['rows'])
    good = (not result['failures'] and compared > 0 and restraints_agree(result))
    return dict(metadata=describe(seed), cycles=cycles, exact=True, passed=good, compared=compared,
                result=result)


def run_control(seed, label, cycles, drop=(), replace=(), output=OUT / 'controls'):
    """The seed's input with instructions dropped or text replaced (the same reflections): a control run
    in SHELXL and takanawa, named ctl-<seed>-<label>-<cycles>."""
    ctx, hkl = write_inputs(seed)
    text = shelxl.edited(ctx.start_text(cycles), drop=set(drop)) if drop else ctx.start_text(cycles)
    for old, new in replace:
        assert old in text, (old, text)
        text = text.replace(old, new)
    count_shelxl_runs()
    name = 'ctl-%03d-%s-%d' % (seed, label, cycles)
    result = final.run_case(output, name, text, hkl, statistics_only=cycles <= 1)
    return dict(seed=seed, label=label, cycles=cycles, drop=list(drop), replace=list(replace),
                failures=[(r['item'], r['shelxl'], r['takanawa']) for r in result['failures']],
                n_restraints=(result['shelxl']['n_restraints'], result['n_restraints']),
                converged=result['converged'], shift=result['last_shift'],
                shelxl_shift=result['shelxl_last_shift'])


def plan_short(seed):
    """The cycles of the short run: 1 where L.S. 0 is refused (EXYZ, TWIN), else 0."""
    return 1 if any(name in ('exyz', 'itwin', 'gtwin') for name, _ in PLAN[seed]['feats']) else 0


def short_of(seed):
    return plan_short(seed)


SHELXL_CONVERGED = final.SHELXL_PRINTED_SHIFT_LIMIT


def classify(seed, results):
    """(class, note) from the two JSON results of a seed (short, 100); 'candidate' means a new
    difference to be looked at by hand."""
    short, full = results
    if short is None or full is None:
        return 'not run', ''
    meta = full.get('metadata') or short.get('metadata') or {}
    if full.get('refused_as_spec') is not None:
        return ('refused as spec' if full['refused_as_spec'] else 'accepted out of scope'), ''
    for r in (short, full):
        if 'error' in r:
            msg = r['error']
            if 'SHELXL' in msg or 'REFINEMENT UNSTABLE' in msg:
                return 'shelxl error', msg[:160]
            if 'Refused' in msg or 'does not support' in msg or 'not verified' in msg:
                return 'takanawa stopped', msg[:160]
            return 'run error', msg[:160]
    a, b = short['result'], full['result']
    t_conv = b['last_shift'] is not None and b['last_shift'] < final.TAKANAWA_SHIFT_LIMIT
    s_conv = b['shelxl_last_shift'] is not None and b['shelxl_last_shift'] <= SHELXL_CONVERGED
    counts_ok = restraints_agree(a) and restraints_agree(b)
    if not (t_conv and s_conv):
        if t_conv != s_conv:
            return 'not converged (one side)', 'takanawa %s, shelxl %s' % (t_conv, s_conv)
        return 'not converged', ''
    if not counts_ok:
        return 'candidate', 'restraint count differs'
    if not b['failures'] and not a['failures'] and short['compared'] > 0 and full['compared'] > 0:
        return 'pass', ''
    if not b['failures'] and a['failures']:
        items = {row['item'] for row in a['failures']}
        return 'candidate', 'short run only: ' + ', '.join(sorted(items))[:120]
    return 'candidate', '%d failures at 100' % len(b['failures'])


# What the results were, after the controls (docs/findings/differential-stage34.md): seed -> (class, note).
# The automatic class of classify() is a candidate; these are the readings of the candidates.
LABELS = {
    2: ('new', 'EADP with a SIMU that names the EADP atoms: U su of the shared atoms +1.4 %'),
    5: ('known D-22', 'C4...C5 at 2.0216 A: shelxl bonds them (ISOR sigma .02 on C5 in every cycle), takanawa '
                      'does not (.04); BIND C4 C5 removes it'),
    8: ('new', 'EXYZ partner O6 at 0 A counted as a bond of C5 in takanawa: ISOR sigma .02 where shelxl has .04 '
               'in every cycle; with .04 takanawa agrees with shelxl (195 rows, takanawa only)'),
    15: ('display', 'R1(Fo>4sig) of L.S. 0, last digit'),
    82: ('display', 'R1(Fo>4sig) of L.S. 0, last digit'),
    28: ('not converged (both)', 'L.S. 100, last shift/su: takanawa 0.1977, shelxl 0.198 (DELU, P-3)'),
    63: ('not converged (both)', 'L.S. 100, last shift/su: takanawa 0.648, shelxl 0.682 (P1, DFIX)'),
    80: ('not converged (both)', 'L.S. 100, last shift/su: takanawa 1.418, shelxl 1.508 (P1, DFIX, OMIT, EXTI)'),
    69: ('new', 'DAMP in a polar group: U su 1.3 to 2.4 % smaller (without DAMP only I-9 is left); '
                'possibly I-22 (not checked)'),
}
POLAR_KNOWN = 'known I-9'
# the rows a short run (L.S. 0 or 1) compares: statistics only (run_case with statistics_only)
STATISTICS = frozenset(('R1(all)', 'R1(Fo>4sig)', 'wR2', 'GooF', 'Restrained GooF'))
# the common shift of the coordinates along a polar axis (a fraction; the .res prints 6 decimals)
COMMON_SHIFT = 5e-6


def polar_axes(seed):
    """The fractional axes (0, 1, 2) along which the origin of the seed's space group is free: every
    rotation of the group leaves the axis where it is (P2 and P21: b; Pm: a and c; P3: c; P1: all)."""
    group = sgtbx.space_group_info(SYSTEMS[PLAN[seed]['sys']][0]).group()
    rotations = [np.array(op.r().as_double()).reshape(3, 3) for op in group]
    return [k for k in range(3) if all(np.allclose(r[:, k], np.eye(3)[:, k]) for r in rotations)]


def origin_only(seed, failures):
    """True when every failing row is a coordinate along a polar axis, its su, or a riding H position, and
    the failing coordinates along one axis differ by one common shift (within COMMON_SHIFT)."""
    names = {'xyz'[k] for k in polar_axes(seed)}
    shifts = {}
    for row in failures:
        if re.fullmatch(r'\S+ position \(A\)', row['item']):              # a riding H: no su, no sign
            continue
        m = re.fullmatch(r'\S+ ([xyz])( su)?', row['item'])
        if not m or m.group(1) not in names:
            return False
        if not m.group(2):
            if not all(isinstance(row[k], float) for k in ('takanawa', 'shelxl')):
                return False
            shifts.setdefault(m.group(1), []).append(row['takanawa'] - row['shelxl'])
    return all(max(v) - min(v) < COMMON_SHIFT for v in shifts.values())


def final_class(seed, results):
    """The class of a seed after reading the candidates: pass, known I-9 / I-28 / D-22, new, display,
    not converged, refused as spec, ...  A seed with a known and a new difference counts as new.  A candidate
    that the rules here do not cover is 'unclassified', not I-9 by default."""
    cls, note = classify(seed, results)
    if seed in LABELS:
        return LABELS[seed]
    if cls != 'candidate':
        return cls, note
    short, full = results
    short_fail = short['result']['failures'] if short and short.get('result') else []
    full_fail = full['result']['failures'] if full and full.get('result') else []
    if any(row['item'] not in STATISTICS for row in short_fail):
        return 'unclassified', 'short run: ' + ', '.join(row['item'] for row in short_fail)[:120]
    if full_fail and not origin_only(seed, full_fail):
        return 'unclassified', 'L.S. 100: ' + ', '.join(row['item'] for row in full_fail)[:120]
    if short_fail and plan_short(seed) == 1:
        return ('known I-28', 'L.S. 1 (first cycle)' + (' and I-9 at L.S. 100' if full_fail else ''))
    if full_fail:
        return (POLAR_KNOWN, 'polar origin, common shift of the coordinates along the polar axes')
    return 'unclassified', note


def load_results(seed, directory):
    out = []
    for c in (plan_short(seed), 100):
        path = directory / ('%03d-%d.json' % (seed, c))
        out.append(json.loads(path.read_text()) if path.exists() else None)
    return out


PLAN_SHORT_CACHE = {}


def summary(directory, seeds):
    rows = []
    for seed in seeds:
        results = load_results(seed, directory)
        cls, note = final_class(seed, results)
        d = describe(seed)
        row = dict(seed=seed, system=d['system'], features=d['features'], restraints=d['restraints'],
                   cls=cls, note=note, automatic=classify(seed, results)[0])
        for tag, r in zip(('short', 'full'), results):
            if r and r.get('result'):
                res = r['result']
                # takanawa's count is the restraints row (read before the parameters are compared; the
                # field n_restraints is read after them and is 0 for SWAT, see the findings)
                counted = [x['takanawa'] for x in res['rows'] if x['item'] == 'restraints']
                row[tag] = dict(n=(res['shelxl']['n_restraints'], counted[0] if counted else None),
                                failures=len(res['failures']), compared=r['compared'],
                                converged=res['converged'], shift=res['last_shift'],
                                shelxl_shift=res['shelxl_last_shift'])
        rows.append(row)
    return rows


# the pairs of the audit's "not yet compared" list (silent-input-audit-3.md): (feature, partners)
PAIRS = [
    ('pfu', ['cu', 'cui', 'eadp', 'fvsof', 'part', 'DELU', 'DFIX', 'SIMU', 'ISOR', 'sump', 'hfix']),
    ('eadp', ['SIMU', 'DFIX', 'sump', 'part']),
    ('hfix', ['part', 'sump', 'fvsof']),
    ('part', ['DFIX', 'DANG', 'SADI', 'FLAT', 'SIMU', 'ISOR', 'DELU', 'RIGU']),
    ('ls0', ['pfx', 'cu']),
    ('itwin', ['part', 'shel', 'omit_hkl', 'omit_s', 'conn', 'bind', 'anis', 'temp']),
    ('exti', ['part', 'anis', 'omit_s', 'shel', 'hklf_s', 'wght_ab']),
    ('swat', ['part', 'anis', 'omit_s', 'shel', 'hklf_s', 'wght_ab']),
]


def tokens(seed):
    """The names of everything a seed has (features, restraints, misc, and a few derived ones)."""
    spec = PLAN[seed]
    out = set()
    for name, opts in spec['feats']:
        out.add(name)
        if name == 'misc':
            out.add(opts)
        if name == 'part':
            out.add('part')
            if opts == 'dis':
                out.add('sump')
        if name in ('sump_u', 'sump_basf', 'sump_gtwin'):
            out.add('sump')
        if name == 'exyz':
            out.add('eadp')
            out.add('fvsof' if opts.get('occ') == 'fv' else 'x')
            if opts.get('occ') == 'part':
                out.update(('part', 'sump'))
        if name == 'part_one_fv':
            out.update(('part', 'fvsof'))
        if name == 'afix_h':
            out.add('afix_h')
    for r in spec['restr']:
        r = r if isinstance(r, str) else r[0]
        out.add(r.split(' ')[0].replace('SAMEV', 'SAME'))
    if plan_short(seed) == 0:
        out.add('ls0')
    if spec.get('symm_inversion'):
        out.add('symm_inversion')
    return out


def pair_table():
    rows = []
    for a, partners in PAIRS:
        for b in partners:
            seeds = [s for s in sorted(PLAN) if a in tokens(s) and b in tokens(s)]
            rows.append((a, b, seeds))
    return rows


def markdown_table():
    """The registered table: seed, system, features, restraints, the short cycles, the number of
    reflections and what takanawa did in the generation-time check (out/diff29/check/NNN.json)."""
    rows = ['| seed | space group | features | restraint | short cycles | number of reflections | takanawa acceptance (L.S. 100 converged) |',
            '|---:|---|---|---|---:|---:|---|']
    for seed in sorted(PLAN):
        d = describe(seed)
        path = OUT / 'check' / ('%03d.json' % seed)
        info = json.loads(path.read_text()) if path.exists() else {}
        tk = info.get('takanawa', {})
        full = tk.get('100', {})
        if full.get('outcome') == 'refined':
            status = 'accepted, %s' % ('converged' if full.get('converged') else 'not converged')
        else:
            status = '%s: %s' % (full.get('outcome', '-'), full.get('message', '')[:70])
        rows.append('| %d | %s | %s | %s | %d | %s | %s |' % (
            seed, d['system'].replace(' (centre written as SYMM)', ' (centre written as SYMM)'),
            ', '.join(d['features']) or '-', ' '.join(d['restraints']) or '-', plan_short(seed),
            info.get('n_data', '-'), status))
    return '\n'.join(rows)


def list_table():
    rows = []
    for seed in sorted(PLAN):
        d = describe(seed)
        rows.append('%3d | %-24s | %-12s | %s | %s | %s' % (
            seed, d['system'], d['crystal'], d['centric'], ', '.join(d['features']) or '-',
            ' '.join(d['restraints']) or '-'))
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--list', action='store_true')
    parser.add_argument('--check', action='store_true')
    parser.add_argument('--summary', action='store_true')
    parser.add_argument('--pairs', action='store_true')
    parser.add_argument('--table', action='store_true')
    parser.add_argument('--exact', action='store_true', help='start from the true model (with --seeds)')
    parser.add_argument('--control', type=int, metavar='SEED', help='a control of one seed (with --label)')
    parser.add_argument('--label', default='ctl')
    parser.add_argument('--drop', nargs='*', default=[], help='instructions to drop in a control')
    parser.add_argument('--replace', nargs=2, action='append', default=[], metavar=('OLD', 'NEW'))
    parser.add_argument('--seeds', type=int, nargs='*')
    parser.add_argument('--cycles', type=int, nargs='*', help='default: the short run and 100')
    parser.add_argument('--output', type=Path, default=OUT / 'runs')
    args = parser.parse_args()
    seeds = args.seeds if args.seeds else sorted(PLAN)
    if args.list:
        print('\n'.join(list_table()))
        return
    OUT.mkdir(parents=True, exist_ok=True)
    if args.control is not None:
        for cycles in (args.cycles or [100]):
            out = run_control(args.control, args.label, cycles, args.drop, [tuple(r) for r in args.replace])
            (OUT / 'controls').mkdir(parents=True, exist_ok=True)
            (OUT / 'controls' / ('ctl-%03d-%s-%d.json' % (args.control, args.label, cycles))).write_text(
                json.dumps(out, indent=2, default=str) + '\n')
            print(json.dumps(out, default=str))
        return
    if args.table:
        print(markdown_table())
        return
    if args.pairs:
        for a, b, found in pair_table():
            print('%s x %s: %s' % (a, b, ' '.join(map(str, found)) or 'NONE'))
        return
    if args.summary:
        for row in summary(args.output, seeds):
            print(json.dumps(row, default=str))
        return
    if args.check:
        (OUT / 'check').mkdir(parents=True, exist_ok=True)
        for seed in seeds:
            try:
                result = check(seed)
            except Exception as exc:                                  # noqa: BLE001
                result = dict(seed=seed, error='%s: %s' % (type(exc).__name__, exc))
            (OUT / 'check' / ('%03d.json' % seed)).write_text(json.dumps(result, indent=2, default=str) + '\n')
            t = result.get('takanawa', {})
            print(seed, result.get('system'), result.get('error') or
                  {c: (v['outcome'], v.get('converged'), v.get('message', '')[:100]) for c, v in t.items()},
                  result.get('geometry'), result.get('special'), flush=True)
        return
    args.output.mkdir(parents=True, exist_ok=True)
    failed = False
    if args.exact:
        (OUT / 'exact').mkdir(parents=True, exist_ok=True)
        for seed in seeds:
            for cycles in (args.cycles or [plan_short(seed)]):
                try:
                    result = run_exact(seed, cycles)
                except Exception as exc:                              # noqa: BLE001
                    result = dict(metadata=describe(seed), cycles=cycles, exact=True, passed=False,
                                  error='%s: %s' % (type(exc).__name__, exc))
                (OUT / 'exact' / ('%03d-%do.json' % (seed, cycles))).write_text(
                    json.dumps(result, indent=2, default=str) + '\n')
                print(json.dumps({k: v for k, v in result.items() if k not in ('result', 'metadata')},
                                 default=str), seed, flush=True)
        return
    for seed in seeds:
        cycles_list = args.cycles if args.cycles else [short_of(seed), 100]
        for cycles in cycles_list:
            try:
                result = run(seed, cycles, args.output)
            except Exception as exc:                                  # noqa: BLE001
                result = dict(metadata=describe(seed), cycles=cycles, passed=False,
                              error='%s: %s' % (type(exc).__name__, exc))
            (args.output / ('%03d-%d.json' % (seed, cycles))).write_text(
                json.dumps(result, indent=2, default=str) + '\n')
            print(json.dumps({k: v for k, v in result.items() if k not in ('result', 'metadata')},
                             default=str), seed, flush=True)
            failed |= not result['passed']
    raise SystemExit(int(failed))


if __name__ == '__main__':
    main()
