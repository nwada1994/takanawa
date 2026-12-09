"""The added differential inputs of stages 3 and 4 (step 29, the rest 7; seeds 96 and up).

Run from the repository root with PYTHONPATH=src:scripts/dev and the main checkout's Python.  The 96
inputs of scripts/dev/differential_stage34.py (seeds 0 .. 95) are not changed; this module adds fourteen
inputs for the forms they did not cover (docs/findings/differential-stage34b.md): atoms on special
positions and negative-PART atoms near them in groups without a polar axis, and four pairs of
instructions whose values the first round could not compare (seeds 96 .. 107), then two inputs in which
two instructions act on each other (108, 109).  The generator, the data, the start and the
comparison are those of the first round; what differs is the model (every non-bonded pair of atoms of a
molecule is at least 2.3 A apart, so that no pair sits at the bond-radius limit of D-22), the chains of
the special positions (explicit, checked in every group) and the plan table below.  All output is under
out/diff29b/.

    differential_stage34b.py --list                     seed -> system, features, restraints
    differential_stage34b.py --check [--seeds ...]      geometry and what takanawa accepts (no SHELXL)
    differential_stage34b.py --seeds 96 97 --cycles 0   run SHELXL and takanawa and compare
"""
from __future__ import annotations

import argparse
import json
import math
import os
import sys
from contextlib import contextmanager
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))

import differential_stage34 as d34                       # noqa: E402
from takanawa.dev import shelxl                          # noqa: E402

OUT = ROOT / 'out/diff29b'
RUN_LOG = OUT / 'shelxl_runs.txt'
FIRST_SEED = 96

# the groups added to the generator's table (every one has its centre of symmetry, if any, at the origin)
d34.SYSTEMS.update({'P2/c': ('P 1 2/c 1', 'mono'), 'P21/m': ('P 1 21/m 1', 'mono'),
                    'Pnma': ('P n m a', 'orth')})

# ---------------------------------------------------------------------------------------------
# the model: the 6-atom motif of the first round with C5 moved so that C4...C5 is 2.40 A (it was 2.016 A,
# on the bond-radius limit of D-22: takanawa 2.02, shelxl 2.04 A).  C3 still has three neighbours (C2,
# C4, C5), C5 is a terminal atom, O6 stands alone, the other bonds and angles are those of the old motif.

MOTIF_B = np.array([(2, 2, 2), (3.45, 2, 2), (4.25, 3.2, 2.18), (5.5, 3.1, 2), (3.48, 4.40, 1.98), (6, 5, 5)])
BOND = (1.2, 1.7)        # A: what counts as a bond in the check of the model
NONBONDED = 2.3          # A: every other pair, with the images, is at least this far apart
START_NONBONDED = 2.1    # A: and in the start of the refinement

# the molecule of seed 109: copy 1 is MOTIF_B; copy 2 is a tetrahedral centre C9 (PART 0) with C10 and C11
# (PART 0) and the two alternative atoms C7 (PART 1) and C8 (PART 2) on the other two vertices (bonds 1.46,
# 1.48, 1.50, 1.50 A, C7...C8 2.45 A, every other non-bonded pair 2.40 A or more), and O12 on C10 (1.40 A).
# C9 is where MOTIF_B[2] + COPY_SHIFT is.
MOTIF_P2 = np.array([(9.26, 9.32, 6.27), (9.26, 7.58, 8.01), (10.13, 8.45, 7.14), (10.97, 9.29, 7.98),
                     (10.98, 7.60, 6.29), (11.28, 8.84, 9.27)])
MOTIF_P = np.vstack([MOTIF_B, MOTIF_P2])

# chains (A, orthogonal frame) of the negative-PART atom C2 near a symmetry element.  The axis is the
# b axis through the origin, the mirror the plane y = 0, the centre the origin; the near atom is 0.072,
# 0.06 and 0.072 A from the element (its image 0.144, 0.12 and 0.144 A).  Found by a search that grows
# the chain from the near atom and keeps one where every non-bonded pair (images included) is at least
# 2.3 A apart for every orientation about b and in every group below; checked again by `geometry`.
#   axis: C2 has two chain neighbours (C1, C3; with the images of both, a tetrahedral CH2 on the axis)
#   mirror, inversion: C2 has one (C3), the others hang from C3
CHAIN_NEAR_AXIS = np.array([(0.94, 3.89, 0.87), (0.06, 3.00, 0.04), (0.89, 2.13, -0.86),
                            (1.08, 2.75, -2.21), (2.51, 3.17, -2.36), (3.17, 2.51, -3.43)])
CHAIN_NEAR_MIRROR = np.array([(2.09, 1.23, -0.39), (0.00, 0.06, 0.00), (0.74, 1.34, 0.24),
                              (0.58, 1.79, 1.67), (1.40, 2.91, 2.22), (0.58, 4.07, 2.30)])
CHAIN_NEAR_INVERSION = np.array([(0.71, -2.26, 0.88), (0.06, 0.00, 0.04), (-0.17, -1.06, 1.08),
                                 (-1.60, -1.49, 1.18), (-2.34, -1.28, 2.47), (-3.54, -0.51, 2.44)])
CHAIN_INVERSION = d34.CHAIN_AXIS - np.array((0, 2, 0))       # the atom C1 on the centre
CHAINS = dict(axis=d34.CHAIN_AXIS, mirror=d34.CHAIN_MIRROR, inversion=CHAIN_INVERSION,
              near_axis=CHAIN_NEAR_AXIS, near_mirror=CHAIN_NEAR_MIRROR, near_inversion=CHAIN_NEAR_INVERSION)
# the coordinates of the atom C1 that the site symmetry fixes, by the position of the element in the
# group (the shift is a fraction added to the chain; the fixed values are written exactly)
ELEMENT_SHIFT = {
    ('P222', 'axis'): ((0, 0, 0), {0: 0.0, 2: 0.0}),            # 2 along b at x = 0, z = 0
    ('P2/c', 'axis'): ((0, 0, .25), {0: 0.0, 2: 0.25}),          # -x, y, -z + 1/2
    ('Pnma', 'mirror'): ((0, .25, 0), {1: 0.25}),                # x, -y + 1/2, z
    ('P21/c', 'inversion'): ((0, 0, 0), {0: 0.0, 1: 0.0, 2: 0.0}),
}
NEAR_SHIFT = {('P222', 'near_axis'): (0, 0, 0), ('P2/c', 'near_axis'): (0, 0, .25),
              ('P21/m', 'near_mirror'): (0, .25, 0), ('P21/c', 'near_inversion'): (0, 0, 0)}


def place_chain(ctx, chain, shift, fixed, phi_deg):
    """The six atoms of an explicit chain turned by phi about b, shifted by a fraction; `fixed` sets
    the coordinates of the first atom that its site symmetry fixes (exact values)."""
    system = ctx.system
    cart = d34.rotate_about_y(chain.copy(), math.radians(phi_deg))
    frac = np.array([system.uc.fractionalize(tuple(c)) for c in cart]) + np.array(shift)
    for k, value in fixed.items():
        frac[0][k] = value
    return frac


def f_spb(ctx, element='axis', phi=0.0):
    """Atom C1 of the chain on a two-fold axis, a mirror plane or an inversion centre (site occupancy
    10.5), the other atoms in general positions."""
    shift, fixed = ELEMENT_SHIFT[(ctx.spec['sys'], element)]
    frac = place_chain(ctx, CHAINS[element], shift, fixed, phi)
    for i, f in enumerate(frac):
        a = d34.new_atom(d34.NAMES[i], 2 if d34.NAMES[i].startswith('O') else 1, f,
                         d34.aniso_u(i, ctx.spec.get('uscale', 1.0)))
        ctx.atoms.append(a)
    a = ctx.atoms[0]
    a['sof'] = '10.5'
    a['xyz'] = [float(v) for v in frac[0]]
    a['free_u'] = False
    if element == 'inversion':
        a['free_site'] = [False] * 3
    else:
        a['u'] = ['0.025', '0.035', '0.045', '0', '0.001', '0']        # U12 = U23 = 0 (2 and m along b)
        a['free_site'] = [False, True, False] if element == 'axis' else [True, False, True]
    ctx.natoms = 6


def f_npb(ctx, element='near_axis', phi=0.0):
    """The negative-PART atom C2 (isotropic, PART -1) near an element; C3 starts PART 0 again.  The start
    keeps the near atom where it is along the directions that fix its distance from the element."""
    shift = NEAR_SHIFT[(ctx.spec['sys'], element)]
    frac = place_chain(ctx, CHAINS[element], shift, {}, phi)
    for i, f in enumerate(frac):
        ctx.atoms.append(d34.new_atom(d34.NAMES[i], 2 if d34.NAMES[i].startswith('O') else 1, f,
                                      d34.aniso_u(i, ctx.spec.get('uscale', 1.0))))
    a = ctx.atom('C2')
    a['u'] = ['0.040']
    a['pre'] += ['PART -1']
    a['free_site'] = {'near_axis': [False, True, False], 'near_mirror': [True, False, True],
                      'near_inversion': [False, False, False]}[element]
    ctx.atom('C3')['pre'] += ['PART 0']
    ctx.natoms = 6


def f_molb(ctx, natoms=12, motif=None):
    """The molecule of the first round's `molecule` with the motif above: one or two copies at a random
    orientation and place, every atom at least 2.5 A (2.3 where that fails) from the images.  `motif`
    (12 atoms) replaces the two copies of MOTIF_B (seed 109)."""
    template = MOTIF_B if natoms <= 6 else np.vstack([MOTIF_B, MOTIF_B + d34.COPY_SHIFT])
    if motif is not None:
        template = motif
    last = None
    for minimum in (d34.MIN_IMAGE, 2.3):
        try:
            frac = d34.place(ctx.system, template, ctx.rng, minimum=minimum)
            break
        except ValueError as e:
            last = e
    else:
        raise last
    for i, f in enumerate(frac):
        ctx.atoms.append(d34.new_atom(d34.NAMES[i], 2 if d34.NAMES[i].startswith('O') else 1, f,
                                      d34.aniso_u(i % 6, ctx.spec.get('uscale', 1.0))))
    ctx.natoms = natoms


def f_molp(ctx):
    """The 12-atom molecule of seed 109 (MOTIF_P): C7 and C8 are the two alternative atoms of a centre C9."""
    f_molb(ctx, 12, motif=MOTIF_P)


def f_tune(ctx, jitter=None, dmin=None):
    """The start's rms shift of the coordinates (A) and the resolution of the data (A): chosen so that
    the refinement converges (after the features that set the data)."""
    if jitter is not None:
        ctx.start_jitter = jitter
    if dmin is not None:
        ctx.data = dict(ctx.data, dmin=dmin)


d34.FEATURES.update(spb=f_spb, npb=f_npb, molb=f_molb, molp=f_molp, tune=f_tune)
d34.BUILDERS = tuple(dict.fromkeys(d34.BUILDERS + ('spb', 'npb', 'molb', 'molp')))

# ---------------------------------------------------------------------------------------------
# the plan: seed -> system, features, restraints.  Registered before the first SHELXL run
# (docs/findings/differential-stage34b.md).  `phi` is the turn of the chain about b (degrees), chosen
# with `--phi` as the one with the largest margin to 2.3 A in the group.

PLAN_B = {}


def plan(seed, *args, **kw):
    PLAN_B[seed] = d34.S(*args, **kw)


# F6 in groups without a polar axis: a two-fold axis (P222; P2/c with the axis at z = 1/4), a mirror
# (Pnma, y = 1/4), an inversion centre (P21/c)
plan(96, 'P222', [('spb', dict(element='axis', phi=100.0))],
     ['DELU', 'RIGU .004 .008 C1 C2 C3', 'ISOR .02 .04 C1'], natoms=6)
plan(97, 'P2/c', [('spb', dict(element='axis', phi=130.0))],
     ['SIMU .01 .02 2 C1 C2 C3', 'SAMEV', 'FLAT', 'CHIV 0 .1 C2'], natoms=6)
plan(98, 'Pnma', [('spb', dict(element='mirror', phi=60.0))], ['ISOR .02 .04 C1', 'SADI'], natoms=6)
plan(99, 'P21/c', [('spb', dict(element='inversion', phi=110.0))],
     ['ISOR .02 .04 C1', 'DELU', 'RIGU .004 .008 C1 C2 C3'], natoms=6)
# F7 in the same groups: the negative-PART atom 0.06 to 0.072 A from a two-fold axis (P222), a mirror
# (P21/m) and an inversion centre (P21/c) with DFIX (the forms D-114 accepts), and near a two-fold axis
# with a riding CH2 (P2/c)
plan(100, 'P222', [('npb', dict(element='near_axis', phi=70.0))], ['DFIX 1.46 .02 C2 C3'], natoms=6)
plan(101, 'P21/m', [('npb', dict(element='near_mirror', phi=150.0))], ['DFIX 1.46 .02 C2 C3'], natoms=6)
plan(102, 'P21/c', [('npb', dict(element='near_inversion', phi=35.0))], ['DFIX 1.46 .02 C2 C3'], natoms=6)
plan(103, 'P2/c', [('npb', dict(element='near_axis', phi=95.0)), ('hfix', {})], [], natoms=6)
# the four pairs: partly fixed U x HFIX, EXTI x OMIT s, inversion twin x BIND, PART x SADI and ISOR
plan(104, 'P21/c', [('molb', {}), ('pfu', {}), ('hfix', {}), ('tune', dict(jitter=.03))],
     ['DELU .01 .02 C3 C4'])
plan(105, 'Pbca', [('molb', {}), ('exti', {}), ('misc', 'omit_s'), ('tune', dict(jitter=.03))], ['DFIX'])
plan(106, 'P212121', [('molb', {}), ('itwin', {}), ('misc', 'bind'), ('tune', dict(jitter=.03))],
     ['ISOR .02 .04 C5', 'DANG'])
plan(107, 'P4/m', [('molb', {}), ('part', 'fix'), ('eadp', dict(names=('C7', 'C8'))),
                   ('tune', dict(jitter=.03))], ['SADI', 'ISOR'])
# the two inputs in which the two instructions of a pair act on each other (registered after the review of
# the twelve above, before the SHELXL runs of these two)
#   108: the HFIX parent C2 has partly fixed U (U11 and U13, the fields that enter U_eq): the riding H
#        has U = 1.2 U_eq(C2), so the fixed fields set the U of the H and its part of Fc
#   109: SADI compares the bond C9-C7 (PART 1) with C9-C8 (PART 2) and ISOR names C7 and C8; the
#        occupancies of the two parts are free variables (PART 1 21, PART 2 31, SUMP)
plan(108, 'P21/c', [('molb', {}), ('pfu', dict(name='C2', fixed=('U11', 'U13'))), ('hfix', {}),
                    ('tune', dict(jitter=.03))], [])
plan(109, 'P222', [('molp', {}), ('part', 'dis'), ('tune', dict(jitter=.03))],
     ['SADI .04 C9 C7 C9 C8', 'ISOR .02 .04 C7 C8'])
assert sorted(PLAN_B) == list(range(FIRST_SEED, FIRST_SEED + 14))

# the classes of the added seeds that differ from the automatic classification of the generator of the
# first round (docs/findings/differential-stage34b.md): seed -> (class, note).  Read by that classification.
# Empty: every input follows the automatic classification (pass; known I-28 for 106, whose short run is L.S. 1).
LABELS_B = {}


@contextmanager
def registered():
    """The plan and the labels of the added seeds are in the generator's tables for the length of the block
    (the generator reads them by seed; the first 96 seeds and their tests are not changed)."""
    registered.depth += 1
    if registered.depth == 1:
        registered.saved_labels = dict(d34.LABELS)
        d34.PLAN.update(PLAN_B)
        d34.LABELS.update(LABELS_B)
    try:
        yield
    finally:
        registered.depth -= 1
        if registered.depth == 0:
            for seed in PLAN_B:
                d34.PLAN.pop(seed, None)
            d34.LABELS.clear()
            d34.LABELS.update(registered.saved_labels)


registered.depth = 0

# ---------------------------------------------------------------------------------------------
# generation-time checks


def _cart(system, frac):
    return np.asarray(frac) @ np.array(system.uc.orthogonalization_matrix()).reshape(3, 3).T


def pair_report(system, frac, exempt_self, bonds=None):
    """The distances of every pair of atoms of the model, with the images.  `bonds` None: the bonds
    are the pairs closer than BOND[1]; a list of pairs: those are the bonds.  Returns (bonds,
    violations, nearest non-bonded distance).  A violation is a pair that is neither a bond (in BOND)
    nor farther than `NONBONDED` (the self image of an atom in `exempt_self` is left out)."""
    n = len(frac)
    cart = _cart(system, frac)
    image = d34.image_matrix(system, np.asarray(frac))
    found, bad, nearest = [], [], 1e9
    candidates = []
    for i in range(n):
        for j in range(i, n):
            if i == j and i in exempt_self:
                continue
            if i != j:
                candidates.append((i, j, float(np.linalg.norm(cart[i] - cart[j])), False))
            if image[i, j] < 1e8 and (i != j or i not in exempt_self):
                candidates.append((i, j, float(image[i, j]), True))
    for i, j, dist, is_image in candidates:
        if bonds is None or is_image:
            is_bond = dist < BOND[1] + (0.25 if bonds is not None else 0)
        else:
            is_bond = (i, j) in bonds or (j, i) in bonds
        if is_bond:
            found.append((i, j))
            if not BOND[0] <= dist < BOND[1] + (0.25 if bonds is not None else 0):
                bad.append((i, j, round(dist, 3), 'bond out of %s' % (BOND,)))
        else:
            nearest = min(nearest, dist)
            if dist < (NONBONDED if bonds is None else START_NONBONDED):
                bad.append((i, j, round(dist, 3), 'non-bonded' + (' (image)' if is_image else '')))
    return sorted(set(found)), bad, nearest


def geometry(ctx):
    """The checks of the model of a seed (true and start): (a) every pair that is not a bond is at least
    2.3 A apart, images included (2.1 A in the start), the bonds are 1.2 to 1.7 A; (b) the atoms on a
    special position and the negative-PART atoms are the intended ones only."""
    s = ctx.system
    atoms = [a for a in ctx.atoms if a['sfac'] != 3]
    names = [a['name'] for a in atoms]
    exempt = {i for i, a in enumerate(atoms) if a['sof'] in ('10.5', '10.25') and
              ctx.spec['feats'] and ctx.spec['feats'][0][0] == 'spb' and a['name'] == 'C1'}
    exempt |= {i for i, a in enumerate(atoms) if any(x.startswith('PART -') for x in a['pre'])}
    frac = np.array([[d34.site_value(v) for v in a['xyz']] for a in atoms])
    bonds, bad, nearest = pair_report(s, frac, exempt)
    start = [b for b in ctx.start_atoms() if b['sfac'] != 3]
    start_frac = np.array([[d34.site_value(v) for v in b['xyz']] for b in start])
    _, start_bad, start_nearest = pair_report(s, start_frac, exempt, bonds=set(bonds))
    label = lambda pairs: [(names[i], names[j], d, why) for i, j, d, why in pairs]      # noqa: E731
    return dict(bonds=len(bonds), nearest_non_bonded=round(nearest, 3), violations=label(bad),
                start_nearest_non_bonded=round(start_nearest, 3), start_violations=label(start_bad))


def best_phi(group, element, step=5):
    """For the plan table: (turn about b in degrees, nearest non-bonded distance, number of violations)
    of the chain `element` in `group`, every `step` degrees."""
    system = d34.System(group)
    if (group, element) in ELEMENT_SHIFT:
        shift, exempt = ELEMENT_SHIFT[(group, element)][0], {0}
    else:
        shift, exempt = NEAR_SHIFT[(group, element)], {1}
    result = []
    for phi in range(0, 360, step):
        cart = d34.rotate_about_y(CHAINS[element].copy(), math.radians(phi))
        frac = np.array([system.uc.fractionalize(tuple(c)) for c in cart]) + np.array(shift)
        _, bad, nearest = pair_report(system, frac, exempt)
        result.append((phi, nearest, len(bad)))
    return result


# ---------------------------------------------------------------------------------------------
# the generator's functions for the added seeds


def write_inputs(seed, root=None):
    with registered():
        return d34.write_inputs(seed, root or OUT / 'inputs')


def describe(seed):
    with registered():
        return d34.describe(seed)


def plan_short(seed):
    with registered():
        return d34.plan_short(seed)


def run(seed, cycles, output=None, inputs=None):
    with registered():
        return d34.run(seed, cycles, output or OUT / 'runs', inputs or OUT / 'inputs')


def run_control(seed, label, cycles, drop=(), replace=(), output=None):
    with registered():
        return d34.run_control(seed, label, cycles, drop, replace, output or OUT / 'controls')


def final_class(seed, results):
    with registered():
        return d34.final_class(seed, results)


def classify(seed, results):
    with registered():
        return d34.classify(seed, results)


def check(seed):
    """Geometry, special positions, and what takanawa does with the input (strict, no SHELXL)."""
    with registered():
        ctx, hkl = d34.write_inputs(seed, OUT / 'inputs')
        out = dict(d34.describe(seed), short=ctx.short, expect_refused=ctx.expect_refused)
        out['geometry'] = geometry(ctx)
        try:
            out['special'] = d34.special_atoms(ctx)
        except Exception as exc:                                       # noqa: BLE001
            out['special'] = 'error: %s' % exc
        out['takanawa'] = {}
        for c in (ctx.short, 100):
            out['takanawa'][c] = d34.refine_probe(ctx.start_text(c), hkl, OUT / 'check' / ('%03d-%d' % (seed, c)))
        out['n_data'] = len(hkl.splitlines()) - 1
    return out


def count_shelxl_runs():
    """Every SHELXL run of this process, one line `shelxl/NNN-C` in out/diff29b/shelxl_runs.txt (the first
    round's counter wrote its lines without the final newline).  The runs of the tests are not counted."""
    original = shelxl.run
    if getattr(original, 'counted', False):
        return

    def counted(directory, name, *args, **kwargs):
        if 'PYTEST_CURRENT_TEST' not in os.environ:
            RUN_LOG.parent.mkdir(parents=True, exist_ok=True)
            with open(RUN_LOG, 'a') as f:
                f.write('%s/%s\n' % (Path(directory).parent.name, Path(directory).name))
        return original(directory, name, *args, **kwargs)
    counted.counted = True
    shelxl.run = counted


def summary(directory, seeds):
    with registered():
        return d34.summary(directory, seeds)


def list_table():
    rows = []
    with registered():
        for seed in sorted(PLAN_B):
            d = d34.describe(seed)
            rows.append('%3d | %-24s | %-12s | %s | %s | %s' % (
                seed, d['system'], d['crystal'], d['centric'], ', '.join(d['features']) or '-',
                ' '.join(d['restraints']) or '-'))
    return rows


def markdown_table():
    """The registered table: seed, system, features, restraints, the short cycles, the number of
    reflections and what takanawa did in the generation-time check (out/diff29b/check/NNN.json)."""
    rows = ['| seed | space group | features | restraint | short cycles | number of reflections | takanawa acceptance (L.S. 100 converged) |',
            '|---:|---|---|---|---:|---:|---|']
    with registered():
        for seed in sorted(PLAN_B):
            d = d34.describe(seed)
            path = OUT / 'check' / ('%03d.json' % seed)
            info = json.loads(path.read_text()) if path.exists() else {}
            full = info.get('takanawa', {}).get('100', {})
            if full.get('outcome') == 'refined':
                status = 'accepted, %s' % ('converged' if full.get('converged') else 'not converged')
            else:
                status = '%s: %s' % (full.get('outcome', '-'), full.get('message', '')[:70])
            rows.append('| %d | %s | %s | %s | %d | %s | %s |' % (
                seed, d['system'], ', '.join(d['features']) or '-', ' '.join(d['restraints']) or '-',
                d34.plan_short(seed), info.get('n_data', '-'), status))
    return '\n'.join(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--list', action='store_true')
    parser.add_argument('--check', action='store_true')
    parser.add_argument('--table', action='store_true')
    parser.add_argument('--summary', action='store_true')
    parser.add_argument('--phi', nargs=2, metavar=('GROUP', 'ELEMENT'), help='the turns about b and their margin')
    parser.add_argument('--control', type=int, metavar='SEED', help='a control of one seed (with --label)')
    parser.add_argument('--label', default='ctl')
    parser.add_argument('--drop', nargs='*', default=[], help='instructions to drop in a control')
    parser.add_argument('--replace', nargs=2, action='append', default=[], metavar=('OLD', 'NEW'))
    parser.add_argument('--seeds', type=int, nargs='*')
    parser.add_argument('--cycles', type=int, nargs='*', help='default: the short run and 100')
    parser.add_argument('--output', type=Path, default=OUT / 'runs')
    args = parser.parse_args()
    seeds = args.seeds if args.seeds else sorted(PLAN_B)
    d34.OUT = OUT                                         # the first round's functions read these
    d34.RUN_LOG = RUN_LOG
    d34.count_shelxl_runs = count_shelxl_runs
    if args.list:
        print('\n'.join(list_table()))
        return
    if args.phi:
        for phi, nearest, n_bad in best_phi(*args.phi):
            print(phi, round(nearest, 3), n_bad)
        return
    OUT.mkdir(parents=True, exist_ok=True)
    if args.table:
        print(markdown_table())
        return
    if args.summary:
        for row in summary(args.output, seeds):
            print(json.dumps(row, default=str))
        return
    if args.control is not None:
        for cycles in (args.cycles or [100]):
            out = run_control(args.control, args.label, cycles, args.drop, [tuple(r) for r in args.replace])
            (OUT / 'controls').mkdir(parents=True, exist_ok=True)
            (OUT / 'controls' / ('ctl-%03d-%s-%d.json' % (args.control, args.label, cycles))).write_text(
                json.dumps(out, indent=2, default=str) + '\n')
            print(json.dumps(out, default=str))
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
    for seed in seeds:
        for cycles in (args.cycles if args.cycles else [plan_short(seed), 100]):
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
