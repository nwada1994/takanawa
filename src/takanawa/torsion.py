"""The torsion angle of CH3 and OH groups whose hydrogen atoms have no coordinates
(AFIX m = 13, 14 made by HFIX 137, 147, 133, ...; docs/findings/hfix.md §6).

The manual describes a structure-factor calculation with the hydrogen atoms omitted.
Single-reflection controls identify the coefficients as epsilon times
(Fo - |Fc|) exp(i phi_c) / (1 + (2 sigma(Fo^2) / Fo^2)^2); a nonpositive intensity
contributes zero.  epsilon is the order of the rotational stabilizer of h (not the
number of centring translations).  These are the initial-search coefficients,
not the weights of the ordinary FMAP synthesis (docs/findings/hfix-initial-map.md).
The input scale (the first FVAR) is still used here; SHELXL does not take it, it estimates the scale
from the data (its table of the search is the same at 0.95 and 1.05 times the FVAR), and the estimate and its sampling of the
circle are not established.  Where the FVAR is not the scale of the data the angles differ, with a twin or without one (COD 2243994,
no twin: a hydrogen atom is up to 0.08 A from SHELXL's where the FVAR is 10 % off, 0.15 A at 20 %, and at 30 % or more an OH group is in
another maximum, 1 A or more, and a CH3 group is up to 0.2 A off; docs/findings/twin.md, 0.4.0).  With the scale right, a flat maximum can
still leave about 0.08 A (SHELXL's step and interpolation).  In particular COD 2022795 C7 is not yet within the acceptance criterion.

With a general twin the observation is divided by the share of the first component, and a measurement whose own index is a systematic
absence (it stays for another component that is present) has F = 0 for its first component: no coefficient.
"""

from __future__ import annotations

import math

import numpy as np
from cctbx import miller
from cctbx.array_family import flex
from scitbx.matrix import col

from . import dwcut
from .shelx import hgeom, orientation
from .shelx.hydrogens import HeavyAtoms, _canonical_order

COARSE_STEP = 2.0               # degrees of the first scan
FINE_STEP = 0.05                # degrees of the last
BLOCK = 4_000_000               # most phases calculated at once
SLOT_STEP = 120.0               # hgeom's torsion angle of the second atom of a smtbx rotating CH3
                                # group seen from the first (tests/unit/test_torsion.py)


def relative_sigma_weights(intensities, sigmas):
    """Initial-search weights on any common intensity scale, zero for I <= 0."""
    positive = np.maximum(np.asarray(intensities, dtype=float), 0.0)
    denominator = np.hypot(positive, 2.0 * np.asarray(sigmas, dtype=float))
    ratio = np.divide(positive, denominator, out=np.zeros_like(positive), where=positive > 0)
    return ratio * ratio


def twin_of(model):
    """(the matrices of the components in SHELXL's order, the first the identity; their fractions, the first one 1 - the sum of the
    others) of the TWIN of the model's instructions (the inversion twin's too), or None without a TWIN or where its numbers are not read
    (the policy refuses those).  A TWIN without BASF has equal fractions (0.5 of the inversion twin)."""
    from . import reflections
    ins = getattr(model, "ins", None)
    laws = None if ins is None else reflections.twin_laws(ins)
    if laws is None:
        return None
    matrices, n = laws
    after = {id(record) for record in ins.after_hklf}
    basf = [float(w.replace("D", "E").replace("d", "e")) for record in ins.by_keyword("BASF") if id(record) not in after
            for w in record.words]
    count = len(matrices)
    if len(basf) != count - 1:
        basf = [1.0 / count] * (count - 1)
    return matrices, [1.0 - sum(basf)] + basf


def is_general_twin(model):
    """Whether the TWIN of the model's instructions is a general twin (policy.is_general_twin) and not the inversion twin."""
    from .shelx import policy
    ins = getattr(model, "ins", None)
    return ins is not None and policy.is_general_twin(ins)


def first_component_share(model, fo_sq, xs, f1, twin):
    """|F1|^2 / (the mixed intensity) of each merged reflection of `fo_sq` for the structure `xs` (the model without the atoms that are
    searched for), F1 the structure factor `f1` of the first component and the mixed intensity the sum of the components' |F|^2 with
    their fractions: the share of the first component in the intensity, which divides the twin's observation into its components
    (Fo' of the Fourier data, docs/findings/twin.md, 0.4.0).  The lines of the components are those of the least squares (the index
    that the matrix makes of the representative of the class, F = 0 for an index that the symmetry extinguishes, the form factors of
    the measured index)."""
    from . import fourier_data, twin as twin_module
    from .reflections import representatives
    matrices, fractions = twin
    cs = xs.crystal_symmetry()
    sg = xs.space_group()
    own = np.array(list(fo_sq.indices()), dtype=np.int64).reshape(-1, 3)
    reps = representatives(own, sg, not fo_sq.anomalous_flag())
    first = np.abs(np.where(twin_module.absent_real(sg, reps), 0.0, f1)) ** 2
    mixed = fractions[0] * first
    for fraction, law in zip(fractions[1:], matrices[1:]):
        rounded, exact = twin_module.component_indices(reps, law)
        lines = fourier_data.component_factors([tuple(int(v) for v in h) for h in rounded], [tuple(int(v) for v in h) for h in reps], cs, xs,
                                               abin=False, absent=twin_module.absent_real(sg, exact))
        mixed = mixed + fraction * np.abs(np.asarray(lines)) ** 2
    share = np.ones(len(reps))
    np.divide(first, mixed, out=share, where=mixed > 0)
    return share


def _kept(xs, keep):
    """The atoms `keep` of `xs`, each with its U as it is: cctbx's `select` averages the U of an atom on a special
    position over its site, which the U that an atom takes from the first one of its EADP group need not allow (as
    in SHELXL, docs/findings/eadp-special.md)."""
    out = xs.select(keep)
    scatterers, original = out.scatterers(), xs.scatterers()
    for k, i in enumerate(i for i in range(keep.size()) if keep[i]):
        if scatterers[k].flags.use_u_aniso():
            scatterers[k].u_star = original[i].u_star
    return out


def difference_coefficients(model, fo_sq, atoms_out):
    """(h of every index of P1 as floats, complex coefficients) of the difference
    synthesis of the model without the atoms `atoms_out`.  With a TWIN the observation is divided into the first component's share of
    the mixed intensity that the model gives (`first_component_share`), as the Fourier data of a twin are."""
    xs = model.xray_structure
    keep = flex.bool([i not in atoms_out for i in range(xs.scatterers().size())])
    kept = _kept(xs, keep)
    fc = dwcut.structure_factors(fo_sq, kept)
    fc_data = np.array(fc.data())
    osf = model.free_variables[0] if model.free_variables else 1.0
    osf = osf if osf > 0 else 1.0
    fo = np.sqrt(np.maximum(np.array(fo_sq.data()), 0.0)) / osf
    # (a general twin only: the inversion twin's search is as it was before the general twins, in which the observation was not divided; the
    # hydrogen atoms moved by 0.001 A where it was, which is neither better nor worse than SHELXL's: docs/findings/twin.md, 0.4.0)
    twin = twin_of(model)
    if twin is not None and is_general_twin(model):
        from . import twin as twin_module
        # a measurement whose own index is a systematic absence (it stays for another component that is present) has F = 0 for its first
        # component: Fo' is 0 (the share below) and so is Fc.  The sum of the structure factor of cctbx and of the kernel does not vanish for
        # the absence of a lattice centring (it does for a glide plane and a screw axis), and the coefficient would be eps w (0 - |F|), a large
        # negative term (COD 2022833 in I2/a: 629 of 2035 measurements, the CH3 group 0.23 A from SHELXL's; docs/findings/twin.md, 0.4.0)
        own = np.array(list(fo_sq.indices()), dtype=np.int64).reshape(-1, 3)
        fc_data = np.where(twin_module.absent_real(xs.space_group(), own), 0.0, fc_data)
        fo = fo * np.sqrt(first_component_share(model, fo_sq, kept, fc_data, twin))
    amplitude = np.abs(fc_data)
    weight = relative_sigma_weights(fo_sq.data(), fo_sq.sigmas())
    # epsilon counts rotations that leave h unchanged.  It excludes centring
    # translations and does not identify h with -h.
    epsilon = np.asarray(fo_sq.epsilons().data(), dtype=float)
    coefficient = epsilon * weight * (fo - amplitude) * fc_data / np.maximum(amplitude, 1e-9)
    array = miller.array(
        miller_set=fo_sq.set().customized_copy(anomalous_flag=fc.anomalous_flag()),
        data=flex.complex_double(list(coefficient)))
    p1 = array.expand_to_p1()
    if not array.anomalous_flag():
        p1 = p1.generate_bijvoet_mates()
    h = np.array([tuple(i) for i in p1.indices()], dtype=float).reshape(-1, 3)
    return h, np.array(p1.data())


def density(h, coefficients, sites):
    """The sum of the coefficients' synthesis at the fractional `sites` (n, 3), without the
    constant factor."""
    out = np.empty(len(sites))
    step = max(1, BLOCK // max(len(h), 1))
    for start in range(0, len(sites), step):
        phase = 2.0 * np.pi * (sites[start:start + step] @ h.T)
        out[start:start + step] = np.real(np.exp(-1j * phase) @ coefficients)
    return out


def turned(site, centre, axis, degrees):
    a = math.radians(degrees)
    v = site - centre
    return centre + v * math.cos(a) + axis.cross(v) * math.sin(a) + axis * axis.dot(v) * (
        1.0 - math.cos(a))


def best_angle(h, coefficients, unit_cell, centre, axis, positions, period):
    """The angle (degrees, in [0, period)) that turns `positions` (Cartesian, scitbx
    cols) about the axis through `centre` to the largest sum of the synthesis at them."""
    def total(angles):
        sites = np.array([unit_cell.fractionalize(tuple(turned(p, centre, axis, a)))
                          for a in angles for p in positions])
        return density(h, coefficients, sites).reshape(len(angles), len(positions)).sum(axis=1)

    coarse = np.arange(0.0, period, COARSE_STEP)
    values = total(coarse)
    best = coarse[int(np.argmax(values))]
    fine = np.arange(best - COARSE_STEP, best + COARSE_STEP + 1e-9, FINE_STEP)
    values = total(fine)
    return float(fine[int(np.argmax(values))]) % period


def place(model, fo_sq):
    """Turn the hydrogen atoms of `model.torsion_groups` to the torsion angle where the
    difference density is largest.  Changes the sites of the atoms and, for CH3, the
    order of the constraint's atoms.  Returns the angles (degrees) turned by."""
    groups = [g for g in model.torsion_groups if g.m in (13, 14)]
    if not groups:
        return []
    xs = model.xray_structure
    uc = xs.unit_cell()
    scatterers = xs.scatterers()
    atoms_out = {i for i, scatterer in enumerate(scatterers)
                 if scatterer.scattering_type in ("H", "D")}
    h, coefficients = difference_coefficients(model, fo_sq, atoms_out)
    heavy = HeavyAtoms(model)
    turns = []
    for g in groups:
        c = g.constraint
        indices = list(c.constrained_site_indices)
        parent = c.pivot
        neighbours = heavy.neighbours(parent, g.m, heavy.group_part(indices))
        if len(neighbours) != 1:
            turns.append(None)
            continue
        centre = heavy.position(parent)
        axis = (centre - neighbours[0][1]).normalize()
        positions = [col(uc.orthogonalize(scatterers[i].site)) for i in indices]
        angle = best_angle(h, coefficients, uc, centre, axis, positions,
                           120.0 if g.m == 13 else 360.0)
        turned_positions = [turned(p, centre, axis, angle) for p in positions]
        # the atoms in the order of the file: the first of them is H1, at the place that
        # SHELXL gives to H1 (hgeom), and the rotating group follows it by -120 degrees
        order = _canonical_order(model, heavy, c, g.m, g.n, turned_positions, None)
        order = order if order is not None else list(range(len(indices)))
        by_file = sorted(indices)
        wanted = [turned_positions[j] for j in order]
        for i, p in zip(by_file, wanted):
            scatterers[i].site = uc.fractionalize(tuple(p))
        slots = list(by_file)
        if len(slots) == 3:
            # smtbx puts the second atom of the rotating group SLOT_STEP degrees after the
            # first about the bond; SHELXL has H2 at -120, so H2 goes to the third place
            bonded = neighbours[0]
            substituents = heavy.orientation(bonded[2], bonded[3], parent, orientation.PLACED, heavy.group_part(indices)).substituents
            reference = substituents[0][1] if substituents else hgeom._perpendicular_reference(
                centre, bonded[1], wanted[0])
            t = [hgeom.dihedral(p, centre, bonded[1], reference) for p in wanted[:2]]
            if abs(hgeom.wrap(t[1] - t[0] - SLOT_STEP)) > 60.0:
                slots[1], slots[2] = slots[2], slots[1]
        c.constrained_site_indices = tuple(slots)
        turns.append(angle)
    return turns
