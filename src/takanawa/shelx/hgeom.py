"""Which hydrogen atom of an idealised group is H1, H2, H3 (docs/findings/hfix.md).

smtbx puts the hydrogen atoms of a CH2, CH3 or =CH2 group in an order of its own.
SHELXL's order does not depend on the order of the atoms in the file or on the
coordinates of the hydrogen atoms it is given; only the first hydrogen atom of an
AFIX m = 13 group (torsion angle) is read from the input.  What it gives (found on the
final .res of 20 structures and on groups HFIX made):

- m = 2, CH2: with the two atoms X and Y bonded to the carbon in order of increasing
  bond length, H1 is the one on the side of (X - C) x (Y - C), that is H1 - H2 points
  that way (22 of 22 groups; file order of X and Y fails for 6 of them)
- m = 9, =CH2: H1 is in the plane of the nearest substituent Z of the atom X the carbon
  is bonded to, on the same side as Z (torsion H1-C-X-Z about 0), H2 on the opposite
- m = 3, CH3 staggered: Z is the shortest of the other bonds of the atom Y the carbon is
  bonded to (of PART 0 and of the PART of the group for a group in PART n:
  docs/findings/cif-inputs.md, 2.1.4); the torsions H-C-Y-Z of H1, H2, H3 are 180, -60, +60 degrees.  A rotating
  group (n = 7, 8) is ordered as the m = 13 groups: H1 is the first atom of the input (or the
  one at 180 degrees if the input has no coordinates), H2 and H3 follow by -120 and +120
- m = 13, CH3 with a torsion angle: H1, H2, H3 follow each other by -120 degrees in the
  same torsion angle; H1 is the atom of the input, or, when SHELXL finds the torsion
  angle itself, the one with the torsion angle (measured from the nearest other bond
  of the bonded atom) in [-112.5, 7.5) degrees: noise-free data at torsion angles
  every 15 degrees, and 14 methyl groups of deposited structures

Pure geometry on scitbx.matrix.col vectors.
"""

from __future__ import annotations

import math

# the lower end of the torsion angles (degrees) that SHELXL gives H1 of a CH3 group when it
# finds the torsion angle itself
H1_FROM = -112.5
TETRAHEDRAL = 109.4712206


def dihedral(p0, p1, p2, p3):
    """The torsion angle p0-p1-p2-p3 in degrees, about the bond p1-p2."""
    b0 = p0 - p1
    b1 = p2 - p1
    b2 = p3 - p2
    axis = b1.normalize()
    v = b0 - b0.dot(axis) * axis
    w = b2 - b2.dot(axis) * axis
    return math.degrees(math.atan2(axis.cross(v).dot(w), v.dot(w)))


def site_at_torsion(centre, bonded, reference, length, degrees, angle=TETRAHEDRAL):
    """The point `length` from `centre` that makes the angle `angle` (degrees) with the
    bond to `bonded` and the torsion angle `degrees` to `reference` (about that bond):
    dihedral(site, centre, bonded, reference) = degrees."""
    axis = (bonded - centre).normalize()
    ref = reference - bonded
    first = (ref - ref.dot(axis) * axis).normalize()
    second = axis.cross(first)
    t, a = math.radians(degrees), math.radians(angle)
    for sign in (1.0, -1.0):
        direction = math.cos(a) * axis + math.sin(a) * (
            math.cos(t) * first + sign * math.sin(t) * second)
        site = centre + length * direction
        if abs(wrap(dihedral(site, centre, bonded, reference) - degrees)) < 1e-6:
            return site
    raise ValueError("no site at the torsion angle %g" % degrees)


def wrap(angle):
    """Angle in degrees in (-180, 180]."""
    a = (angle + 180.0) % 360.0 - 180.0
    return 180.0 if a == -180.0 else a


def _nearest(angles, target, taken=()):
    best, best_d = None, None
    for i, a in enumerate(angles):
        if i in taken:
            continue
        d = abs(wrap(a - target))
        if best is None or d < best_d:
            best, best_d = i, d
    return best


def order_ch2(carbon, neighbours, positions):
    """m = 2.  neighbours: (distance, position) of the two bonded atoms.  Returns the
    indices of `positions` in SHELXL's order, or None when the geometry has no answer."""
    if len(neighbours) != 2 or len(positions) != 2:
        return None
    (_, x), (_, y) = sorted(neighbours, key=lambda t: t[0])
    normal = (x - carbon).cross(y - carbon)
    if (positions[0] - positions[1]).dot(normal) > 0:
        return [0, 1]
    return [1, 0]


def order_terminal_ch2(carbon, bonded, substituent, positions):
    """m = 9.  bonded: the atom X the carbon is bonded to, substituent: the nearest
    substituent Z of X (None if X has none).  H1 is on the side of Z."""
    if substituent is None or len(positions) != 2:
        return None
    t = [dihedral(p, carbon, bonded, substituent) for p in positions]
    first = _nearest(t, 0.0)
    return [first, 1 - first]


def order_staggered_ch3(carbon, bonded, reference, positions):
    """m = 3.  reference: the atom Z at the shortest other bond of the bonded atom Y."""
    if reference is None or len(positions) != 3:
        return None
    t = [dihedral(p, carbon, bonded, reference) for p in positions]
    first = _nearest(t, 180.0)
    second = _nearest(t, -60.0, taken=(first,))
    third = ({0, 1, 2} - {first, second}).pop()
    return [first, second, third]


def order_rotating_ch3(carbon, bonded, reference, positions, first=None, start=None):
    """m = 13 (and m = 3 with n = 7, 8).  first: the index in `positions` of the hydrogen
    atom the input has as H1, or None when the torsion angle was found by SHELXL (then H1
    is the one with a torsion angle in [H1_FROM, H1_FROM + 120), or, with `start` (the
    staggered m = 3), the one nearest to that angle)."""
    if len(positions) != 3:
        return None
    if reference is None:
        reference = _perpendicular_reference(carbon, bonded, positions[0])
    t = [dihedral(p, carbon, bonded, reference) for p in positions]
    if first is None and start is not None:
        first = _nearest(t, start)
    elif first is None:
        inside = [i for i, a in enumerate(t) if H1_FROM <= wrap(a) < H1_FROM + 120.0]
        first = inside[0] if inside else _nearest(t, H1_FROM + 60.0)
    second = _nearest(t, wrap(t[first] - 120.0), taken=(first,))
    third = ({0, 1, 2} - {first, second}).pop()
    return [first, second, third]


def _perpendicular_reference(carbon, bonded, position):
    """A point to measure torsion angles from when the bonded atom has no other bond:
    the first hydrogen atom itself (only differences of angles are used then)."""
    return bonded + (position - carbon).cross(bonded - carbon)


def nearest_index(positions, target):
    best, best_d = None, None
    for i, p in enumerate(positions):
        d = (p - target).length()
        if best is None or d < best_d:
            best, best_d = i, d
    return best
