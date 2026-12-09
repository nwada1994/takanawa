"""Initial geometry of the circular AFIX fragments."""

from smtbx.refinement.constraints.rigid import idealised_fragment

# AFIX m of the groups whose shape SHELXL fits with n = 6 or 9 (spec 6.4).  takanawa fits m = 5
# and 6 only; policy refuses 10 and 11 until they are fitted.  m = 7 is left out: smtbx has no
# shape for it and policy refuses it
SHELXL_FITTED_M = (5, 6, 10, 11)

# SHELXL cannot fit a group in which an atom lies closer than this to a symmetry image of another
# atom of the group (silent-input-audit-3.md, E31)
MIN_IMAGE_DISTANCE = 0.5

IDENTITY_ROTATION = (1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0)


def fit_circular_group(ins, group, unit_cell):
    """Return fractional sites for the input atoms of a pentagon or hexagon."""
    fragment = idealised_fragment()
    name, default = {5: ('Cp', 1.42), 6: ('Ph', 1.39)}[group.m]
    shape = fragment.generate_fragment(name, (group.d or default,))
    references = [unit_cell.orthogonalize(tuple(c.value(ins.fvar) for c in ins.atoms[i].site))
                  for i in group.atoms]
    fitted = fragment.fit(shape, references)
    return {i: unit_cell.fractionalize(site) for i, site in zip(group.atoms, fitted)}


def overlapping_pair(ins, group, crystal_symmetry):
    """(a, b), the first pair of atoms of a fitted group in which atom a (later in the group) lies
    less than MIN_IMAGE_DISTANCE from a symmetry image of atom b, or None if no pair does.

    The images are those of the operations of the space group other than the identity (centring
    translations included), each at its nearest lattice translation (unit_cell.mod_short_distance).
    An atom and its own images, that is a special position, is not compared here."""
    unit_cell = crystal_symmetry.unit_cell()
    operations = [op for op in crystal_symmetry.space_group().all_ops() if not _is_identity(op)]
    sites = {i: tuple(c.value(ins.fvar) for c in ins.atoms[i].site) for i in group.atoms}
    for j, a in enumerate(group.atoms):
        for b in group.atoms[:j]:
            for op in operations:
                image = _operate(op, sites[b])
                if unit_cell.mod_short_distance(sites[a], image) < MIN_IMAGE_DISTANCE:
                    return a, b
    return None


def _is_identity(op):
    return (op.r().as_double() == IDENTITY_ROTATION
            and all(abs(t - round(t)) < 1e-9 for t in op.t().as_double()))


def _operate(op, x):
    """The fractional site x moved by the operation op (before the lattice translations)."""
    r, t = op.r().as_double(), op.t().as_double()
    return tuple(r[3 * i] * x[0] + r[3 * i + 1] * x[1] + r[3 * i + 2] * x[2] + t[i]
                 for i in range(3))
