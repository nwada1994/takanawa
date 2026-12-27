"""The table of the atoms of name.lst (`ATOM x y z sof U11 ... Ueq`), step L-6c, docs/findings/listing-atoms.md.

After the last cycle SHELXL lists every atom with its coordinates, sof and U, the isotropic atoms with one U
and the others with the six U_ij and Ueq.  With at least one cycle each atom has a second row of esds; with
L.S. 0 there is none and no blank line between the atoms.  A riding atom has no esds for its coordinates (the
row starts at the sof column).

The esds are those of the covariance matrix of the final structure, built again after the last cycle (that of
the last cycle itself when the final one is singular, with a warning; SHELXL's are always those of the last cycle:
a known difference of under 1%, docs/findings/listing-atoms.md section 3), through the constraints (`Refinement.
full_covariance`): the esd of a coordinate or of a U_ij is the square root of its variance (a U_ij of the
CIF convention is the u* element divided by the two reciprocal cell lengths), that of the sof the esd of the
occupancy, that of Ueq of an anisotropic atom the esd of the linear form of its u* elements that gives Ueq
(`cctbx.xray.structure.as_cif_block`'s way), that of an isotropic atom's U its variance
(`cctbx.covariance.variance_for_u_iso`).  The parameters that no cycle refines (a riding atom's U, a fixed
sof) have the esd 0.

The first column of the esd row is the mean positional esd in Angstrom.  SHELXL's definition of it is not
known (docs/findings/listing-atoms.md); `positional_esd` is takanawa's estimate.
"""

from __future__ import annotations

import math
from typing import NamedTuple

import numpy as np
from cctbx import adptbx, covariance
from scitbx import matrix

from . import listing
from .shelx import insfile

FIXED_GROUPS_WARNING = ("Warning: the esds of the atoms of an AFIX n = 1 or 2 group and of the placed atoms in the "
                        "table of the atoms are not verified")
FIRST_COLUMN_WARNING = ("Warning: the first column of the esds in the table of the atoms (SHELXL's mean positional "
                        "esd) is takanawa's estimate; SHELXL's definition of it is not verified")

_CIF_PAIRS = ((0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2))      # the u* elements u11 u22 u33 u12 u13 u23


def positional_esd(unit_cell, site_su):
    """takanawa's mean positional esd of an atom (Angstrom) from the esds of x, y, z (fractions): the square
    root of the sum of G_ii s_i^2 over the axes minus twice the sum of G_ij s_i s_j over the pairs, G the
    metric matrix of the cell.  For an orthogonal cell this is the root of the sum of the squares of the esds
    in Angstrom, which SHELXL's first column equals for the ordinary atoms of the surveyed listings; for the
    oblique cells it is the best of seven forms tried (monoclinic P2(1)/c, P1 and P-1 of the made-up
    structures: within the printing; a cell with all three angles near 70 degrees: 25% too large; an atom
    whose coordinates are strongly correlated with those of a neighbour, as the two atoms of a disorder: 30%
    too large).  SHELXL's definition is not known (docs/findings/listing-atoms.md)."""
    g11, g22, g33, g12, g13, g23 = unit_cell.metrical_matrix()
    s1, s2, s3 = site_su
    value = (g11 * s1 * s1 + g22 * s2 * s2 + g33 * s3 * s3
             - 2 * (g12 * s1 * s2 + g13 * s1 * s3 + g23 * s2 * s3))
    return math.sqrt(max(value, 0.0))


def listed_sof(atom, scatterer):
    """The sof the table lists: the one the .res holds without its 10 (the multiplicity share of a default
    sof on a special position, the fixed value as written, the product of the occupancy otherwise)."""
    weight = scatterer.weight_without_occupancy()
    if atom.sof_from == "default":
        return weight
    if atom.sof.kind == "fixed":
        return atom.sof.p
    if atom.sof.kind == "zero":
        return 0.0
    return scatterer.occupancy * weight


def listed_names(model, labels):
    """The names of the table of the atoms: the display names, and the part's letter of the pivot for an atom of
    PART 0 that a riding group of an atom of a PART holds (SHELXL names the H atoms of the group with the
    pivot's part: H3A_9999^a in a listing of the survey)."""
    names = list(labels)
    atoms = model.ins.atoms
    for group in model.afix_groups:
        if group.pivot is None or not atoms[group.pivot].part:
            continue
        for index in group.atoms:
            if not atoms[index].part and index != group.pivot:
                atom = atoms[index]
                names[index] = listing.display_name(atom.name, atom.element, atom.residue_number,
                                                    atoms[group.pivot].part)
    return names


def riding_atoms(model):
    """The indices of the atoms whose coordinates a riding group sets (the table lists no esd for them), and the
    hydrogen atoms of a rigid group (AFIX 6, 9: the other atoms of the group have esds).  A group that refines
    the length of its bond (AFIX n = 4, 8: `sizeable`) has esds, as SHELXL's listing shows."""
    atoms = model.ins.atoms
    return {index for group in model.afix_groups
            if (group.kind in ("riding_h", "riding", "rotating") and not group.sizeable)
            or group.kind == "rigid"
            for index in group.atoms
            if group.kind != "rigid" or insfile._is_hydrogen(atoms[index])}


def fixed_group_atoms(model):
    """The atoms of an AFIX n = 1 or 2 group and the placed atoms (hydrogens without coordinates that no group
    constrains): the BOND tables name them as not verified, and so does the table of the atoms (their esds are 0 for
    what the group does not refine)."""
    return {index for group in model.afix_groups if group.kind == "fixed" or group.placed for index in group.atoms}


class AtomValues(NamedTuple):
    """One atom as the tables of the atoms list it (name.lst, name.cif): the values of the structure that is written, and,
    where they were asked for, the esds (0 for what no cycle refines; a riding atom has the esds that the covariance carries
    over from its parent, which the tables do not print)."""

    site: tuple
    sof: float                  # as name.lst lists it (listed_sof)
    weight: float               # the share of the site: multiplicity / order of the space group
    occupancy: float            # the chemical occupancy
    u: tuple                    # (Uiso,) or U11 U22 U33 U23 U13 U12
    ueq: float | None
    site_su: tuple
    sof_su: float
    occupancy_su: float
    u_su: tuple
    ueq_su: float | None


def atom_values(refinement, with_su):
    """The AtomValues of the atoms in the order of the .ins."""
    r = refinement
    model = r.model
    structure = r.stored_structure()
    unit_cell = structure.unit_cell()
    scatterers = structure.scatterers()
    reciprocal = unit_cell.reciprocal_parameters()[:3]
    if with_su:
        covariance_matrix = r.full_covariance()
        diagonal = covariance_matrix.matrix_packed_u_diagonal()
        parameter_map = model.xray_structure.parameter_map()
        ueq_form = matrix.row(unit_cell.u_star_to_u_iso_linear_form())

    def sd(index):
        return math.sqrt(max(diagonal[index], 0.0)) if index >= 0 else 0.0

    for i, (atom, scatterer) in enumerate(zip(model.ins.atoms, scatterers)):
        sof = listed_sof(atom, scatterer)
        weight = scatterer.weight_without_occupancy()
        aniso = scatterer.flags.use_u_aniso()
        if aniso:
            u_cif = adptbx.u_star_as_u_cif(unit_cell, scatterer.u_star)
            u = (u_cif[0], u_cif[1], u_cif[2], u_cif[5], u_cif[4], u_cif[3])        # U11 U22 U33 U23 U13 U12
            ueq = scatterer.u_iso_or_equiv(unit_cell)
        else:
            u, ueq = (scatterer.u_iso,), None
        if not with_su:
            zero = (0.0,) * len(u)
            yield AtomValues(tuple(scatterer.site), sof, weight, scatterer.occupancy, u, ueq, (0.0,) * 3, 0.0, 0.0,
                             zero, 0.0 if aniso else None)
            continue
        e = parameter_map[i]
        site_su = tuple(sd(e.site + k) if e.site >= 0 else 0.0 for k in range(3))
        occupancy_su = sd(e.occupancy) if e.occupancy >= 0 else 0.0
        sof_su = occupancy_su * weight
        if aniso:
            if e.u_aniso >= 0:
                star = [sd(e.u_aniso + k) for k in range(6)]
                su_cif = [star[k] / (reciprocal[a] * reciprocal[b]) for k, (a, b) in enumerate(_CIF_PAIRS)]
                u_su = (su_cif[0], su_cif[1], su_cif[2], su_cif[5], su_cif[4], su_cif[3])
                block = covariance.extract_covariance_matrix_for_u_aniso(
                    i, covariance_matrix, parameter_map).matrix_packed_u_as_symmetric()
                variance = (ueq_form * matrix.sqr(block)).dot(ueq_form)
                ueq_su = math.sqrt(max(variance, 0.0))
            else:
                u_su, ueq_su = (0.0,) * 6, 0.0
        else:
            u_su = (math.sqrt(max(covariance.variance_for_u_iso(i, covariance_matrix, parameter_map), 0.0))
                    if e.u_iso >= 0 else 0.0,)
            ueq_su = None
        yield AtomValues(tuple(scatterer.site), sof, weight, scatterer.occupancy, u, ueq, site_su, sof_su, occupancy_su,
                         u_su, ueq_su)


def atom_rows(refinement, with_su):
    """The lines of the table of the atoms below its header: an atom's row, and with `with_su` the esd row and
    a blank line after it."""
    r = refinement
    model = r.model
    labels = listed_names(model, r._display_labels())
    unit_cell = r.stored_structure().unit_cell()
    riding = riding_atoms(model)
    lines = []
    for i, v in enumerate(atom_values(r, with_su)):
        lines.append(listing.atom_row(labels[i], v.site, v.sof, v.u, v.ueq))
        if not with_su:
            continue
        is_riding = i in riding
        lines.append(listing.atom_su_row(positional_esd(unit_cell, v.site_su), v.site_su, v.sof_su, v.u_su, v.ueq_su,
                                         riding=is_riding))
        lines.append("")
    return lines
