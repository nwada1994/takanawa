"""SHELXL's `Idealized hydrogen atom generation before cycle n` (step L-6e, docs/findings/listing-diagnostics.md,
section 2.4): for each hydrogen atom that an AFIX or HFIX places, its position, the AFIX mn, the X-H distance, the
shift from the position before, the atom it is bonded to and the atoms that fix the conformation.

The rows follow the AFIX groups of the model (`model.afix_groups`: riding, rotating or placed groups), in the order
of the atoms.  The atoms of the conformation: all the non-hydrogen atoms bonded to the parent for the groups on a
parent with 1, 2 or 4 neighbours (AFIX m = 1, 2, 4), the neighbour of the parent and a neighbour of that for the
staggered groups of m = 3 and 9, the neighbour and the first hydrogen atom of the group for the rotating groups
(m = 8, 13, 14), and the neighbour for m = 16.  The other forms (the clusters m = 15, m = 12, the groups of the
AFIX n = 4 with a refined distance) are named as not verified."""

from __future__ import annotations

import math

from cctbx import sgtbx

from . import listing
from .shelx import bonds, hfix, orientation

HEADING = " Idealized hydrogen atom generation before cycle %3d"
COLUMNS = " Name     x       y       z    AFIX  d(X-H)  shift  Bonded to  Conformation determined by"
GENERATING = ("riding", "riding_h", "rotating")
ALL_NEIGHBOURS = (1, 2, 4)
NEIGHBOUR_AND_SUBSTITUENT = (3, 9)
NEIGHBOUR_AND_HYDROGEN = (8, 13, 14)
NEIGHBOUR_ONLY = (16,)
UNVERIFIED_FORM = ("Warning: Idealized hydrogen atom generation: the atoms that determine the conformation of an "
                   "AFIX %s group (%s) are not verified against SHELXL; the row is written without them")
# the groups (AFIX m) whose atoms of the conformation agreed with SHELXL's in only some of the rows of its past listings
# (the first table of 391 listings; docs/findings/listing-diagnostics.md, sections 2.4 and 13): rows that agreed, rows
AGREEMENT = {1: (133, 140), 2: (826, 870), 3: (258, 261), 4: (941, 999), 16: (52, 53)}
PARTLY_VERIFIED = ("Warning: Idealized hydrogen atom generation: the atoms that determine the conformation of the "
                   "groups with m = %s may differ from SHELXL's")
ORIGIN_SHIFT = ("Warning: Idealized hydrogen atom generation: the shift of a hydrogen atom with no coordinates (0 0 0) in "
                "the first table is measured from the origin (AFIX m = %s; found for 14 inputs, SHELXL's own rule was "
                "not found)")
STAGGERED_SHIFT = ("Warning: Idealized hydrogen atom generation: the shift of the second and third hydrogen atom of an "
                   "AFIX 33 group with no coordinates in the first table is written as 0.000, where SHELXL's differed "
                   "by about 1.5 A in the input seen")

def _is_hydrogen(atom):
    return atom.element.upper() in ("H", "D")


def _name(atom):
    """The name with the residue number and the mark of the PART (C2_1, H3A_9999^a), as the columns after the first
    have it."""
    return listing.display_name(atom.name, atom.element, atom.residue_number, atom.part)


def _heavy_neighbours(graph, ins, index):
    """The atoms bonded to `index`, no hydrogen atom, nearest first, as (index, reference)."""
    out = []
    for ref in graph.neighbours(index):
        if not _is_hydrogen(ins.atoms[ref.index]):
            out.append((ref.index, ref))
    return out


def _of_the_group(ins, group, atoms, allowed):
    """`atoms` ((index, reference): the atoms bonded to an atom) that the group takes: those of the PARTs in `allowed` (None: every PART);
    every one if none is."""
    kept = [t for t in atoms if allowed is None or ins.atoms[t[0]].part in allowed]
    return kept or atoms


def conformation(graph, ins, group, hydrogen):
    """([names], unverified form or None) of the atoms that determine the conformation of the hydrogen atom
    `hydrogen` of the AFIX group `group`.  Of the atoms bonded to the parent, the ones of PART 0 and of the PART of the group count (those of
    PART 0 and of the lowest PART for a group in PART 0 on a parent bonded to the atoms of two or more PARTs, and the PARTs that a BIND links
    to it: `bonds.allowed_parts`), and of the substituents of X those of PART 0 and of the PART of the group (`bonds.substituent_parts`;
    docs/findings/cif-inputs.md, 2.1 and 2.1.4)."""
    m = group.mn // 10
    pivot = group.pivot
    pairs = bonds.bind_pairs(ins)
    part = ins.atoms[group.atoms[0]].part if group.atoms else 0
    every = _heavy_neighbours(graph, ins, pivot)
    near = _of_the_group(ins, group, every, bonds.allowed_parts(
        part, [ins.atoms[i].part for i, _ in every], bonds.positive_links(pairs)))
    if m in ALL_NEIGHBOURS:
        return [_name(ins.atoms[i]) for i, _ in near], None
    if m in NEIGHBOUR_ONLY:
        return [_name(ins.atoms[near[0][0]])] if near else [], None
    if not near:
        return [], "no neighbour"
    substituents_of = bonds.substituent_parts(part, pairs)

    def substituent(first_index, first_ref):
        """The atom that orients the group among the substituents of X (`orientation.orient`: the reference, the nearest unless the nearest
        is in line with the parent and X), or None."""
        uc = graph.structure.unit_cell()
        op_x = sgtbx.rt_mx(first_ref.operation)
        x = op_x * graph.sites[first_index]
        found = []
        for i, ref in _heavy_neighbours(graph, ins, first_index):
            op = op_x.multiply(sgtbx.rt_mx(ref.operation))
            if i == pivot and op.is_unit_mx():
                continue
            site = op * graph.sites[i]
            found.append((i, ref, (uc.distance(site, x), uc.orthogonalize(site), ins.atoms[i].element.upper() == "C")))
        found = _of_the_group(ins, group, found, substituents_of)
        chosen = orientation.orient(orientation.rule_for(m, hfix.has_no_coordinates([ins.atoms[i] for i in group.atoms]), group.n), uc.orthogonalize(graph.sites[pivot]), uc.orthogonalize(x), [t[2] for t in found])
        return found[chosen.order[0]][0] if chosen.order else None
    first = near[0][0]
    if m in NEIGHBOUR_AND_HYDROGEN or (m == 3 and group.mn % 10 in (7, 8)):
        # (a CH3 of n = 7 or 8, a turning group, names the neighbour and its first hydrogen atom as AFIX 137 does, with or without coordinates)
        # a group in PART 0 on a parent that bonds to the atoms of PARTs only has its hydrogen atom named with the PART of the bond it counts
        h = ins.atoms[group.atoms[0]]
        return [_name(ins.atoms[first]), listing.display_name(h.name, h.element, h.residue_number, h.part or ins.atoms[first].part)], None
    if m in NEIGHBOUR_AND_SUBSTITUENT:
        found = substituent(first, near[0][1])
        return [_name(ins.atoms[first])] + ([_name(ins.atoms[found])] if found is not None else []), None
    return [], "m = %d" % m


PLACED_AT_READING = (3, 8, 13, 14)       # AFIX m of the groups that SHELXL places before the table (the staggered and
                                         # rotating groups): a hydrogen atom of the .ins with no coordinates has no shift


def initial_site(ins, index, m, sites):
    """The position that the shift of the first table is measured from: the position of the .ins, and for a hydrogen
    atom with no coordinates (0 0 0, an HFIX) the origin, except in the groups SHELXL places before the table (m = 3,
    8, 13, 14), where it is the position in the table (no shift)."""
    written = tuple(float(c.written) for c in ins.atoms[index].site)
    if any(written) or m in PLACED_AT_READING:
        return written if any(written) else tuple(sites[index])
    return written


def rows(model, graph, sites, previous):
    """([(line, unverified)], notes): the rows of the table for the positions `sites` of the atoms (fractional, one
    per atom), the shifts measured from `previous` (None: the table before the first cycle, measured from the
    positions of the .ins, initial_site)."""
    ins = model.ins
    unit_cell = model.xray_structure.unit_cell()
    groups = [g for g in model.afix_groups if (g.kind in GENERATING or g.placed) and g.pivot is not None and g.atoms]
    by_atom = {}
    for g in groups:
        for index in g.atoms:
            by_atom[index] = g
    lines, notes = [], []
    for index in sorted(by_atom):
        g = by_atom[index]
        atom = ins.atoms[index]
        if not _is_hydrogen(atom) or g.mn // 10 == 0:
            # the hydrogen atoms of an AFIX 7 group (m = 0) or the atoms of a rigid group: no row was observed
            notes.append((g.mn, "not listed"))
            continue
        x = sites[index]
        distance = unit_cell.distance(sites[g.pivot], x)
        origin = previous[index] if previous is not None else initial_site(ins, index, g.mn // 10, sites)
        shift = unit_cell.distance(origin, x)
        names, unverified = conformation(graph, ins, g, index)
        if unverified:
            notes.append((g.mn, unverified))
        elif g.mn // 10 in AGREEMENT:
            notes.append((g.mn, "partly"))
        if previous is None and not any(float(c.written) for c in atom.site):
            m = g.mn // 10
            if m not in PLACED_AT_READING:
                notes.append((g.mn, "origin"))
            elif m == 3 and g.atoms.index(index) > 0:
                notes.append((g.mn, "staggered"))
        lines.append(" %-4s%8.4f%8.4f%8.4f%5d%8.3f%8.3f   %-14s%s" % (
            listing.atom_name(atom.name, atom.element), x[0], x[1], x[2], g.mn, distance, shift, _name(ins.atoms[g.pivot]),
            "".join("%s  " % n for n in names)))
    return lines, notes


NOT_LISTED = ("Warning: Idealized hydrogen atom generation: the atoms of an AFIX %s group are not listed (SHELXL's "
              "table for a group with m = 0 or for atoms that are no hydrogen atoms was not observed)")


def unverified_notes(notes):
    """The warnings for the notes of `rows` (D-116, 4), each once: a form that is not written or not verified for
    each AFIX mn, the forms that agreed in part (`AGREEMENT`) and the shifts of the first table named with the
    m of the groups."""
    seen, out = set(), []
    by_kind = {"partly": set(), "origin": set(), "staggered": set()}
    for mn, why in notes:
        if why in by_kind:
            by_kind[why].add(mn // 10)
        elif (mn, why) not in seen:
            seen.add((mn, why))
            out.append((NOT_LISTED % mn) if why == "not listed" else UNVERIFIED_FORM % (mn, why))
    if by_kind["partly"]:
        out.append(PARTLY_VERIFIED % "; ".join("%d (the atoms agreed in %d of %d rows of SHELXL's past listings)" % (m, *AGREEMENT[m])
                                           for m in sorted(by_kind["partly"])))
    if by_kind["origin"]:
        out.append(ORIGIN_SHIFT % ", ".join(str(m) for m in sorted(by_kind["origin"])))
    if by_kind["staggered"]:
        out.append(STAGGERED_SHIFT)
    return out
