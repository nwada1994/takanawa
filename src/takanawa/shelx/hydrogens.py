"""Riding hydrogen atoms: SHELXL's checks of the groups, the hydrogen atoms that
come with no coordinates, and the order of the atoms in a group
(docs/findings/hfix.md).

- `check_riding_groups`: the connectivity SHELXL needs for each AFIX group of
  hydrogen atoms, with its texts for what is wrong
- `idealise_riding_hydrogens`: put the hydrogen atoms that have the coordinates
  0 0 0 (what HFIX makes) at their ideal places, and give the atoms of a group
  SHELXL's order (hgeom)
"""

from __future__ import annotations

import math
from dataclasses import dataclass

import smtbx.refinement.constraints as smtbx_constraints
import smtbx.refinement.constraints.geometrical.hydrogens as smtbx_hydrogens
import smtbx.utils
from cctbx.array_family import flex
from scitbx.matrix import col

from .. import listing
from . import bonds, connectivity, hfix, hgeom, orientation, sfac
from .insfile import OpenStars, ShelxMessages, display_name
from .pairs import operations
from .constraints import riding_hydrogen_type
from .model import RIDING_H_CONSTRAINTS
from .policy import Refused
from .restraints import AtomRef

# smtbx treats an X-H distance of at most this as a dummy and takes the standard one
DUMMY_DISTANCE = 0.4
DUMMY_ASIDE = 0.05
EQUIVALENT = 0.01     # A: an atom and its image farther apart than this are two sites (SHELXL names the image `C2_$1`)
TERMINATING = "TERMINATING BECAUSE OF BAD HFIX OR AFIX INSTRUCTIONS"


@dataclass
class TorsionGroup:
    """A riding CH3 or OH group (AFIX m = 13, 14) with no coordinates: its torsion angle is
    found from the difference density (takanawa.torsion)."""
    constraint: object
    m: int
    n: int


def is_hydrogen(scatterer):
    return scatterer.scattering_type in ("H", "D")


class HeavyAtoms:
    """The bonds between the atoms that are not hydrogen atoms (the hydrogen atoms of
    a group with no coordinates are not in the right place yet, and the bonds of
    the others decide nothing here)."""

    def __init__(self, model):
        xs = model.xray_structure
        scatterers = xs.scatterers()
        n = scatterers.size()
        keep = flex.bool([not is_hydrogen(scatterers[i]) for i in range(n)])
        self.structure = xs.select(keep)
        conformers, exclusions = bonds.indices_for_riding(model)
        connectivity = smtbx.utils.connectivity_table(
            self.structure, conformer_indices=conformers.select(keep),
            sym_excl_indices=exclusions.select(keep), radii=sfac.radii_by_type(model.ins))
        bonds.exclude_negative_symmetry(connectivity, [a.part for a in model.ins.atoms if keep[a.index]])
        self.table = connectivity.pair_asu_table.extract_pair_sym_table(
            skip_j_seq_less_than_i_seq=False, all_interactions_from_inside_asu=True)
        self.parts = [a.part for a in model.ins.atoms]
        # the `BIND m n` of PART numbers (signed, as read): a group counts the bonds to the atoms of the PARTs that link to its PART
        # (bonds.allowed_parts: the positive ones) and takes the substituents of X from those (bonds.substituent_parts: the signs as written)
        self.pairs = bonds.bind_pairs(model.ins)
        self.links = bonds.positive_links(self.pairs)
        self.old = [i for i in range(n) if keep[i]]
        self.new = {o: k for k, o in enumerate(self.old)}
        self.unit_cell = xs.unit_cell()
        self.environment = None

    def position(self, old_index, op=None):
        k = self.new[old_index]
        site = self.structure.scatterers()[k].site
        if op is not None:
            site = op * site
        return col(self.unit_cell.orthogonalize(site))

    def group_part(self, atoms):
        """The PART (as read, signed: 0 for no PART) of the hydrogen atoms (indices) of a group."""
        return bonds.group_part(self.parts, atoms)

    def allowed(self, old_index, part=None, links=None):
        """The PARTs (numbers) of the bonds of the atom that a group of hydrogen atoms in PART `part` counts (`bonds.allowed_parts`, with
        the `links` of BIND: those of the input unless given); None: every bond (also for `part` None: no group)."""
        if old_index not in self.new:
            return None
        return bonds.allowed_parts(part, [self.parts[self.old[j]] for j in self.table[self.new[old_index]]],
                                   self.links if links is None else links)

    def bonded_atoms(self, old_index):
        """The indices (as in the model) of the atoms bonded to the atom (the same atom twice for two operations)."""
        if old_index not in self.new:
            return []
        return [self.old[j] for j in self.table[self.new[old_index]]]

    def bonded_parts(self, old_index):
        """The PARTs (as read, not 0) of the atoms bonded to the atom."""
        if old_index not in self.new:
            return set()
        return {self.parts[self.old[j]] for j in self.table[self.new[old_index]]} - {0}

    def neighbours(self, old_index, m=None, part=None, links=None):
        """(distance, position, index, op) of the atoms bonded to the atom, nearest
        first; the position is that of the symmetry equivalent op * x.  With the AFIX m
        of a hydrogen group on the atom, only the bonds SHELXL counts for it (bonds.py);
        with its PART n (not 0), only the bonds to the atoms of PART 0 and PART n, which are
        all it counts, and with PART 0 on a parent bonded to atoms of two or more PARTs the bonds to the atoms of PART 0 and of
        the lowest PART (docs/findings/cif-inputs.md, 2.1); with no `part`, every bond.  `links`: the BIND of PART numbers to take
        (those of the input unless given: `()` for none)."""
        if old_index not in self.new:
            return []
        k = self.new[old_index]
        centre = self.position(old_index)
        allowed = self.allowed(old_index, part, links)
        out = []
        for j, ops in self.table[k].items():
            if allowed is not None and self.parts[self.old[j]] not in allowed:
                continue
            for op in operations(ops):
                if j == k and op.is_unit_mx():
                    continue
                p = self.position(self.old[j], op)
                out.append(((p - centre).length(), p, self.old[j], op))
        out.sort(key=lambda t: t[0])
        if m is None:
            return out
        return bonds.counted(out, m, lambda b: len(self.substituents(b[2], b[3], old_index, part)))

    def listed(self, old_index, m=None, part=None):
        """The bonds that SHELXL names in the text of a bad group (`BONDS TO`): the ones that `neighbours` counts, and every bond to
        an atom of another PART than the ones it counts, nearest first (it names them all, however far they are:
        docs/findings/cif-inputs.md, 2.1)."""
        counted = self.neighbours(old_index, m, part)
        allowed = self.allowed(old_index, part)
        if allowed is None:
            return counted
        others = [t for t in self.neighbours(old_index) if self.parts[t[2]] not in allowed]
        return sorted(counted + others, key=lambda t: t[0])

    def is_equivalent(self, bond):
        """Whether a bond of `neighbours` or `substituents` (the atom is the fourth item's operation of the atom in the asymmetric unit)
        is to a symmetry equivalent that lies elsewhere than the atom (X on a special position is its own equivalent: no)."""
        return (bond[1] - self.position(bond[2])).length() > EQUIVALENT

    def near(self, old_index, cutoff, elements):
        """Positions (Cartesian) of the atoms of `elements` within `cutoff` of the atom,
        symmetry equivalents included, as (index, op, position); the atom itself (unit
        operator) is left out."""
        if self.environment is None or self.environment[0] < cutoff:
            pair_table = self.structure.pair_asu_table(distance_cutoff=cutoff)
            self.environment = (cutoff, pair_table.extract_pair_sym_table(
                skip_j_seq_less_than_i_seq=False, all_interactions_from_inside_asu=True))
        k = self.new[old_index]
        scatterers = self.structure.scatterers()
        out = []
        for j, ops in self.environment[1][k].items():
            if scatterers[j].scattering_type not in elements:
                continue
            for op in operations(ops):
                if j == k and op.is_unit_mx():
                    continue
                out.append((self.old[j], op, self.position(self.old[j], op)))
        return out

    def substituents(self, old_index, op, parent, part=None):
        """(distance, position, index, operation) of the atoms bonded to the neighbour op * x_old_index
        of `parent`, other than parent itself, nearest first.  With the PART `part` (not 0) of a group of hydrogen atoms on the parent, only
        the atoms of the PARTs that its orientation is taken from (`bonds.substituent_parts`: docs/findings/cif-inputs.md, 2.1.4).  The
        one that orients the group is not always the first: `orientation`."""
        k = self.new[old_index]
        parent_k = self.new[parent]
        centre = self.position(old_index, op)
        allowed = bonds.substituent_parts(part, self.pairs)
        out = []
        for j, ops in self.table[k].items():
            if allowed is not None and self.parts[self.old[j]] not in allowed:
                continue
            for op_j in ops:
                total = op.multiply(op_j)
                if j == parent_k and total.is_unit_mx():
                    continue
                p = self.position(self.old[j], total)
                out.append(((p - centre).length(), p, self.old[j], total))
        return [out[i] for i in orientation.nearest_first([t[0] for t in out])]

    def orientation(self, old_index, op, parent, rule, part=None):
        """The `Oriented` group on `parent` bonded to op * x_old_index: its substituents with the reference first, and whether SHELXL stops
        on it (`orientation.orient`; `rule`: `orientation.PLANE` or `orientation.PLACED`)."""
        found = self.substituents(old_index, op, parent, part)
        scatterers = self.structure.scatterers()
        chosen = orientation.orient(
            rule, tuple(self.position(parent)), tuple(self.position(old_index, op)),
            [(t[0], tuple(t[1]), scatterers[self.new[t[2]]].scattering_type.upper() == "C") for t in found])
        return Oriented([found[i] for i in chosen.order], chosen.stop, [found[i] for i in chosen.listed or ()])


@dataclass
class Oriented:
    """What orients a group of hydrogen atoms: the substituents of X with the reference first (`substituents`), whether SHELXL stops on the
    group (`stop`), and the substituents in the order of SHELXL's message (`listed`)."""
    substituents: list
    stop: bool
    listed: list


def _operator_numbers(model):
    """SHELXL's numbers `$n` for the operations that generate equivalent atoms, as the table of the bonds numbers them (bond_listing)."""
    from .. import bond_listing
    graph = connectivity.build(model.ins, model.xray_structure)
    operators = bond_listing.Operators(model.ins)
    bond_listing.assign_operators(graph, operators)
    return operators


def _names(model, neighbours, heavy=None):
    """The bonded atoms as SHELXL names them in its messages: the atoms of a negative PART have the letter too (PART -1 is ^a: the
    texts of BAD AFIX and BAD CONNECTIVITY; docs/findings/cif-inputs.md, 2.1) and an equivalent atom has its number (`C2_$1`, the number of
    the table of the bonds; `heavy` is given where an item can be one: those of `HeavyAtoms.neighbours` and `substituents`)."""
    atoms = model.ins.atoms
    operators = None
    out = []
    for t in neighbours:
        a = atoms[t[2]]
        number = None
        if heavy is not None and len(t) > 3 and heavy.is_equivalent(t):
            operators = operators or _operator_numbers(model)
            operators.name(AtomRef(t[2], t[3].as_xyz()))
            number = operators.operations[t[3].as_xyz()]
        out.append(listing.display_name(a.name.upper(), a.element, a.residue_number, abs(a.part), number))
    return " ".join(out) or "NO ATOMS"


# The AFIX mn whose groups were compared with SHELXL where the parent is bonded to atoms that the group does not count because of their
# PART (docs/findings/cif-inputs.md, 2.1 and 2.1.2): m = 1, 2, 3, 4, 8, 9, 13, 14, 16 with n = 3.  A group that refines the X-H distance (n = 4,
# 8) or the torsion angle (n = 7, 8) agrees where it is the only one of its parent that refines such a parameter (SHELXL has one parameter
# fewer for two of them), and a torsion angle (m = 13, 14) where the one bond it counts is the nearest of the parent by NEAREST_BY (with a
# bond of another PART as near or nearer SHELXL's refinement of the angle ends elsewhere); the other AFIX were not tried.
MULTIPART_M = (1, 2, 3, 4, 8, 9, 13, 14, 16)
ROTATING_M = (13, 14)
REFINED_N = (4, 7, 8)
MULTIPART_VERIFIED = frozenset(10 * m + 3 for m in MULTIPART_M)
NEAREST_BY = 0.01       # A
NOT_COMPARED = ("which of the bonds SHELXL counts for that AFIX was not compared (it was for AFIX %s and, as the only group of its parent "
                "that refines the X-H distance or the torsion angle, for AFIX %s)" % (
                    ", ".join(str(mn) for mn in sorted(MULTIPART_VERIFIED)),
                    ", ".join(str(10 * m + 4) for m in MULTIPART_M) + " and " + ", ".join(
                        str(10 * m + n) for m in ROTATING_M for n in (7, 8))))
SHARED = ("two groups of one parent that refine the X-H distance or the torsion angle did not agree with SHELXL where a bond of the "
          "parent is left out because of its PART (where none is, the values agree and only the number of parameters differs)")
NOT_NEAREST = ("the torsion angle that SHELXL refines ends elsewhere than takanawa's where a bond of another PART is as near as the "
               "bond that the group counts, or nearer")


def _keys(neighbours):
    """The bonds of a list of `HeavyAtoms.neighbours` as a set (atom, operation)."""
    return {(t[2], str(t[3])) for t in neighbours}


def _not_compared(heavy, g, peers, counted):
    """Why the group `g` is not one that was compared with SHELXL, where a bond of its parent is left out because of its PART (None: it
    was).  `peers`: the other groups of the parent; `counted`: the bonds that the group counts."""
    if g.m not in MULTIPART_M or g.n not in (3, *REFINED_N) or (g.n in (7, 8) and g.m not in ROTATING_M):
        return NOT_COMPARED
    if g.n == 3:
        return None
    if any(h.n in REFINED_N for h in peers):
        return SHARED
    if g.n in (7, 8):
        kept = _keys(counted)
        left = [t[0] for t in heavy.neighbours(g.pivot) if (t[2], str(t[3])) not in kept]
        if left and counted and min(left) - max(t[0] for t in counted) < NEAREST_BY:
            return NOT_NEAREST
    return None


def _counting(heavy, g, peers):
    """How the bonds of the parent are counted for the group `g` where that is not as in the table of smtbx for the PART of its atoms
    (docs/findings/cif-inputs.md, 2.1 and 2.1.2 to 2.1.4).  Returns (conformer, reason): the conformer that the hydrogen atoms of the group
    take in the table (None: its own PART), and why the group is not verified (None: it is).

    A group in PART n counts PART 0 and n, a group in PART 0 PART 0 and the lowest positive PART (every bond if no PART is positive),
    each with the PARTs that a `BIND m n` of two positive numbers links to it (not through a third PART): `HeavyAtoms.neighbours`.
    **Where that leaves no bond of the parent out (the bonds counted are those that the AFIX takes of all the bonds: the bond that is left
    is too far to count, a metal 2.05 A from an aromatic CH), the PARTs change nothing** and the group is taken as it was, whatever the
    PARTs and BIND of the parent.  Where a bond is left out, smtbx counts the bonds to PART 0 and the conformer of the group, or all of
    them for the conformer 0, so a BIND that makes the group count more is taken only if the PARTs counted are all those of the parent.
    The AFIX not compared (`_not_compared`), atoms of PART n and PART -n of one number, and a BIND with a negative number or atoms of a
    negative PART where it counts, are not verified."""
    part = heavy.group_part(g.atoms)
    own = heavy.neighbours(g.pivot, g.m, part, ())           # the bonds of the PARTs of the group (the BIND left out)
    plain = bonds.allowed_parts(part, [heavy.parts[j] for j in heavy.bonded_atoms(g.pivot)])
    conformer = min(plain - {0}) if plain is not None and not part else None
    if _keys(own) == _keys(heavy.neighbours(g.pivot, g.m)):
        return conformer, None
    parts = heavy.bonded_parts(g.pivot)
    if any(-p in parts for p in parts if p > 0):
        return None, "atoms of PART n and PART -n of one number"
    counted = heavy.neighbours(g.pivot, g.m, part)
    needs_bind = _keys(counted) != _keys(own)                # a BIND makes the group count a bond that its own PARTs do not
    involved = {abs(p) for p in parts} | ({abs(part)} if part else set())
    if any(len({abs(p) for p in pair} & involved) == 2 and (
            min(pair) < 0 or any(heavy.parts[j] < 0 for j in heavy.bonded_atoms(g.pivot)) or (part and part < 0))
           for pair in heavy.pairs):
        return None, "a BIND of PART numbers with a negative number, or atoms of a negative PART, where it counts"
    reason = _not_compared(heavy, g, peers, counted)
    if reason:
        return None, reason
    allowed = heavy.allowed(g.pivot, part)
    if needs_bind and not (allowed is None or parts <= allowed):
        return None, "a BIND adds a PART to those it counts, but not all the PARTs of the parent"
    return (0 if needs_bind else conformer), None


def _conflicts(heavy, groups, found, counting):
    """{id(group): reason} for the groups of a parent that smtbx would count differently from SHELXL.  smtbx's table has the bonds that
    any group of the parent counts (`bonds.prune` takes out the others) and a group sees those to the atoms of PART 0 and of its own
    conformer (every one for the conformer 0); a bond to an atom of PART 0 that one group counts and another does not (=CH2 groups
    in PART 1 and 2 with the nearer bond of PART 0 and of PART 2: one counts C2 and the other C4B) is in the table of both."""
    out = {}
    for g in groups:
        if counting[id(g)][1]:
            continue
        peers = [h for h in groups if h is not g and h.pivot == g.pivot and not counting[id(h)][1]]
        conformer = counting[id(g)][0]
        if conformer is None:
            conformer = abs(heavy.parts[g.atoms[0]]) if g.atoms else 0
        seen = {key for h in [g] + peers for key in _keys(found[id(h)])
                if not conformer or abs(heavy.parts[key[0]]) in (0, conformer)}
        if seen != _keys(found[id(g)]):
            other = next((h for h in peers if (_keys(found[id(h)]) - _keys(found[id(g)])) & seen), peers[0] if peers else g)
            out[id(g)] = ("smtbx counts the bonds of PART 0 that any group of a parent counts for all of them, and the group of line %d "
                          "counts a bond that this one does not" % other.line)
    return out


def check_riding_groups(model, heavy=None):
    """The groups of hydrogen atoms (AFIX m = 1, 2, 3, 4, 8, 9, 12, 13, 14, 15, 16) must
    have the atoms they need and a parent with the bonds they need; SHELXL's texts.
    Raises a ShelxMessages (`reading` says whether SHELXL stops before it empties
    name.fcf), and a policy.Refused for a group on a parent that is bonded to atoms of two or more PARTs
    where the bonds that SHELXL counts were not compared (`_counting`).  A group in PART n counts the bonds to the atoms of
    PART 0 and PART n, a group in PART 0 those to the atoms of PART 0 and of the positive PART of the lowest number (HeavyAtoms.neighbours;
    docs/findings/cif-inputs.md, 2.1).  Sets `model.riding_conformers`, for the connectivity table (bonds.indices_for_riding)."""
    groups = [g for g in model.afix_groups
              if (g.kind == "riding_h" or g.placed) and g.pivot is not None]
    # a CH, CH2 or polyhedral BH group whose hydrogen atoms have no coordinates is only
    # possible as a riding group (n = 3, 4): SHELXL calls any other n a bad AFIX group
    # (an OH group written by hand with n = 0, 1, 2 is one too, but not the one HFIX makes:
    # HFIX puts its hydrogen atom in place first, docs/findings/hfix.md §4)
    no_place = [(g, k) for g, k in zip(model.afix_groups, model.ins.afix_groups)
                if g.n not in (3, 4) and k.pivot is not None
                and hfix.has_no_coordinates([model.ins.atoms[i] for i in g.atoms])
                and (g.m in (1, 2, 15) or (g.m == 14 and not any(
                    model.ins.atoms[i].generated for i in g.atoms)))]
    if not groups and not no_place:
        return heavy
    heavy = heavy or HeavyAtoms(model)
    atoms = model.ins.atoms
    if no_place:
        raise ShelxMessages(
            [OpenStars("BAD AFIX%4d  CONNECTIVITY OR PART NUMBERS: %s BONDS TO %s" % (
                g.mn, display_name(atoms[k.pivot]), _names(model, heavy.listed(k.pivot, g.m, heavy.group_part(g.atoms)), heavy)))
             for g, k in no_place] + [TERMINATING])
    # a group in PART n counts the bonds of its parent to the atoms of PART 0 and PART n (HeavyAtoms.neighbours); the atoms
    # that a message names are all the bonds of the parent, whichever their PART (docs/findings/cif-inputs.md, 2.1)
    found = {id(g): heavy.neighbours(g.pivot, g.m, heavy.group_part(g.atoms)) for g in groups}
    counting = {id(g): _counting(heavy, g, [h for h in groups if h is not g and h.pivot == g.pivot]) for g in groups}
    reasons = {id(g): counting[id(g)][1] for g in groups if counting[id(g)][1]}
    reasons.update(_conflicts(heavy, groups, found, counting))
    unverified = [(g, reasons[id(g)]) for g in groups if id(g) in reasons]
    skip = set(reasons)
    model.riding_conformers = {i: counting[id(g)][0] for g in groups for i in g.atoms
                               if counting[id(g)][0] is not None and id(g) not in skip}

    # CH3 and OH groups need exactly one bonded atom; SHELXL says so before it empties
    # name.fcf
    for g in groups:
        nb = found[id(g)]
        name = display_name(atoms[g.pivot])
        if id(g) in skip:
            continue
        if g.m in (3, 8, 12) and len(nb) != 1 and not (g.m == 8 and not nb):
            # an OH group with no bonded atom is a bad AFIX group like the others below
            if not nb:
                raise ShelxMessages(["%s NOT BONDED TO SUITABLE ATOM FOR AFIX" % name],
                                    reading=True)
            # (only the bonds it counts are named, where the text of BAD AFIX names all of them)
            raise ShelxMessages(["BAD CONNECTIVITY OR GEOMETRY FOR AFIX: %s BONDS TO %s" % (name, _names(model, nb, heavy))], reading=True)
        if g.m in (13, 14) and len(nb) != 1:
            raise ShelxMessages(["%s NOT BONDED TO SUITABLE ATOM FOR AFIX" % name],
                                reading=True)
        if g.m in (3, 8) and g.atoms and nb and hfix.has_no_coordinates([atoms[i] for i in g.atoms]):
            # a staggered CH3 needs a substituent of X, of PART 0 or of its own PART (a group in PART 1 whose X has the substituent in
            # PART 2 only has none); SHELXL names the first hydrogen atom.  A CH3 and an OH that takanawa places (a group with
            # coordinates keeps them) stop where the substituent that orients them lies in line with the parent and X, with the atoms
            # of X named after X (`orientation.py`).  Whatever the n of the AFIX (0, 1, 2, 7 and 8 as well as 3 and 4: SHELXL places the
            # group as n = 3 first, docs/findings/cif-inputs.md 2.1.4).  A CH3 with coordinates is checked below, as a =CH2 is
            oriented = heavy.orientation(nb[0][2], nb[0][3], g.pivot, orientation.PLACED, heavy.group_part(g.atoms))
            if not oriented.substituents or heavy.is_equivalent(nb[0]):
                # (X that is a symmetry equivalent of an atom has no substituent that SHELXL takes: docs/findings/cif-inputs.md, 2.1.4)
                raise ShelxMessages(["%s NOT BONDED TO SUITABLE ATOM FOR AFIX" % display_name(atoms[g.atoms[0]])], reading=True)
            if oriented.stop:
                raise ShelxMessages(["BAD CONNECTIVITY OR GEOMETRY FOR AFIX: %s BONDS TO %s" % (name, _names(model, nb + oriented.listed, heavy))],
                                    reading=True)
    lines = []
    for g in groups:
        nb = found[id(g)]
        name = display_name(atoms[g.pivot])
        if id(g) in skip:
            continue
        if len(g.atoms) != hfix.H_PER_GROUP[g.m]:
            lines.append(OpenStars("UNSUITABLE AFIX HYDROGENS FOLLOW %s" % name))
            continue
        need = {1: (3,), 2: (2,), 4: (2,), 8: (1,), 9: (1,), 15: (4, 5), 16: (1,)}.get(g.m)
        wrong = (len(nb) not in need) if need else False
        if g.m in (3, 9) and not wrong and nb and not (g.m == 3 and (g.n in (7, 8) or hfix.has_no_coordinates([atoms[i] for i in g.atoms]))):
            # the plane of =CH2 (and the staggering of a CH3 with coordinates) is that of the atom X bonded to it and a substituent of X that
            # is not in line with the parent and X.  (A CH3 of n = 7 or 8 with coordinates keeps its torsion angle, as AFIX 137 and 138 do)
            wrong = (not heavy.orientation(nb[0][2], nb[0][3], g.pivot, orientation.PLANE, heavy.group_part(g.atoms)).substituents
                     or heavy.is_equivalent(nb[0]))
        if wrong:
            lines.append(OpenStars("BAD AFIX%4d  CONNECTIVITY OR PART NUMBERS: %s BONDS TO %s"
                                   % (g.mn, name, _names(model, heavy.listed(g.pivot, g.m, heavy.group_part(g.atoms)), heavy))))
    if lines:
        raise ShelxMessages(lines + [TERMINATING])
    # SHELXL itself fails (a crash, no listing, exit code 139) on HFIX 13n and 14n (n = 0, 1, 2, 3, 4, 7, 8: each of the 14 was tried,
    # docs/findings/cif-inputs.md, 2.1.4) where the parent is bonded to a symmetry equivalent of X
    crash = [g for g in groups if id(g) not in skip and g.m in ROTATING_M and found[id(g)] and heavy.is_equivalent(found[id(g)][0])
             and any(atoms[i].generated for i in g.atoms)]
    if crash:
        raise Refused(["takanawa has not verified the riding hydrogen atoms of %s (HFIX %d, line %d): the parent is bonded to a symmetry "
                       "equivalent of X and SHELXL fails on it" % (display_name(atoms[g.pivot]), g.mn, g.line) for g in crash])
    if unverified:
        raise Refused(["takanawa has not verified the riding hydrogen atoms of %s (AFIX %d, line %d%s) on a parent that is bonded to "
                       "atoms of different PARTs (%s): %s" % (display_name(atoms[g.pivot]), g.mn, g.line,
                                                              ", PART %d" % heavy.group_part(g.atoms) if heavy.group_part(g.atoms) else "",
                                                              " ".join(_names(model, heavy.listed(g.pivot, g.m), heavy).split()), reason)
                       for g, reason in unverified])
    return heavy


# The hydrogen bonds that decide the torsion angle of an AFIX m = 8 group (OH, SH) with no
# coordinates.  SHELXL takes the N, O, F, Cl atoms near enough and bent little enough, and puts
# the hydrogen atom at the staggered position (the ones in the plane, if the atom X the OH is
# bonded to has two other bonds) that has the best one.  The numbers are fitted to made-up
# environments with one to four acceptors in random places (about 95 % of 400 cases the same,
# 38 of 40 in each of four environments not used for the fit) and the five OH groups of
# deposited structures (all the same); docs/findings/hfix.md section 7
HBOND_ELEMENTS = ("N", "O", "F", "Cl")
HBOND_REACH = 4.12                 # A, H...A of a straight bond
# the reach of a bent bond is HBOND_REACH - HBOND_SHORTENING * (180 - angle)**HBOND_POWER (degrees)
HBOND_SHORTENING = 0.0076
HBOND_POWER = 1.25
HBOND_MIN_ANGLE = 102.0            # degrees
HBOND_BENDING = 1.6                # A per radian**1.5: the cost of a bent bond (ranks the candidates)


def hydroxyl_torsion_site(model, heavy, constraint, length):
    """The site (Cartesian) SHELXL gives the hydrogen atom of an AFIX m = 8 group that has no
    coordinates, or None if its atom is not bonded to exactly one atom that has another bond."""
    parent = constraint.pivot
    bonded = heavy.neighbours(parent, 8, heavy.group_part(constraint.constrained_site_indices))
    if len(bonded) != 1:
        return None
    # the torsion angles are measured from the nearest carbon atom bonded to X, if there is one (the nearest atom otherwise): synthetic
    # environments, and the OH groups of 2244034.  For a group in PART n that atom is one of PART 0 and PART n; the number of the
    # substituents (two: the candidates are in the plane of X) counts those of every PART (docs/findings/cif-inputs.md, 2.1.4)
    substituents = heavy.orientation(bonded[0][2], bonded[0][3], parent, orientation.PLACED, heavy.group_part(constraint.constrained_site_indices)).substituents
    if not substituents:
        return None
    scatterers = model.xray_structure.scatterers()
    carbons = [s for s in substituents if scatterers[s[2]].scattering_type == "C"]
    centre, x, z = heavy.position(parent), bonded[0][1], (carbons or substituents)[0][1]
    # the candidates in order, the last of which wins a tie and is the one without hydrogen bonds
    every = heavy.substituents(bonded[0][2], bonded[0][3], parent)
    torsions = (0.0, 180.0) if len(every) == 2 else (60.0, 180.0, -60.0)
    acceptors = [site for index, op, site in heavy.near(parent, 5.5, HBOND_ELEMENTS)
                 if not (index == bonded[0][2] and op == bonded[0][3])]
    best, chosen = None, None
    for degrees in torsions:
        site = hgeom.site_at_torsion(centre, x, z, length, degrees)
        for acceptor in acceptors:
            to_centre, to_acceptor = (centre - site).normalize(), acceptor - site
            distance = to_acceptor.length()
            cosine = to_centre.dot(to_acceptor.normalize())
            angle = math.degrees(math.acos(max(-1.0, min(1.0, cosine))))
            reach = HBOND_REACH - HBOND_SHORTENING * (180.0 - angle) ** HBOND_POWER
            if angle <= HBOND_MIN_ANGLE or distance >= reach:
                continue
            cost = distance + HBOND_BENDING * math.radians(180.0 - angle) ** 1.5
            if best is None or cost <= best + 1e-9:
                best, chosen = cost, site
    return chosen if chosen is not None else hgeom.site_at_torsion(
        centre, x, z, length, torsions[-1])


def _perpendicular(v):
    # the axis along which v is shortest gives the best conditioned cross product
    k = min(range(3), key=lambda i: abs(v[i]))
    unit = [0.0, 0.0, 0.0]
    unit[k] = 1.0
    return v.cross(col(unit)).normalize()


def _place_dummies(model, heavy, constraints):
    """Put the hydrogen atoms that have the coordinates 0 0 0 about 0.4 A from the
    parent, away from its bonded atoms, so that the connectivity does not take them
    for bonded atoms of other atoms and smtbx takes the standard X-H distance."""
    xs = model.xray_structure
    scatterers = xs.scatterers()
    uc = xs.unit_cell()
    for c in constraints:
        k = c.pivot
        centre = col(uc.orthogonalize(scatterers[k].site))
        units = [(t[1] - centre).normalize() for t in heavy.neighbours(k)]
        away = col((0.0, 0.0, 0.0))
        for u in units:
            away = away - u
        if away.length() < 0.3:
            if len(units) >= 2 and units[0].cross(units[1]).length() > 0.1:
                away = units[0].cross(units[1])
            elif units:
                away = _perpendicular(units[0])
            else:
                away = col((1.0, 0.0, 0.0))
        away = away.normalize()
        count = len(c.constrained_site_indices)
        e1 = _perpendicular(away)
        e2 = away.cross(e1)
        for number, i in enumerate(c.constrained_site_indices):
            # on the line away from the bonded atoms, where no other atom is near enough
            # to count as bonded; a little aside so that the atoms are not on one point
            # and the direction of the first one is defined for a rotating group
            phi = 2.0 * math.pi * number / count
            aside = DUMMY_ASIDE * (math.cos(phi) * e1 + math.sin(phi) * e2)
            scatterers[i].site = uc.fractionalize(
                tuple(centre + DUMMY_DISTANCE * away + aside))


def _is_dummy(scatterers, constraint, group):
    """Are the hydrogen atoms of the group to be put by takanawa: all of them at 0 0 0 or, for a
    CH3 group with a torsion angle (AFIX m = 13), the first of them, which gives the torsion
    angle: SHELXL finds that from the difference density when the first atom has no coordinates,
    whatever the others have (docs/findings/hfix.md §3)."""
    at_origin = [scatterers[i].site == (0.0, 0.0, 0.0) for i in group.atoms]
    if group.m == 13:
        return at_origin[0]
    return all(at_origin)


def idealise_riding_hydrogens(model, heavy=None):
    """Put the hydrogen atoms of the riding groups where SHELXL has them before the
    first cycle (spec §6.4): the ones with no coordinates at their ideal places, and
    in every group the atoms in SHELXL's order (hgeom).  A CH3 or OH group with no
    coordinates (AFIX m = 13, 14) is left at the torsion angle smtbx starts from; the
    angle SHELXL finds from the difference density is found later (takanawa.torsion),
    and `model.torsion_groups` lists those groups (TorsionGroup).  Returns the number of groups."""
    xs = model.xray_structure
    scatterers = xs.scatterers()
    constraints = [c for c in model.constraints if isinstance(c, smtbx_hydrogens.hydrogens)]
    model.torsion_groups = []
    if not constraints:
        return 0
    heavy = heavy or HeavyAtoms(model)
    group_of = {tuple(g.atoms): g for g in model.afix_groups
                if g.kind == "riding_h" or g.placed}
    group_before = {id(c): group_of.get(tuple(c.constrained_site_indices)) for c in constraints}      # (the order of the atoms changes below)
    dummies = [c for c in constraints
               if tuple(c.constrained_site_indices) in group_of
               and _is_dummy(scatterers, c, group_of[tuple(c.constrained_site_indices)])]
    _place_dummies(model, heavy, dummies)
    given_h0 = {id(c): col(xs.unit_cell().orthogonalize(scatterers[c.constrained_site_indices[0]].site))
                for c in constraints if c not in dummies}

    trial = xs.deep_copy_scatterers()
    conformers, exclusions = bonds.indices_for_riding(model)
    connectivity = smtbx.utils.connectivity_table(
        trial, conformer_indices=conformers, sym_excl_indices=exclusions, radii=sfac.radii_by_type(model.ins))
    bonds.exclude_negative_symmetry(connectivity, [a.part for a in model.ins.atoms])
    bonds.prune(model.afix_groups, connectivity, [a.part for a in model.ins.atoms], heavy.pairs)
    reparametrisation = smtbx_constraints.reparametrisation(
        trial, model.constraints, connectivity, temperature=model.temperature)
    reparametrisation.linearise()
    reparametrisation.store()
    uc = xs.unit_cell()
    ideal = trial.scatterers()
    for c in constraints:
        indices = list(c.constrained_site_indices)
        group = group_of.get(tuple(indices))
        m = group.m if group is not None else None
        n = group.n if group is not None else None
        positions = [col(uc.orthogonalize(ideal[i].site)) for i in indices]
        order = _canonical_order(model, heavy, c, m, n, positions, given_h0.get(id(c)))
        if order is not None and order != list(range(len(indices))):
            if group is not None and group.placed:
                # no constraint will keep the hydrogen atoms: the j-th atom of the file
                # goes to the position that SHELXL gives its j-th
                moved = [ideal[indices[order[j]]].site for j in range(len(indices))]
                for i, site in zip(indices, moved):
                    ideal[i].site = site
            else:
                # smtbx puts the k-th of its positions on the k-th atom of the constraint
                # (the order is a transposition or a reversal in practice: its own inverse)
                inverse = [order.index(k) for k in range(len(order))]
                c.constrained_site_indices = tuple(indices[j] for j in inverse)
        if c in dummies:
            if m in (13, 14):
                model.torsion_groups.append(TorsionGroup(c, m, n))
    for c in dummies:
        group = group_of.get(tuple(c.constrained_site_indices))
        if group_before[id(c)] is not None and group_before[id(c)].m == 3 and group_before[id(c)].n in (7, 8):
            _turn_from_staggered(model, c, group_before[id(c)])
        if group is not None and group.m == 8:
            # an OH or SH group: the torsion angle is where the best hydrogen bond is
            i = c.constrained_site_indices[0]
            length = (col(uc.orthogonalize(ideal[i].site)) - heavy.position(c.pivot)).length()
            site = hydroxyl_torsion_site(model, heavy, c, length)
            if site is not None:
                ideal[i].site = uc.fractionalize(tuple(site))
        for i in c.constrained_site_indices:
            scatterers[i].site = ideal[i].site
    return len(constraints)


def _turn_from_staggered(model, constraint, group):
    """A CH3 of n = 7 or 8 (AFIX and HFIX 37, 38) with no coordinates is put staggered, as one of n = 3 is, and then turns about the bond to
    its parent, as AFIX 137 and 138 do (SHELXL refines its torsion angle from there: its parameters are one more; the staggered constraint of
    smtbx does not turn, whatever it is told).  Its constraint is replaced by that of AFIX 137 and 138, the first atom of which
    gives the starting angle (docs/findings/cif-inputs.md, 2.1.4)."""
    turning = riding_hydrogen_type(RIDING_H_CONSTRAINTS[13])(
        rotating=True, stretching=group.n == 8, bond_length=constraint.bond_length, pivot=constraint.pivot)
    turning.constrained_site_indices = tuple(constraint.constrained_site_indices)
    for k, existing in enumerate(model.constraints):
        if existing is constraint:
            model.constraints[k] = turning


def _canonical_order(model, heavy, c, m, n, positions, given_h0):
    """The indices into `positions` in SHELXL's order for the group, or None."""
    if len(positions) < 2 or m is None:
        return None
    parent = c.pivot
    nb = heavy.neighbours(parent, m, heavy.group_part(c.constrained_site_indices))
    carbon = heavy.position(parent)
    if m == 2:
        return hgeom.order_ch2(carbon, [(t[0], t[1]) for t in nb], positions)
    if not nb:
        return None
    bonded = nb[0]
    rule = orientation.rule_for(m, given_h0 is None, n)
    subs = heavy.orientation(bonded[2], bonded[3], parent, rule, heavy.group_part(c.constrained_site_indices)).substituents
    reference = subs[0][1] if subs else None
    if m == 9:
        return hgeom.order_terminal_ch2(carbon, bonded[1], reference, positions)
    if m == 3 and n in (7, 8):
        first = None
        if given_h0 is not None:
            first = hgeom.nearest_index(positions, given_h0)
        return hgeom.order_rotating_ch3(carbon, bonded[1], reference, positions, first,
                                        start=180.0)
    if m == 3:
        order = hgeom.order_staggered_ch3(carbon, bonded[1], reference, positions)
        if n in (0, 1, 2) and order is not None:
            # the group put in place with n = 0, 1, 2: H2 and H3 have changed places
            order = [order[0], order[2], order[1]]
        return order
    if m == 13:
        first = None
        if given_h0 is not None:
            first = hgeom.nearest_index(positions, given_h0)
        return hgeom.order_rotating_ch3(carbon, bonded[1], reference, positions, first)
    return None
