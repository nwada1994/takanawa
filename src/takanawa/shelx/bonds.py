"""Which bonds of an atom count when SHELXL places hydrogen atoms on it
(docs/findings/hfix.md §3).

The connectivity table has every pair of non-hydrogen atoms closer than r1 + r2 + 0.5 A.
SHELXL looks at the bonds of the parent atom of a hydrogen group differently for each group:

- a CH (m = 1) needs three bonds, a CH2 (m = 2) and an aromatic CH or NH (m = 4) two, an
  acetylenic CH (m = 16) one.  It takes the nearest ones, and a further bond of the parent
  makes the group a bad one only if it is less than 0.3 A longer than the last bond needed.
  A cyclopentadienyl carbon bonded to iron has the ring bonds of 1.4 A and the iron at
  2.05 A, and AFIX 43 is fine.
- a =CH2 (m = 9) goes with the atom X it is bonded to that has a substituent; other bonds of
  the parent do not matter.
- a CH3 or OH (m = 3, 8, 12, 13, 14) must have exactly one bond: every further bond is an
  error, however long.

smtbx counts every bond in its table, hydrogen atoms of other groups included (an H···C
contact below 1.57 A is a bond for it), and raises an error when the number is wrong.
`prune` takes out of the table what SHELXL does not count.

A group of hydrogen atoms in PART n (n not 0) counts, of the bonds of its parent, those to the
atoms of PART 0 and of PART n only, so a parent in PART 0 that bonds to the atoms of two PARTs has
the bonds that each of its groups needs (docs/findings/cif-inputs.md, 2.1).  A group in PART 0 on a
parent that bonds to the atoms of two or more PARTs counts those of PART 0 and of the PART of the
lowest number (`allowed_parts`).  smtbx does the same with the PARTs of the conformers of its table
(a group counts the bonds to the atoms of conformer 0 and of its own), so `prune` leaves the bonds to
the atoms of another PART alone where the group leaves a bond of its parent out (a bond is no one's but its two atoms' and `remove_bond` takes
it from both; where no bond is left out, the bonds that no group counts go whatever the PART) and `indices_for_riding` gives the hydrogen
atoms of a group in PART 0 the conformer of the lowest PART.
"""

from __future__ import annotations

import smtbx.utils

from . import insfile, lexer
from .connectivity import SAME_SITE
from .pairs import operations

# bonds to the parent that SHELXL needs, by AFIX m, where further bonds that are long enough
# are ignored
NEEDED = {1: 3, 2: 2, 4: 2, 16: 1}
# a bond further than the last one needed by this much is not counted
EXTRA = 0.30
# groups for which only the bond to X counts (X: a neighbour with a substituent)
TERMINAL_PLANAR = 9
# m = 15, the BH group of a polyhedron, takes four or five bonds and is left as it is
HANDLED = frozenset(NEEDED) | {TERMINAL_PLANAR}


def counted(bonds, m, others=None):
    """The bonds SHELXL counts for a group with AFIX m on the parent.  `bonds`: a list of
    tuples whose first item is the distance; `others(bond)`: the number of non-hydrogen atoms
    other than the parent that the bonded atom is bonded to (needed for m = 9).  Sorted by
    distance."""
    bonds = sorted(bonds, key=lambda b: b[0])
    if m == TERMINAL_PLANAR and others is not None:
        with_substituent = [b for b in bonds if others(b) > 0]
        return with_substituent[:1] or bonds
    needed = NEEDED.get(m)
    if needed is None or len(bonds) <= needed:
        return bonds
    limit = bonds[needed - 1][0] + EXTRA
    return bonds[:needed] + [b for b in bonds[needed:] if b[0] < limit]


def bind_pairs(ins):
    """The `BIND m n` of two PART numbers before HKLF, as frozensets of the two numbers as read (signs included, so `BIND -1 1` is
    one; a BIND of two atoms is not one)."""
    pairs = []
    for r in ins.records:
        if r.kind == lexer.INSTRUCTION and r.keyword == "HKLF":
            break
        if r.kind == lexer.INSTRUCTION and r.keyword == "BIND" and len(r.words) == 2 and all(insfile.is_number(w) for w in r.words):
            m, n = (int(float(w)) for w in r.words)
            if m and n and m != n:
                pairs.append(frozenset((m, n)))
    return pairs


def allowed_parts(part, bonded_parts, links=()):
    """The PARTs (signed numbers, as read) of the bonds of a parent that a group of hydrogen atoms in PART `part` (as read) counts: PART 0
    and its own PART, with its sign (a group in PART 1 does not count a bond to an atom of PART -1: docs/findings/cif-inputs.md, 2.1).  For a group in PART 0 on a parent whose bonds are
    to atoms of two or more PARTs (`bonded_parts`, the PART of each bonded atom, as read): PART 0 and the PART of the lowest number among the positive ones
    (docs/findings/cif-inputs.md, 2.1, rule 3); the atoms of a negative PART are not counted, unless no PART is positive (shelxl then
    counts every bond).  Each `BIND m n` in `links` (`bind_pairs`) adds the other PART of a pair to that PART, the numbers with their
    signs (`BIND -1 2` links PART -1 and PART 2, `BIND 1 2` does not link PART -1), and not to the PARTs it added: the link is not
    transitive (3).  None: every bond (also for `part` None)."""
    if part is None:
        return None
    if part:
        base = {0, part}
    else:
        nonzero = set(bonded_parts) - {0}
        positive = {p for p in nonzero if p > 0}
        if len(nonzero) < 2 or not positive:
            return None
        base = {0, min(positive)}
    return base | {q for pair in links for p in base if p and p in pair for q in pair}


def substituent_parts(part, pairs=()):
    """The PARTs (signed numbers, as read) of the substituents of the atom X that a group of hydrogen atoms in PART `part` (as read: PART 1
    and PART -1 are two PARTs here) takes its orientation from (the substituent of X that a CH3 is staggered on, that the plane of a =CH2
    is that of): PART 0, its own PART and the PARTs that a `BIND` of the `pairs` (signed, as read) links to it, each with the signs it
    is written with (`BIND 1 2` does not link PART -1 and PART -2, `BIND -1 2` links PART -1 and PART 2).  None: every PART, for a group in
    PART 0 (docs/findings/cif-inputs.md, 2.1.4)."""
    if not part:
        return None
    return {0, part} | {q for pair in pairs if part in pair for q in pair}


def indices_for_riding(model):
    """Use signed source PARTs to build a riding table without losing same-part bonds.  The hydrogen atoms of a group in PART 0 on a
    parent that bonds to two or more PARTs take the conformer of the lowest of them, which is what makes smtbx count the bonds of PART 0
    and of that PART only, and those of a group that a `BIND m n` makes count every bond of its parent the conformer 0
    (`model.riding_conformers`, from hydrogens.check_riding_groups)."""
    from cctbx.array_family import flex
    if model.ins is None or not any(a.part < 0 for a in model.ins.atoms):
        conformers, exclusions = model.conformer_indices, model.sym_excl_indices
    else:
        conformers, exclusions = flex.size_t(abs(a.part) for a in model.ins.atoms), flex.size_t(len(model.ins.atoms), 0)
    given = getattr(model, "riding_conformers", None)
    if given:
        conformers = conformers.deep_copy()
        for i, part in given.items():
            conformers[i] = part
    return conformers, exclusions


def add_bound(connectivity, parts, pairs):
    """Add to `connectivity`, a table with conformers (atoms of two conformers do not bond in it), the bonds that a `BIND m n` of two
    positive PART numbers makes between atoms of PART m or -m and atoms of PART n or -n.  A BIND with a negative number makes no
    bond (docs/findings/cif-inputs.md, 2.1.7); which of the bonds a group of hydrogen atoms then counts is for `allowed_parts`,
    with the signs as written.  No bond is added to a hydrogen atom, nor between two atoms on one site (`connectivity.SAME_SITE`):
    SHELXL's table has neither (docs/findings/cif-inputs.md, 2.1.7).  `parts`: the PART of each atom of the table (signed, as read);
    `pairs`: `bind_pairs`.  Call it before `exclude_negative_symmetry`."""
    links = {pair for pair in pairs if min(pair) > 0}
    present = {abs(p) for p in parts}
    if not any(pair <= present for pair in links):
        return
    structure = connectivity.structure
    scatterers, uc = structure.scatterers(), structure.unit_cell()
    hydrogen = [sc.scattering_type in ("H", "D") for sc in scatterers]
    free = smtbx.utils.connectivity_table(structure, radii=connectivity.radii)
    table = free.pair_asu_table.extract_pair_sym_table(skip_j_seq_less_than_i_seq=True, all_interactions_from_inside_asu=True)
    for i, row in enumerate(table):
        for j, ops in row.items():
            if hydrogen[i] or hydrogen[j] or frozenset((abs(parts[i]), abs(parts[j]))) not in links:
                continue
            for op in operations(ops):
                if uc.distance(scatterers[i].site, op * scatterers[j].site) > SAME_SITE:
                    connectivity.add_bond(i, j, op)


def exclude_negative_symmetry(connectivity, parts):
    """Remove symmetry-related contacts involving a negative PART."""
    if not any(p < 0 for p in parts):
        return
    table = connectivity.pair_asu_table.extract_pair_sym_table(
        skip_j_seq_less_than_i_seq=True, all_interactions_from_inside_asu=True)
    remove = []
    for i, row in enumerate(table):
        for j, ops in row.items():
            if parts[i] < 0 or parts[j] < 0:
                remove.extend((i, j, op) for op in operations(ops) if not op.is_unit_mx())
    for i, j, op in remove:
        connectivity.remove_bond(i, j, op)


def prune(afix_groups, connectivity, parts=None, pairs=()):
    """Remove from an smtbx connectivity table the bonds of the parent atoms of riding
    hydrogen groups that SHELXL does not count: those to hydrogen atoms outside the group,
    and the further bonds (`counted`).  `afix_groups`: the model's AfixGroup list.  `parts`:
    the PART of each atom (signed, as read): the bonds that a group in PART n counts are those to
    the atoms of PART 0 and PART n (`allowed_parts`, with the links that the BIND of the `pairs` (`bind_pairs`) make), and a bond is removed only
    if no group of the parent counts it.  A group for which the PARTs leave no bond of its parent out (the bonds that it counts are the
    same with and without them: the others are too far to count) takes the bonds to the PARTs of the same numbers with the other sign into
    account too: a conformer of smtbx would see those atoms.  Returns the number of bonds removed."""
    structure = connectivity.structure
    scatterers = structure.scatterers()
    uc = structure.unit_cell()
    table = connectivity.pair_asu_table.extract_pair_sym_table(
        skip_j_seq_less_than_i_seq=False, all_interactions_from_inside_asu=True)

    def is_hydrogen(j):
        return scatterers[j].scattering_type in ("H", "D")

    def others(i, part):
        allowed = None if parts is None else substituent_parts(part, pairs)

        def count(bond):
            _, j, op = bond
            n = 0
            for k, ops_k in table[j].items():
                if is_hydrogen(k) or (allowed is not None and parts[k] not in allowed):
                    continue
                for op_k in operations(ops_k):
                    if k == i and op.multiply(op_k).is_unit_mx():
                        continue
                    n += 1
            return n
        return count

    removed = 0
    kept, dropped = {}, {}      # parent -> the bonds that a group counts / that a group does not
    for g in afix_groups:
        if (g.kind != "riding_h" and not g.placed) or g.pivot is None:
            continue
        i = g.pivot
        part = group_part(parts, g.atoms)
        allowed = None if parts is None else allowed_parts(
            part, [parts[j] for j in table[i] if j not in g.atoms and not is_hydrogen(j)], pairs)
        every, bonds, hydrogens = [], [], []
        for j, ops in table[i].items():
            if j in g.atoms:
                continue
            for op in operations(ops):
                if is_hydrogen(j):
                    hydrogens.append((j, op))
                    continue
                bond = (uc.distance(scatterers[i].site, op * scatterers[j].site), j, op)
                every.append(bond)
                if allowed is None or parts[j] in allowed:
                    bonds.append(bond)
        for j, op in hydrogens:
            connectivity.remove_bond(i, j, op)
            removed += 1
        if g.m not in HANDLED:
            continue
        keep = {(j, str(op)) for _, j, op in counted(bonds, g.m, others(i, part))}
        if keep == {(j, str(op)) for _, j, op in counted(every, g.m, others(i, part))}:
            # (smtbx's conformers have no sign: the atoms of PART -1 are seen where those of PART 1 are.  The bonds to the other PARTs
            # stay: a group on the atom at their other end may count them)
            bonds = [b for b in every if allowed is None or parts[b[1]] in allowed or -parts[b[1]] in allowed]
        kept.setdefault(i, set()).update(keep)
        dropped.setdefault(i, {}).update({(j, str(op)): (j, op) for _, j, op in bonds
                                          if (j, str(op)) not in keep})
    for i, candidates in dropped.items():
        for key, (j, op) in candidates.items():
            if key not in kept[i]:
                connectivity.remove_bond(i, j, op)
                removed += 1
    return removed


def group_part(parts, atoms):
    """The PART (as read: PART -1 is not PART 1 where the substituents of X are taken) of the hydrogen atoms of a group, 0 if `parts` is
    None or the group has no atom."""
    return parts[atoms[0]] if parts is not None and atoms else 0
