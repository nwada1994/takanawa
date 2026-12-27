"""Directed heavy-atom connectivity, with fractional symmetry on every edge.

Indices and operations use restraint AtomRef conventions. A CONN coordination
limit can leave a one-way edge; do not symmetrise the neighbour lists. Default
radii are Cordero et al. (2008), through cctbx, not an extracted SHELXL table.
"""
from __future__ import annotations

from dataclasses import dataclass, replace
from itertools import product
import re

from cctbx import sgtbx
from cctbx.eltbx import covalent_radii

from .. import listing
from . import insfile, lexer, restraints, sfac
from .pairs import operations
from .restraints import AtomRef, IDENTITY

COMMANDS = frozenset(('CONN', 'BIND', 'FREE'))
SAME_SITE = 1e-7        # in angstrom: atoms at a smaller distance are on one site and are not bonded


def relative_operation(a, b):
    return sgtbx.rt_mx(a.operation).inverse().multiply(sgtbx.rt_mx(b.operation))


def pair_key(a, b):
    """Undirected identity of an edge, retaining cell translations."""
    op = relative_operation(a, b)
    return min((a.index, b.index, op.as_xyz()),
               (b.index, a.index, op.inverse().as_xyz()))


@dataclass(frozen=True)
class Control:
    record: lexer.Record
    numbers: tuple[float, ...]
    groups: tuple[tuple[tuple[AtomRef, ...], ...], ...]
    notes: tuple[str, ...] = ()


def _conn_residues(ins, r):
    """The residues among which a CONN looks for a name without a residue number: all, 0 too, without a suffix and
    with `*`; residue n with `_n`; none with `_0`; those of the class with a class."""
    if not r.suffix:
        return sorted({atom.residue_number for atom in ins.atoms})
    if r.suffix.isdigit() and int(r.suffix) == 0:
        return []
    return insfile.residues_of(ins, r)


def _conn_names(ins, resolver, r, tokens):
    """(the atoms that a CONN sets, the warnings about them), as SHELXL reads the names of the line
    (docs/findings/restraint-names.md).  It does not go through the residues one after the other, as the restraints
    do: a name is its first atom in the file among the residues of the line (`_conn_residues`; `$El` every atom of the
    element in them), whatever residue the line stands in, and a written residue number is used.  No name finds an H or
    D atom; LAST is the last atom of the file.  `A > B` is every atom other than H and D from A to B in the file.  A
    further name, with a `>` before it or without, takes the range on from the atom that it has reached, and adds
    nothing if it stands before that atom."""
    residues = _conn_residues(ins, r)
    here = ins.residue_at.get(id(r), 0)
    chosen, missing = [], []
    firsts, carried, behind = [], [], []        # what the writer of the line may not mean
    last, ranged = None, False                  # the atom of the name before, or the one that a range has reached

    def heavy(k):
        return not insfile._is_hydrogen(ins.atoms[k])

    def unmatched():
        return ['Warning: CONN atom selector %s has no match%s (line %d)'
                % (token, ', as CONN takes no H or D atom' if hydrogen else '', r.first_line)
                for token, hydrogen in missing]

    for i, token in enumerate(tokens):
        if token == '<':
            raise insfile.ShelxError(r, '< NOT ALLOWED HERE')
        if token == '>':
            if last is None:
                error = insfile.ShelxError(r, 'BADLY PLACED > ON CONN INSTRUCTION')
                error.messages[:0] = unmatched()    # (as SHELXL names the unknown atom before it stops)
                raise error
            if i+1 == len(tokens):
                raise insfile.ShelxError(r, 'MISPLACED < OR >')
            ranged = True
            continue
        selector = restraints.parse_selector(token, r)
        element = selector.name.startswith('$')
        if element and (ranged or last is not None and tokens[i+1:i+2] == ('>',)):
            raise insfile.ShelxError(r, 'BADLY PLACED %s ON CONN INSTRUCTION' % token)
        if selector.residue == 0 or isinstance(selector.residue, str):
            found = []                          # SHELXL finds no atom by _0, _+ or _- on a CONN
        elif selector.name == 'LAST' and selector.residue is None:
            found = [atom.index for atom in ins.atoms[-1:]]
        else:
            numbers = residues if selector.residue is None else (selector.residue,)
            found = sorted({atom.index for number in numbers for atom in resolver._found(selector, number)})
        hydrogen = False                        # the name is that of H or D atoms only
        if not element and selector.name != 'LAST' and found:
            found = [k for k in found if heavy(k)]
            hydrogen = not found
        if not found:
            missing.append((token, hydrogen))
            continue
        if element:
            chosen.extend(found)
            continue
        k = found[0]
        if (selector.residue is None and len({ins.atoms[j].residue_number for j in found}) > 1
                and (r.suffix or ins.atoms[k].residue_number != here)):
            firsts.append(k)
        if not ranged:
            if heavy(k):                        # (LAST can be a hydrogen atom)
                chosen.append(k)
        elif k > last:
            between = [j for j in range(last+1, k) if heavy(j)]
            chosen.extend(between + [k] * heavy(k))
            if between and tokens[i-1] != '>':
                carried.append(k)
        else:
            if k < last:
                behind.append(k)
            continue
        last = k

    def names(indices):
        texts = list(dict.fromkeys(listing.display_name(
            ins.atoms[k].name.upper(), ins.atoms[k].element, ins.atoms[k].residue_number) for k in indices))
        return ', '.join(texts[:5]) + (', ... (%d in all)' % len(texts) if len(texts) > 5 else '')

    said = []
    if firsts:
        said.append('without a residue number a name is only its first atom in the file (%s), %s, as by SHELXL'
                    % (names(firsts), 'not one in each residue' if r.suffix
                       else 'whatever the residue in which the line stands'))
    if carried:
        said.append('a range goes on to %s, which has no > before it, and takes the atoms between, as by SHELXL'
                    % names(carried))
    if behind:
        said.append('%s stands before the atom that the range has reached and is not taken, as by SHELXL' % names(behind))
    notes = unmatched()
    if said:
        notes.append('Warning: CONN%s: %s (line %d)'
                     % ('_' + r.suffix if r.suffix else '', '; '.join(said), r.first_line))
    return tuple(AtomRef(k, part=ins.atoms[k].part) for k in chosen), tuple(notes)


def read_controls(ins):
    """Read controls independently of restraint instructions, before HKLF only.

    CONN reads its names by rules of its own (`_conn_names`), not as the geometric restraints do.
    BIND/FREE names are resolved with the step 13-1 multimap. Unobserved syntax
    is refused.
    """
    # Use the same forward-reference and duplicate-definition validation as
    # restraint resolution, even when the input contains no restraints.
    restraints.read_instructions(ins)
    definitions = []
    for r in ins.records:
        if r.kind == lexer.INSTRUCTION and r.keyword == 'HKLF':
            break
        if r.keyword == 'EQIV' and id(r) in ins.residue_at:
            definitions.append((int(r.words[0][1:]), ''.join(r.words[1:]).lower()))
    operations = tuple(definitions)
    resolver, controls = restraints.Resolver(ins), []
    for position, r in enumerate(ins.records):
        if r.kind == lexer.INSTRUCTION and r.keyword == 'HKLF':
            break
        if r.keyword not in COMMANDS or id(r) not in ins.residue_at:
            continue
        numbers = tuple(insfile._float(r, w) for w in r.words if insfile.is_number(w))
        tokens = tuple(t for w in r.words if not insfile.is_number(w)
                       for t in re.split(r'([<>])', w) if t)
        if r.keyword == 'BIND' and not tokens:
            if len(numbers) != 2 or any(n != int(n) for n in numbers):
                raise insfile.ShelxError(r, 'BIND requires two PART numbers or two atoms')
            controls.append(Control(r, numbers, ()))
            continue
        if r.keyword == 'CONN':
            if not 1 <= len(numbers) <= 2:
                raise insfile.ShelxError(r, 'WRONG NUMBER OF NUMERICAL PARAMETERS')
            if numbers[0] < 0 or numbers[0] != int(numbers[0]):
                raise insfile.ShelxError(r, 'Unverified CONN coordination limit')
            if not tokens:
                raise insfile.ShelxError(r, 'WRONG NUMBER OF ATOM NAMES')
            if len(numbers) == 2 and numbers[1] < 0:
                raise insfile.ShelxError(r, 'Unverified negative CONN radius')
            if any(restraints.parse_selector(t, r).symmetry is not None
                   for t in tokens if t != '>'):
                raise insfile.ShelxError(r, 'Symmetry references in CONN are not supported')
        elif numbers or len(tokens) != 2:
            raise insfile.ShelxError(r, 'WRONG NUMBER OF ATOM NAMES')
        if r.keyword != 'CONN' and sum(
                restraints.parse_selector(t, r).symmetry is not None for t in tokens) > 1:
            raise insfile.ShelxError(r, 'Two symmetry references in connectivity control')
        if r.keyword == 'CONN':
            refs, notes = _conn_names(ins, resolver, r, tokens)
            controls.append(Control(r, numbers, ((refs,),), notes))
            continue
        instruction = restraints.RestraintInstruction(r, position, 0, ins.residue_at[id(r)],
            (), tokens, restraints.Defaults(), operations)
        resolved = resolver.resolve(instruction)
        controls.append(Control(r, numbers, tuple(item.selections for item in resolved)))
    return tuple(controls)


class Connectivity:
    """Neighbour lists in the central atom's input frame (H/D excluded).

    ``neighbours(i)`` returns AtomRefs. ``pairs(order)`` returns unique 1,2,
    1,3 or 1,4 endpoint pairs, excluding shorter paths. ``terminal(i)`` uses
    the outgoing heavy-atom degree, including symmetry mates. Optional selected
    indices restrict every node in a path, including intermediate atoms.
    ``identity_only`` restricts every edge to the supplied asymmetric-unit
    sites, as DELU/RIGU do; it does not merely test the composed endpoint op.
    ``for_adp`` removes CONN-zero nodes and the signed-PART edges that the
    printed table admits through BIND but DELU/RIGU do not use.
    """
    def __init__(self, ins, structure, *, controls=None):
        self.ins, self.structure = ins, structure
        if structure.scatterers().size() != len(ins.atoms):
            raise ValueError('Connectivity atom indices must match the structure')
        self.sites = structure.sites_frac()
        symmetry = structure.site_symmetry_table()
        self._site_ops = [tuple(symmetry.get(i).matrices()) for i in range(len(ins.atoms))]
        self._nodes = {}
        self.controls = read_controls(ins) if controls is None else controls
        # the radius of a long SFAC line is the line's own, else cctbx's for the element
        self.radii = [sfac.radius(ins, a.sfac - 1) or covalent_radii.table(a.element).radius() for a in ins.atoms]
        self.bmax = [12] * len(ins.atoms)
        self.notes = [note for control in self.controls for note in control.notes]
        links = set()
        for control in self.controls:
            if control.record.keyword == 'CONN':
                for groups in control.groups:
                    for ref in (a for group in groups for a in group):
                        self.bmax[ref.index] = int(control.numbers[0])
                        if len(control.numbers) == 2 and control.numbers[1] != 0:
                            self.radii[ref.index] = control.numbers[1]
            elif control.record.keyword == 'BIND' and not control.groups:
                links.add(frozenset(int(n) for n in control.numbers))
        self.part_links = frozenset(links)
        cutoff = 2*max(self.radii, default=0)+.5
        table = structure.pair_asu_table(distance_cutoff=cutoff).extract_pair_sym_table(
            skip_j_seq_less_than_i_seq=False, all_interactions_from_inside_asu=True)
        self._neighbours = [dict() for _ in ins.atoms]
        for i, row in enumerate(table):
            for j, ops in row.items():
                for op in operations(ops):
                    # two atoms on one site (EXYZ or not, any PART) are not bonded: SHELXL's table and
                    # its ISOR end rule do not count the partner (docs/findings/differential-stage34-fixes.md)
                    if (self.bmax[i] and self.bmax[j] and self._allowed(i, j, op)
                            and not (i == j and op.is_unit_mx())
                            and SAME_SITE < self.distance(i, AtomRef(j, op.as_xyz()))
                            < self.radii[i]+self.radii[j]+.5):
                        self._put(i, j, op)
        # BIND/FREE edit in source order, then CONN 0 and directional pruning.
        for control in self.controls:
            kw = control.record.keyword
            if kw not in ('BIND', 'FREE') or not control.groups:
                continue
            for groups in control.groups:
                if len(groups) != 2:
                    raise insfile.ShelxError(control.record, 'WRONG NUMBER OF ATOM NAMES')
                for a, b in product(*groups):
                    op = relative_operation(a, b)
                    directions = ((a.index, b.index, op), (b.index, a.index, op.inverse()))
                    # An explicit equivalent edits only the ordinary atom's row;
                    # it does not regenerate the symmetry-related reverse row.
                    if a.symmetry is not None:
                        directions = directions[1:]
                    elif b.symmetry is not None:
                        directions = directions[:1]
                    for i, j, operation in directions:
                        key = (j, operation.as_xyz())
                        if kw == 'FREE':
                            self._neighbours[i].pop(key, None)
                        elif self._allowed(i, j, operation):
                            self._put(i, j, operation)
        for i, row in enumerate(self._neighbours):
            # Explicit BIND can leave an incoming printed edge to CONN 0.
            # Its row stays empty; ADP generation and terminal counting exclude
            # that target separately, matching the observed effective table.
            allowed = list(row.values())
            allowed.sort(key=lambda ref: (self.distance(i, ref), ref.index, ref.operation))
            self._neighbours[i] = {(ref.index, ref.operation): ref for ref in allowed[:self.bmax[i]]}

    def _allowed(self, i, j, op):
        a, b = self.ins.atoms[i], self.ins.atoms[j]
        if insfile._is_hydrogen(a) or insfile._is_hydrogen(b):
            return False
        if not op.is_unit_mx() and (a.part < 0 or b.part < 0):
            return False
        if not a.part or not b.part:
            return True
        return abs(a.part) == abs(b.part) or frozenset((abs(a.part), abs(b.part))) in self.part_links

    def _put(self, i, j, operation):
        ref = AtomRef(j, operation.as_xyz(), self.ins.atoms[j].part)
        self._neighbours[i][(j, ref.operation)] = ref

    def distance(self, i, ref):
        return self.structure.unit_cell().distance(self.sites[i], sgtbx.rt_mx(ref.operation)*self.sites[ref.index])

    def _node(self, ref):
        """Same physical site modulo its exact stabilizer, without wrapping cells."""
        key = (ref.index, ref.operation)
        if key not in self._nodes:
            op = sgtbx.rt_mx(ref.operation)
            choices = [op.multiply(s) for s in self._site_ops[ref.index]]
            canonical = min(choices, key=lambda s: (not s.is_unit_mx(), s.as_xyz()))
            self._nodes[key] = (ref.index, canonical.as_xyz())
        return self._nodes[key]

    def neighbours(self, i):
        return tuple(self._neighbours[i].values())

    def _degree(self, i):
        return sum(self.bmax[ref.index] != 0 for ref in self.neighbours(i))

    def terminal(self, i):
        """Exactly one bond, for SIMU, DELU and RIGU."""
        return not insfile._is_hydrogen(self.ins.atoms[i]) and self._degree(i) == 1

    def isor_end(self, i):
        """Zero or one bond, for the ISOR second sigma (isolated atoms included).

        Not terminal(): SHELXL uses the second sigma for an isolated atom with ISOR
        (`CONN 0 C2` with `ISOR .1 .2 C2` gives rms sigma .2000), while SIMU's
        terminal rule stays exactly one bond.
        """
        return not insfile._is_hydrogen(self.ins.atoms[i]) and self._degree(i) <= 1

    def pairs(self, order=1, *, selected=None, identity_only=False, for_adp=False,
              include_shorter=False, any_parts=False):
        if order not in (1, 2, 3):
            raise ValueError('Connectivity order must be 1, 2, or 3')
        selected = set(range(len(self.ins.atoms))) if selected is None else set(selected)
        if for_adp:
            selected = {i for i in selected if self.bmax[i] != 0}
        shorter, result = set(), {}
        for depth in range(1, order+1):
            at_depth = {}
            for i in sorted(selected):
                origin = AtomRef(i, part=self.ins.atoms[i].part)
                paths = [(origin, (self._node(origin),))]
                for _ in range(depth):
                    following = []
                    for parent, visited in paths:
                        for ref in self.neighbours(parent.index):
                            if ref.index not in selected:
                                continue
                            if identity_only and ref.operation != IDENTITY:
                                continue
                            if for_adp and not self._adp_parts(parent.index, ref.index):
                                continue
                            op = sgtbx.rt_mx(parent.operation).multiply(sgtbx.rt_mx(ref.operation))
                            endpoint = replace(ref, operation=op.as_xyz())
                            node = self._node(endpoint)
                            if node not in visited:
                                following.append((endpoint, visited+(node,)))
                    paths = following
                for endpoint, _ in paths:
                    if not any_parts and not self._allowed(i, endpoint.index, sgtbx.rt_mx(endpoint.operation)):
                        continue
                    if for_adp and not self._adp_parts(i, endpoint.index):
                        continue
                    key = pair_key(origin, endpoint)
                    if include_shorter or key not in shorter:
                        at_depth[key] = (AtomRef(key[0], part=self.ins.atoms[key[0]].part),
                                         AtomRef(key[1], key[2], self.ins.atoms[key[1]].part))
            if depth == order:
                result = at_depth
            shorter.update(at_depth)
        return tuple(result[key] for key in sorted(result))

    def _adp_parts(self, i, j):
        a, b = self.ins.atoms[i].part, self.ins.atoms[j].part
        # Positive BIND numbers extend printed connectivity even for negative
        # input PARTs, but DELU/RIGU do not use those mixed signed-PART edges.
        return not (a and b and a != b and (a < 0 or b < 0))


def build(ins, structure):
    """Build after atom/EQIV resolution, using current fractional coordinates."""
    return Connectivity(ins, structure)
