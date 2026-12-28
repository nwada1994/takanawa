"""`BLOC n1 n2 atomnames`: the atoms whose parameters are refined in each cycle (the public manual, BLOC; the
rules that the manual does not give are SHELXL 2025/1's on made-up inputs, docs/findings/bloc.md).

A positive number names the x, y and z of the atoms (with the rotations, translations and torsion angles of their
groups), a negative one their sof and U.  The instruction has at most two numbers, which may stand anywhere among
the names, and each is rounded to an integer; 0 and no number do nothing.  Without names it takes every atom (of
the residues of its suffix).  With M the largest |n|, cycle c refines the block k = (c - 1) mod M + 1, the union of
the instructions that name +k (positions) or -k (sof and U); a cycle that no instruction names refines no atom.
The scale factor, the free variables, BASF, EXTI and SWAT are refined in every cycle."""

from __future__ import annotations

import math
from dataclasses import dataclass

from . import insfile


@dataclass(frozen=True)
class Block:
    """The atoms of one block: `positions` those whose x y z (and group parameters) are refined, `adps` those whose
    sof and U are."""
    number: int
    positions: frozenset
    adps: frozenset


@dataclass(frozen=True)
class Bloc:
    """The blocks of the BLOC instructions of an .ins: `period` is the largest |n| (0: no block, every cycle refines
    everything)."""
    period: int
    records: tuple          # (numbers, atom indices, record) of the instructions, in file order

    def number_of(self, cycle):
        """The block that cycle `cycle` (1 for the first) refines."""
        return (cycle - 1) % self.period + 1

    def block(self, cycle):
        k = self.number_of(cycle)
        positions, adps = set(), set()
        for numbers, atoms, _ in self.records:
            if k in numbers:
                positions.update(atoms)
            if -k in numbers:
                adps.update(atoms)
        return Block(k, frozenset(positions), frozenset(adps))


def _nint(value):
    """The nearest integer, halves away from 0 (SHELXL: 1.5 is 2, 2.7 is 3, 1.2 is 1)."""
    return int(math.copysign(math.floor(abs(value) + 0.5), value))


def _number(word):
    return float(word.replace("D", "E").replace("d", "e"))


def _bad(record, suffix=None):
    """SHELXL names the suffix only where it is the suffix that selects no residue."""
    return insfile.ShelxError(record, "Bad BLOC%s instruction" % ("" if suffix is None else "_%s" % suffix.upper()))


def _atoms_of(ins, record):
    """The indices of the atoms that the instruction names (every atom of its residues where it names none)."""
    suffix = record.suffix
    words = [word for word in record.words if not insfile.is_number(word)]
    if suffix is None:
        residue, everything = ins.residue_at.get(id(record), 0), {atom.index for atom in ins.atoms}
    else:
        residues = insfile.residues_of(ins, record) if suffix != "*" else None
        if residues is not None:
            if (suffix.isdigit() and int(suffix) not in {atom.residue_number for atom in ins.atoms
                                                         if atom.residue_number}) or not residues:
                raise _bad(record, suffix)
        everything = {atom.index for atom in ins.atoms if suffix == "*" or atom.residue_number in residues}
        # (SHELXL takes a name without _n in the residue n of the suffix only: with a class or * it finds none)
        residue = int(suffix) if suffix.isdigit() else None
    if not words:
        return frozenset(everything)
    by_name = {}
    for atom in ins.atoms:
        by_name.setdefault((atom.residue_number, atom.name.upper()), []).append(atom.index)

    def named(word):
        if word.upper() == "LAST" and ins.atoms:
            return [ins.atoms[-1].index]
        base, _, number = word.partition("_")
        if number:
            if not number.isdigit() or int(number) == 0:        # (SHELXL takes no C1_0)
                raise _bad(record)
            found = by_name.get((int(number), base.upper()))
        else:
            found = None if residue is None else by_name.get((residue, base.upper()))
        if not found:
            raise _bad(record)
        return found

    found, previous = set(), None
    i = 0
    while i < len(words):
        word = words[i]
        if word == "<":
            raise insfile.ShelxError(record, "< NOT ALLOWED HERE")
        if word == ">":
            if previous is None or i + 1 >= len(words):
                raise _bad(record)
            end = named(words[i + 1])
            start, stop = previous[-1], end[0]
            if stop < start:
                raise insfile.ShelxError(record, "takanawa does not read a BLOC range that runs backwards (line %d)"
                                         % record.first_line)
            # every atom between them in the order of the atom list, hydrogen atoms too
            found.update(range(start, stop + 1))
            previous = None
            i += 2
            continue
        if word.startswith("$") or "_$" in word or "^" in word:
            raise _bad(record)
        previous = named(word)
        found.update(previous)
        i += 1
    return frozenset(found)


def read(ins):
    """The Bloc of the instructions before HKLF, or None where there is none (no BLOC, or no number but 0)."""
    after = {id(record) for record in ins.after_hklf}
    records = []
    for record in ins.by_keyword("BLOC"):
        if id(record) in after:
            continue
        numbers = [_nint(_number(word)) for word in record.words if insfile.is_number(word)]
        if len(numbers) > 2:
            raise insfile.ShelxError(record, "WRONG NUMBER OF NUMERICAL PARAMETERS")
        atoms = _atoms_of(ins, record)
        records.append((tuple(n for n in numbers if n), atoms, record))
    period = max((abs(n) for numbers, _, _ in records for n in numbers), default=0)
    return Bloc(period, tuple(records)) if period else None


def _moves_with(ins, group):
    """The atom that a riding or rotating group rides on: the atom before its AFIX, past the hydrogen atoms of the
    groups before it (the manual, AFIX n = 3)."""
    riding = {i for g in ins.afix_groups if g.n in (3, 4, 7, 8) for i in g.atoms}
    pivot = group.pivot
    while pivot is not None and pivot in riding:
        pivot -= 1
    return pivot


def cycle_error(ins, block, rigid_groups, riding_groups):
    """The message SHELXL stops with at the first cycle of `block`, or None.  `riding_groups` and `rigid_groups` are
    the tuples of atom indices of the AFIX groups (the first atom leads each)."""
    for group in riding_groups:
        if group[0] not in block.positions:
            for i in group[1:]:
                if i in block.positions:
                    return "%s CANNOT RIDE" % insfile.display_name(ins.atoms[i])
    for group in rigid_groups:
        if group[0] not in block.positions:
            for i in group[1:]:
                if i in block.positions:
                    return "NO PIVOT ATOM FOR RIGID GROUP CONTAINING %s" % insfile.display_name(ins.atoms[i])
    return None


def fixed_coordinates(ins):
    """The atoms whose x y z no block refines: fixed by AFIX 1, or with no coordinate that is free (10 + p)."""
    fixed = {i for group in ins.afix_groups if group.n == 1 for i in group.atoms}
    return fixed | {atom.index for atom in ins.atoms if not any(c.kind == "free" for c in atom.site)}


def _left_behind(ins, block):
    """The groups whose atoms a block leaves where they were while it moves what they hang on: (kind, atom names).

    "unnamed": the block refines the x y z of an atom that a riding or rotating group rides on, and not those of a
    hydrogen atom of the group, which is not placed anew from its neighbours alone (m = 0: not at all; n = 4 or 8:
    with a distance taken from its coordinates) (names: the atom, the H).  "rigid": it names some atoms of a rigid
    group only (names: the first atom of the group, one that it leaves out).  SHELXL does the same
    (docs/findings/bloc.md); with other AFIX the hydrogen atoms are placed anew at the end."""
    fixed = fixed_coordinates(ins)
    owner = {i: group[0] for group in ins.shared_sites for i in group[1:]}
    found = []
    for group in ins.afix_groups:
        left = [i for i in group.atoms if i not in block.positions]
        if not left:
            continue
        if group.n in (6, 9):
            kind, moved = "rigid", group.atoms[0]
        elif group.n in (3, 4, 7, 8) and (group.m == 0 or group.n in (4, 8)):
            kind, moved = "unnamed", _moves_with(ins, group)
        else:
            continue
        if moved is None:
            continue
        moved = owner.get(moved, moved)
        if moved in block.positions and moved not in fixed:
            found.append((kind, (insfile.display_name(ins.atoms[moved]), insfile.display_name(ins.atoms[left[0]]))))
    return found


def departures(ins, block, riding_groups):
    """What this block does otherwise than it says: (kind, atom names) of each case.

    "unnamed" and "rigid": see _left_behind.  "riding": the first hydrogen atom of a riding group is refined (+k) and the atom it rides on is not (names: the H,
    that atom).  "eadp": the U of an atom of an EADP group, not the first, is refined (-k) and the x y z of the first are
    not (names: that atom, the first).  In both, SHELXL 2025/1 adds the derivatives to the wrong parameters (the free
    variables, or the U of other atoms: docs/findings/bloc.md), and takanawa does not.  "split": the block names the U
    of only some of the atoms of an EADP group (names: one that it names, one that it leaves out), so their shared U is
    not determined from all of them, in SHELXL as in takanawa (and in takanawa not at all where the first is left
    out)."""
    found = []
    pivots = {}
    for group in ins.afix_groups:
        if group.atoms:
            pivots[group.atoms[0]] = _moves_with(ins, group)
    for group in riding_groups:
        first = group[0]
        pivot = pivots.get(first)
        if first in block.positions and pivot is not None and pivot not in block.positions:
            found.append(("riding", (insfile.display_name(ins.atoms[first]), insfile.display_name(ins.atoms[pivot]))))
    for group in ins.shared_u:
        owner = group[0]
        if owner not in block.positions and any(c.kind == "free" for c in ins.atoms[owner].site):
            for i in group[1:]:
                if i in block.adps:
                    found.append(("eadp", (insfile.display_name(ins.atoms[i]), insfile.display_name(ins.atoms[owner]))))
        named = [i for i in group if i in block.adps]
        if named and len(named) < len(group):
            left = next(i for i in group if i not in block.adps)
            found.append(("split", (insfile.display_name(ins.atoms[named[0]]), insfile.display_name(ins.atoms[left]))))
    return found + _left_behind(ins, block)
