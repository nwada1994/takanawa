"""`OMIT atomnames`: the atoms named stay in the atom list and in the model but do not take part in the structure factors, nor in the
derivatives of the least squares (the public manual, OMIT; the rules that the manual does not give are SHELXL 2025/1's on made-up
inputs, docs/findings/move-omit-atoms.md).

An atom is named by its name (without a suffix the first atom of that name in the file, in any residue; `C1_3` or `C1_LIG`, or the
suffix of the instruction, OMIT_3, OMIT_LIG or OMIT_*, says which residue, and residue 0 cannot be named so), by `$El` (every atom of
the element, in the residues of the suffix), by `LAST` (the last atom), or by a range `A > B` (the atoms from A to B in the order of
the file, hydrogen atoms apart; a range that runs backwards names nothing, and the next name after `>` starts from the same atom).
A hydrogen atom (H or D) is named by `$H` or `$D` only.  A name that finds no atom is warned about and does nothing."""

from __future__ import annotations

from dataclasses import dataclass

from . import hfix, insfile, lexer


@dataclass(frozen=True)
class _Line:
    index: int
    name: str               # upper case
    element: str            # upper case
    number: int             # residue
    residue_class: str | None

    @property
    def hydrogen(self):
        return self.element in ("H", "D")


def records(ins):
    """The OMIT instructions that name atoms, as SHELXL reads them: before HKLF, with a word that is not a number."""
    after = {id(r) for r in ins.after_hklf}
    return [r for r in ins.records if r.kind == lexer.INSTRUCTION and r.keyword == "OMIT" and id(r) not in after
            and not all(insfile.is_number(w) for w in r.words)]


def mixed(record):
    """Does the instruction have both numbers and names?  SHELXL did nothing for `OMIT C1 0 0 1` and stopped on `OMIT 0 C1`
    (takanawa does not read it)."""
    return any(insfile.is_number(w) for w in record.words)


def _in_scope(atom, suffix):
    """Is the atom in a residue that the suffix of the instruction covers?  Residue 0 has no number to name it by."""
    if suffix is None or suffix == "*":
        return True
    if suffix.isdigit():
        return int(suffix) != 0 and atom.number == int(suffix)
    return atom.residue_class == suffix.upper()


def _find(token, atoms, suffix):
    """Index in `atoms` of the atom that the name `token` stands for, or None."""
    if token.upper() == "LAST":
        return len(atoms) - 1 if atoms else None
    base, *parts = token.split("_")
    base = base.upper()
    part = parts[0] if parts else None
    for k, atom in enumerate(atoms):
        if atom.name != base or atom.hydrogen:
            continue
        if part is None or part == "*":
            if _in_scope(atom, suffix):
                return k
        elif part.isdigit():
            if int(part) != 0 and atom.number == int(part):
                return k
        elif atom.residue_class == part.upper():
            return k
    return None


def _spelled(token, suffix):
    """The name as SHELXL's message has it: the suffix of the instruction goes on a name that has none."""
    return (token + ("_" + suffix if suffix is not None and "_" not in token else "")).upper()


def named(ins, record, atoms):
    """(indices of the atoms that the instruction names, the names that found none)."""
    suffix = record.suffix
    words = list(record.words)
    try:
        hfix.check_names(words)
    except hfix.HfixError as e:
        raise insfile.ShelxError(record, str(e)) from None
    found, missing = set(), []
    elements = {e.upper() for e in ins.sfac}
    previous, chained = None, False         # previous: the place of the last name found, "element" after a `$El`
    for token in words:
        if token == ">":
            if previous is None or previous == "element":
                raise insfile.ShelxError(record, "BADLY PLACED > ON OMIT INSTRUCTION")
            chained = True
            continue
        if token.startswith("$"):
            element, _, own = token[1:].partition("_")
            if chained:
                raise insfile.ShelxError(record, "BADLY PLACED %s ON OMIT INSTRUCTION" % token.upper())
            if element.upper() not in elements:
                raise insfile.ShelxError(record, "UNKNOWN ELEMENT %s IN OMIT INSTRUCTION" % element.upper())
            scope = own if own else suffix
            found.update(a.index for a in atoms if a.element == element.upper() and _in_scope(a, scope))
            previous = "element"
            continue
        k = _find(token, atoms, suffix)
        if k is None:
            missing.append(_spelled(token, suffix))
            continue
        if not chained:
            if not atoms[k].hydrogen:       # (LAST can point at an H atom, which no name can)
                found.add(atoms[k].index)
            previous = k
        elif previous <= k:
            found.update(a.index for a in atoms[previous:k + 1] if not a.hydrogen)
            previous = k
        # else the range runs backwards: nothing, and the next one starts from the same atom
    return found, missing


def read(ins):
    """The indices of the atoms that the OMIT instructions of the .ins name; the warnings go to ins.warnings."""
    atoms = [_Line(a.index, a.name.upper(), a.element.upper(), a.residue_number,
                   None if a.residue_class is None else a.residue_class.upper()) for a in ins.atoms]
    omitted, unknown = set(), []
    for record in records(ins):
        if mixed(record):
            continue                    # refused by policy
        found, missing = named(ins, record, atoms)
        omitted.update(found)
        unknown += missing
    if unknown:                         # the names of all the instructions, then one count, as SHELXL
        ins.warnings.extend("Unknown atom %s in OMIT instruction" % name for name in unknown)
        ins.warnings.append("Warning: no match for %d atoms in OMIT" % len(unknown))
    return frozenset(omitted)
