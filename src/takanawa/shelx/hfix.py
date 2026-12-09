"""HFIX and ANIS as SHELXL applies them while it reads the atom list
(docs/findings/hfix.md).

Both instructions must come before the atoms they apply to.  HFIX is "exactly
equivalent to editing the atom list" (manual): when SHELXL reads a non-hydrogen
atom that the first matching HFIX names, it puts AFIX mn, the hydrogen atoms and
AFIX 0 right after that atom.  The hydrogen atoms get the coordinates 0 0 0, which
means "idealise me"; their names, U and sof follow the rules below.  ANIS turns
the next isotropic atoms into anisotropic ones.

Nothing here depends on cctbx; `insfile.resolve` calls it.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field

from .lexer import Record

# hydrogen atoms per AFIX m (manual, AFIX): m = 12 is the disordered methyl with six
H_PER_GROUP = {1: 1, 2: 2, 3: 3, 4: 1, 8: 1, 9: 2, 12: 6, 13: 3, 14: 1, 15: 1, 16: 1}
# AFIX m whose hydrogen atoms with no coordinates SHELXL puts where the group with n = 3 would
# put them, also when n is 0, 1 or 2 (HFIX 30, 81, 142...; docs/findings/hfix.md §4).  With m = 1,
# 2, 15 such a group is a bad AFIX group; m = 4 gets places of its own that takanawa does not know
PLACED_M = frozenset({3, 8, 9, 13, 14, 16})
# the m and n that HFIX takes: others are ' ** PARAMETER OUT OF RANGE **'
HFIX_M = frozenset({0} | set(H_PER_GROUP))
HFIX_N = frozenset({0, 1, 2, 3, 4, 5, 7, 8})
# CH3 and OH (and the disordered CH3) groups get U = -1.5, the others -1.2
_TIMES_1_5 = frozenset({3, 8, 12, 13, 14})
LETTERS = "ABCDEFGHIJKLMNOPQRSTUVWXYZ"
DIGITS = "123456789"


class HfixError(ValueError):
    """An error SHELXL reports with this text (insfile turns it into a ShelxError)."""


def has_no_coordinates(atoms):
    """Do all the atoms of the list (insfile.Atom) have the coordinates 0 0 0 as written?"""
    return bool(atoms) and all(all(c.written == 0 for c in a.site) for a in atoms)


def partly_without_coordinates(atoms):
    """Do some of the atoms (insfile.Atom) have the coordinates 0 0 0 as written, and others not?"""
    zero = [all(c.written == 0 for c in a.site) for a in atoms]
    return any(zero) and not all(zero)


def default_u(m):
    return -1.5 if m in _TIMES_1_5 else -1.2


@dataclass
class Range:
    """`A > B` in the names of an instruction: the non-hydrogen atoms from A to B in the
    order of the file (A and B are named in the list as well)."""
    start: str
    end: str
    open: bool = False


@dataclass
class Rule:
    """One HFIX or ANIS instruction waiting for its atoms."""
    record: Record
    residue: int                    # residue in force at the instruction
    specs: list[str] = field(default_factory=list)   # atom names, '$El' references
    ranges: list[Range] = field(default_factory=list)
    mn: int = 0                     # HFIX
    u: float | None = None          # HFIX U
    d: float | None = None          # HFIX d
    count: int | None = None        # ANIS n: how many isotropic atoms (n = 0: none)
    everything: bool = False        # ANIS with no parameter
    tokens: list = field(default_factory=list)      # ANIS: the names and '>' in order
    matched: set = field(default_factory=set)       # specs that found an atom
    # ANIS: the atoms it names (id of their records), found when the instruction is read
    # (resolve_anis), and the names that found no atom
    named: set | None = None
    not_found: list = field(default_factory=list)

    @property
    def suffix(self):
        return self.record.suffix

    @property
    def m(self):
        return self.mn // 10

    @property
    def n(self):
        return self.mn % 10

    def unmatched(self):
        """The names (and range ends) that found no atom; SHELXL warns of their number."""
        if self.named is not None:
            return list(self.not_found)
        names = self.specs + [r.end for r in self.ranges]
        return [s for s in names if s not in self.matched]

    def hit(self, name, element, residue_number, residue_class):
        """Does the rule name this atom, by a name or by being inside a range?  A range
        starts at the atom of its first name and goes on to the atom of its second name; if
        that never comes (the name is not there, or comes before the first), it goes on to the
        end of the atom list, as SHELXL's HFIX does."""
        found = matching_specs(self, name, element, residue_number, residue_class)
        self.matched.update(found)
        self.matched.update(
            s for s in self.specs + [r.end for r in self.ranges]
            if spec_matches(self, s, name, element, residue_number, residue_class,
                            anywhere=True))
        hit = bool(found)
        is_hydrogen = element.upper() in ("H", "D")
        for r in self.ranges:
            ends_here = spec_matches(self, r.end, name, element, residue_number, residue_class)
            if ends_here:
                self.matched.add(r.end)
            if r.open:
                if not is_hydrogen:
                    hit = True
                if ends_here:
                    r.open = False
            elif (not ends_here and "*" not in r.start.split("_")[1:]
                  and spec_matches(self, r.start, name, element, residue_number,
                                   residue_class)):
                # (a start written with _* names its atom but opens no range in SHELXL)
                r.open = True
        return hit


def _is_number(word):
    try:
        float(word.replace("D", "E").replace("d", "e"))
    except ValueError:
        return False
    return True


def check_names(words):
    """The words of a list of atom names, checked as SHELXL does: a '>' or '<' needs a blank on
    both sides, '<' is not allowed, and '>' has a name before it and another sign or the end
    of the list is not allowed after it."""
    previous, last_was_sign = None, False
    for w in words:
        if any(c in w for c in "<>") and w not in ("<", ">"):
            raise HfixError("SPACE NEEDED BEFORE AND AFTER < OR >")
        if w == "<":
            raise HfixError("< NOT ALLOWED HERE")
        if w == ">":
            if previous is None or last_was_sign:
                raise HfixError("MISPLACED < OR >")
            last_was_sign = True
            continue
        previous = w
        last_was_sign = False
    if last_was_sign:
        raise HfixError("MISPLACED < OR >")


def split_names(words):
    """Atom names and ranges of the words of an instruction as SHELXL reads them: '>' between
    names makes the rest of the list a chain of ranges from each name to the next (`O1 > N1 C3`
    is O1 to C3; the order of the atoms in the file decides, a range that runs backwards is
    empty)."""
    check_names(words)
    names, ranges = [], []
    chained = False
    previous = None
    for w in words:
        if w == ">":
            chained = True
            continue
        if chained:
            ranges.append(Range(previous, w))     # w is only the end of a range
        else:
            names.append(w)
        previous = w
    return names, ranges


def parse_hfix(record, residue):
    words = list(record.words)
    if not words or not _is_number(words[0]):
        raise HfixError("WRONG NUMBER OF NUMERICAL PARAMETERS")
    mn = abs(int(float(words[0].replace("D", "E").replace("d", "e"))))
    m, n = divmod(mn, 10)
    if m not in HFIX_M or n not in HFIX_N:
        raise HfixError("PARAMETER OUT OF RANGE")
    numbers = []
    i = 1
    while i < len(words) and _is_number(words[i]):
        numbers.append(float(words[i].replace("D", "E").replace("d", "e")))
        i += 1
    names, ranges = split_names(words[i:])
    if not names or len(numbers) > 2:
        raise HfixError("WRONG NUMBER OF ATOM NAMES")
    return Rule(record=record, residue=residue, specs=names, ranges=ranges, mn=mn,
                tokens=list(words[i:]),
                u=numbers[0] if numbers else None,
                d=numbers[1] if len(numbers) > 1 else None)


def parse_anis(record, residue):
    """ANIS alone: all the following atoms; with numbers and names: the next n isotropic
    atoms and the named ones (docs/findings/anis.md)."""
    words = list(record.words)
    numbers = [float(w.replace("D", "E").replace("d", "e"))
               for w in words if _is_number(w)]
    tokens = [w for w in words if not _is_number(w)]
    names, ranges = split_names(tokens)
    if not words:
        return Rule(record=record, residue=residue, everything=True)
    return Rule(record=record, residue=residue, specs=names, ranges=ranges, tokens=tokens,
                count=abs(int(numbers[-1])) if numbers else 0)


def _in_scope(rule, residue_number, residue_class):
    """Does an atom name with no residue of its own, on an instruction with none, stand for
    the atom of that name in this residue?  SHELXL: in every residue that has no class
    (the residue 0 and `RESI 3`), wherever the instruction is, and in none that has one
    (`RESI 3 ABC`), also when the instruction is written inside it (docs/findings/hfix.md §2)."""
    suffix = rule.suffix
    if suffix is None:
        return residue_class is None
    if suffix.isdigit():
        return residue_number == int(suffix)
    if suffix == "*":
        return True
    return residue_class is not None and residue_class == suffix.upper()


def covers(rule, residue_number, residue_class):
    """Does the residue suffix of the instruction (none, a number, '*' or a class) cover the
    residue?  A rule with no suffix covers them all."""
    suffix = rule.suffix
    if suffix is None or suffix == "*":
        return True
    if suffix.isdigit():
        return residue_number == int(suffix)
    return residue_class is not None and residue_class == suffix.upper()


@dataclass
class Located:
    """An atom line of the file (not a hydrogen atom) as ANIS looks for names: where it is, its
    name, element and residue (insfile._atoms_in_order)."""
    key: int                # id of its record
    name: str               # upper case
    element: str
    number: int
    residue_class: str | None

    @property
    def hydrogen(self):
        return self.element.upper() in ("H", "D")


def _find(rule, spec, located):
    """Index in `located` of the atom that the name `spec` (C2, C2_1, C2_*) stands for: with a
    residue number the atom of that residue; without one, or with '*', the first atom of that
    name in the file among the residues the instruction covers (ANIS); for HFIX the first atom
    of that name in any residue.  None if there is none."""
    base, *parts = spec.split("_")
    number, wildcard = None, False
    for part in parts:
        if part.isdigit():
            number = int(part)
        elif part == "+":
            number = rule.residue + 1
        elif part == "-":
            number = rule.residue - 1
        elif part == "*":
            wildcard = True
    for i, atom in enumerate(located):
        if atom.name != base.upper():
            continue
        if number is not None:
            if atom.number == number:
                return i
        elif wildcard or rule.record.keyword == "HFIX" or covers(rule, atom.number,
                                                                  atom.residue_class):
            return i
    return None


def resolve_names(rule, located):
    """The names of an ANIS or HFIX instruction, found in `located` (every atom line of the file
    but those of hydrogen atoms, in order) when SHELXL reads the instruction.  A name stands
    for one atom (`_find`), `$Cl` for every atom of that element; a name that finds no atom is
    left out (SHELXL warns of their number).  '>' makes the names after it a chain: each is
    joined to the last name found before it, and for ANIS the atoms from the first to the
    second in the file are named, hydrogen atoms apart (a range that runs backwards names
    nothing, and the next name is joined to the same first atom).  Returns (the ids of the
    records of the atoms named, the names that found none).  Raises HfixError for a '>' with no
    name found before it, and for `$El` on either side of it."""
    keyword = rule.record.keyword
    named, not_found = set(), []
    previous = None             # index of the last name found, 'element' after a `$El`
    chained = False
    for token in rule.tokens:
        if token == ">":
            if previous is None or previous == "element":
                raise HfixError("BADLY PLACED > ON %s INSTRUCTION" % keyword)
            chained = True
            continue
        if token.startswith("$"):
            if chained:
                raise HfixError("BADLY PLACED %s ON %s INSTRUCTION" % (token.upper(), keyword))
            element = token[1:].split("_")[0].upper()
            found = [a for a in located if a.element.upper() == element
                     and (keyword == "HFIX" or covers(rule, a.number, a.residue_class))]
            named.update(a.key for a in found)
            if not found:
                not_found.append(token)
            previous = "element"
            continue
        i = _find(rule, token, located)
        if i is None:
            not_found.append(token)
            continue
        if not chained:
            named.add(located[i].key)
            previous = i
        elif previous <= i:
            named.update(a.key for a in located[previous:i + 1])
            previous = i
        # else the range runs backwards: nothing, and the next one starts from the same atom
    return named, not_found


def close_hfix_ranges(rule, not_found):
    """A missing name after the first range does not open another range in SHELXL.

    The initial range with a missing end still runs to the end of the atom list; after a
    closed range, missing links are skipped and the next found name is named on its own
    (docs/findings/hfix.md section 2).  Keep missing ends among the specs for the warning.
    """
    missing = set(not_found)
    kept = []
    for i, span in enumerate(rule.ranges):
        if span.start in missing or (i > 0 and span.end in missing):
            rule.specs.append(span.end)
        else:
            kept.append(span)
    rule.ranges = kept


def spec_matches(rule, spec, name, element, residue_number, residue_class, anywhere=False):
    """Does `spec` (C12, C12_3, $C) of the rule name this atom?  `anywhere`: a name with no
    residue of its own, on an instruction with none, counts in every residue (SHELXL does not
    warn of such a name, docs/findings/hfix.md §2)."""
    base, *parts = spec.split("_")
    if spec.startswith("$"):
        if element.upper() != base[1:].upper():
            return False
    elif base.upper() != name.upper():
        return False
    scope_residue = None
    for part in parts:
        if part.isdigit():
            scope_residue = int(part)
        elif part == "+":
            scope_residue = rule.residue + 1
        elif part == "-":
            scope_residue = rule.residue - 1
        elif part == "*":
            return True
    if scope_residue is not None:
        return residue_number == scope_residue
    if anywhere and rule.suffix is None:
        return True
    return _in_scope(rule, residue_number, residue_class)


def matching_specs(rule, name, element, residue_number, residue_class):
    return [s for s in rule.specs
            if spec_matches(rule, s, name, element, residue_number, residue_class)]


def hydrogen_names(parent, count, used):
    """The names SHELXL gives the hydrogen atoms HFIX puts on `parent`; `used` is
    the set of names (upper case) already in the residue.

    The name is H + the parent's name without its first character.  A single
    hydrogen atom keeps it (cut to four characters) if it is free.  Otherwise the
    first three characters are the root and A, B, C... follow a root that ends with a
    digit, 1, 2, 3... one that ends with a letter, taking the next names not in use.
    """
    base = ("H" + parent.upper()[1:])
    if base == "H":
        base = "H0"
    if count == 1 and base[:4] not in used:
        return [base[:4]]
    root = base[:3]
    suffixes = LETTERS if root[-1].isdigit() else DIGITS
    names = []
    for ch in suffixes:
        if root + ch not in used and root + ch not in names:
            names.append(root + ch)
            if len(names) == count:
                return names
    # more hydrogen atoms than free suffixes: never seen with real structures
    raise HfixError("TOO MANY HYDROGEN ATOMS FOR %s" % parent.upper())


def afix_line(mn, d=None):
    """The AFIX line as SHELXL writes the ones HFIX makes."""
    if d:
        return "AFIX %3d  %6.4f" % (mn, d)
    return "AFIX %3d" % mn


def hydrogen_lines(rule, parent_name, sfac_h, sof, used):
    """The lines HFIX adds after the atom `parent_name`: AFIX, the hydrogen atoms (at
    0 0 0, with the parent's sof as written) and AFIX 0.  SHELXL leaves the AFIX line of
    an n = 0 group out of the .res once it has used it; here the line stays, so that the
    group is one (docs/findings/hfix.md §1, §4)."""
    m = rule.m
    count = H_PER_GROUP[m]
    names = hydrogen_names(parent_name, count, used)
    u = rule.u if rule.u is not None else default_u(m)
    if m == 12:
        sof = 10.5
    lines = [afix_line(rule.mn, rule.d)]
    for name in names:
        lines.append("%-4s %d 0.0 0.0 0.0 %s %s" % (name, sfac_h, _exact(sof), _exact(u)))
    lines.append("AFIX   0")
    return lines


def _exact(x):
    """x as text that reads back as the same float.  The sof and U of a hydrogen atom are its
    parent's as written (10.123456 is kept, not 10.1235), and write_res prints them from the
    value, so a shorter text would change the .res."""
    return repr(float(x))


def iso_to_cif_u(u, cell):
    """U11 U22 U33 U23 U13 U12 of an isotropic U in the cell a b c alpha beta gamma:
    the atom is round in the Cartesian system, so the three off-diagonal Uij of the
    crystal axes are U times the cosines of the reciprocal angles."""
    _, _, _, alpha, beta, gamma = cell
    ca, cb, cg = (math.cos(math.radians(x)) for x in (alpha, beta, gamma))
    sa, sb, sg = (math.sin(math.radians(x)) for x in (alpha, beta, gamma))
    cos_alpha_star = (cb * cg - ca) / (sb * sg)
    cos_beta_star = (ca * cg - cb) / (sa * sg)
    cos_gamma_star = (ca * cb - cg) / (sa * sb)
    return (u, u, u, u * cos_alpha_star, u * cos_beta_star, u * cos_gamma_star)
