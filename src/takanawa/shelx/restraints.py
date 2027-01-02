"""Source-preserving restraint instructions and atom references.

This layer resolves names, not connectivity or restraint equations. In particular,
``ResolvedInstruction.pairs`` is meaningful for DFIX/DANG/SADI only; ADP lists and
SAME fragments are inputs to a later connectivity pass. Operations are fractional
xyz strings, suitable for constructing a cctbx ``sgtbx.rt_mx`` at that boundary.
See docs/findings/restraint-names.md for the experimentally checked rules.
"""
from __future__ import annotations

from dataclasses import dataclass, replace
from itertools import product
import re

from .. import listing
from . import insfile, lexer

COMMANDS = frozenset('DFIX DANG SADI FLAT CHIV DELU SIMU RIGU ISOR SAME SUMP BUMP XNPD'.split())
PAIR_COMMANDS = frozenset(('DFIX', 'DANG', 'SADI'))
ADP_COMMANDS = frozenset(('DELU', 'SIMU', 'RIGU', 'ISOR'))
ALL_ATOMS_COMMANDS = ADP_COMMANDS | {'CHIV'}
# the commands for whose plain names a suffix _0 finds no atom (CONN, which is read in connectivity.py, is one too)
ZERO_SUFFIX_COMMANDS = COMMANDS | {'EADP', 'EXYZ'}
# the commands of which shelxl uses no residue number that is written on an atom name of a line with a class or `*`:
# the name is the atom of the residue that the line is at.  SAME uses the number, and so do CONN, HFIX and ANIS
# (docs/findings/restraint-names.md)
UNNUMBERED_COMMANDS = PAIR_COMMANDS | ADP_COMMANDS | frozenset('FLAT CHIV EADP EXYZ BIND FREE CONF RTAB MPLA HTAB'.split())
# (non-zero entries, trailing _0 entries) of a numbered DFIX with observed SHELXL results.
ZERO_TAIL_SHAPES = frozenset({(0, 2), (2, 2), (1, 1)})
IDENTITY = 'x,y,z'


@dataclass(frozen=True)
class Defaults:
    """DEFS state; omitted values retain their preceding values."""
    sd: float = .02
    sf: float = .1
    su: float = .01
    ss: float = .04
    maxsof: float = 1.

    def updated(self, record):
        if len(record.words) > 5:
            raise insfile.ShelxError(record, 'WRONG NUMBER OF NUMERICAL PARAMETERS')
        keys = ('sd', 'sf', 'su', 'ss', 'maxsof')
        return replace(self, **{k: insfile._float(record, w)
                                for k, w in zip(keys, record.words)})


@dataclass(frozen=True)
class RestraintInstruction:
    record: lexer.Record
    position: int                  # index in InsFile.records, including comments
    atom_position: int             # number of preceding atoms, including H
    residue: int                   # current residue at this source position
    numbers: tuple[float, ...]     # explicit numerical arguments only
    tokens: tuple[str, ...]        # atom selectors and range operators
    defaults: Defaults
    operations: tuple[tuple[int, str], ...]  # all HKLF-preceding EQIV definitions

    @property
    def keyword(self):
        return self.record.keyword

    @property
    def suffix(self):
        return self.record.suffix

    @property
    def parameters(self):
        """Effective numerical arguments, separate from the explicit arguments.

        SUMP keeps its target/sigma/coefficient-variable sequence intact. XNPD is
        an ADP boundary setting, not a residual. Connectivity may modify effective
        sigmas further (terminal atoms, distance dependent RIGU, and so on).
        """
        d, kw, n = self.defaults, self.keyword, self.numbers
        if kw in ('DFIX', 'DANG'):
            if not n:
                raise insfile.ShelxError(self.record, 'WRONG NUMBER OF NUMERICAL PARAMETERS')
            values = (n[0], d.sd * (2 if kw == 'DANG' else 1))
        elif kw == 'CHIV':
            values = (0., d.sf)
        elif kw == 'FLAT':
            values = (d.sf,)
        elif kw in ('SADI', 'BUMP'):
            values = (d.sd,)
        elif kw == 'SAME':
            s = n[0] if n else d.sd
            values = (s, 2*s)
        elif kw == 'DELU':
            s = n[0] if n else d.su
            values = (s, s)
        elif kw == 'RIGU':
            s = n[0] if n else .004
            values = (s, s)
        elif kw in ('SIMU', 'ISOR'):
            s = n[0] if n else (d.ss if kw == 'SIMU' else .1)
            values = (s, 2*s, 2.) if kw == 'SIMU' else (s, 2*s)
        elif kw == 'XNPD':
            values = (.001,)
        else:
            return n
        if len(n) > len(values):
            raise insfile.ShelxError(self.record, 'WRONG NUMBER OF NUMERICAL PARAMETERS')
        return n + values[len(n):]


@dataclass(frozen=True)
class AtomRef:
    index: int
    operation: str = IDENTITY
    part: int = 0                  # signed input PART, not the display letter
    symmetry: int | None = None   # original EQIV identifier, for diagnostics/output


@dataclass(frozen=True)
class ResolvedInstruction:
    instruction: RestraintInstruction
    residue: int
    selections: tuple[tuple[AtomRef, ...], ...]  # matches of each expanded selector
    ordered_atoms: tuple[AtomRef, ...] = ()  # range sites in their own file order
    ambiguous_ends: tuple[str, ...] = ()     # range ends (names) that match atoms in several PARTs
    part_links: frozenset = frozenset()      # the PARTs that `BIND m n` links
    # What the line says that this residue does not give (`Resolver.expand`; restraint_warnings reads it)
    left_out: bool = False                   # the line restrains nothing here (`Resolver.resolve` drops it)
    lacking: tuple[str, ...] = ()            # names of a class or `*` line that no atom has, as written, with the residue
    elements_without_atoms: tuple[str, ...] = ()    # `$El` of DELU, SIMU, RIGU or ISOR that select no atom
    as_without_names: bool = False           # every name is such an `$El`, and the line is taken as one without names
    all_residues: bool = False               # `_n` without names and residue n has no atom other than H: all atoms

    @property
    def atoms(self):
        return tuple(ref for selected in self.selections for ref in selected)

    @property
    def pairs(self):
        """Consecutive logical pairs, expanded over compatible disorder parts.

        Keep the pair group on each ResolvedInstruction: SADI groups must not be
        merged here, and non-pair commands must not acquire accidental pairs.
        """
        if self.instruction.keyword not in PAIR_COMMANDS:
            raise ValueError('Not an atom-pair instruction: '+self.instruction.keyword)
        if len(self.selections) % 2:
            r = self.instruction.record
            raise insfile.ShelxError(r, 'ODD NUMBER OF ENTRIES FOR '+r.keyword+
                                    ('_'+r.suffix if r.suffix else ''))
        return tuple((a, b) for first, second in zip(self.selections[::2], self.selections[1::2])
                     for a, b in product(first, second) if compatible_parts(a, b, self.part_links))

    @property
    def unpaired(self):
        """The two names of DFIX, DANG or SADI (each with its atoms) that give no pair, as their atoms are in PARTs
        that are not paired."""
        return tuple((a, b) for a, b in zip(self.selections[::2], self.selections[1::2])
                     if a and b and not any(compatible_parts(x, y, self.part_links) for x in a for y in b))


def part_links(ins):
    """The pairs of PART numbers that `BIND m n` links, as sets."""
    after = {id(r) for r in ins.after_hklf}
    return frozenset(frozenset(int(float(w)) for w in r.words) for r in ins.by_keyword('BIND')
                     if id(r) not in after and len(r.words) == 2 and all(insfile.is_number(w) for w in r.words))


def compatible_parts(a, b, links=frozenset()):
    """Geometric restraints require equal signed PARTs, PART zero, or PARTs that `BIND m n` links (`links`: part_links; PART m and n
    themselves, not -m and -n, which it links in the connectivity table only; docs/findings/same.md)."""
    return not a.part or not b.part or a.part == b.part or frozenset((a.part, b.part)) in links


def read_instructions(ins, commands=COMMANDS):
    """Read HKLF-preceding instructions in source order, including refused kinds.

    `commands` are the keywords to read; EADP and EXYZ use the same atom names and are
    read apart (shelx/shared.py), so that no restraint code sees them."""
    defaults, operations, out = Defaults(), {}, []
    atom_records = {id(a.record) for a in ins.atoms}
    atom_position = 0
    fragment = insfile.fragment_ids(ins.records)
    for position, r in enumerate(ins.records):
        # HKLF inside a FRAG ... FEND is a line of the block, not the end of the list (insfile)
        if r.kind == lexer.INSTRUCTION and r.keyword == 'HKLF' and id(r) not in fragment:
            break
        if id(r) in atom_records:
            atom_position += 1
        # Fragment bodies have no residue_at entry; neither do comments/END tails.
        if r.kind != lexer.INSTRUCTION or id(r) not in ins.residue_at:
            continue
        if r.keyword == 'DEFS':
            defaults = defaults.updated(r)
        elif r.keyword == 'EQIV':
            if len(r.words) < 2 or not re.fullmatch(r'\$\d+', r.words[0]):
                raise insfile.ShelxError(r, 'BAD EQIV')
            number = int(r.words[0][1:])
            if number in operations:
                raise insfile.ShelxError(r, 'EQIV $CODE ALREADY DEFINED')
            operations[number] = ''.join(r.words[1:]).lower()
        elif r.keyword in commands:
            numbers, tokens = [], []
            for w in r.words:
                if insfile.is_number(w):
                    numbers.append(insfile._float(r, w))
                else:
                    tokens.extend(t for t in re.split(r'([<>])', w) if t)
            out.append(RestraintInstruction(r, position, atom_position,
                ins.residue_at[id(r)], tuple(numbers), tuple(tokens), defaults,
                tuple(operations.items())))
    # SHELXL permits a reference before its EQIV definition. DEFS remains local
    # to the source position; EQIV definitions instead have whole-input scope.
    return tuple(replace(item, operations=tuple(operations.items())) for item in out)


@dataclass(frozen=True)
class Selector:
    name: str
    residue: int | str | None = None
    symmetry: int | None = None
    part: int | None = None


def parse_selector(token, record=None, *, listing_label=False):
    """PART tags may precede or follow _$n; letters select abs(PART)."""
    part = None
    tags = re.findall(r'\^([a-zA-Z])', token)
    if tags:
        if len(tags) != 1:
            raise insfile.ShelxError(record, 'BAD PART SELECTOR: '+token)
        part = ord(tags[0].lower())-ord('a')+1
        token = re.sub(r'\^[a-zA-Z]', '', token)
    pieces = token.split('_')
    name, residue, symmetry = pieces[0].upper(), None, None
    for s in pieces[1:]:
        if s.isdigit():
            residue = int(s)
        elif s in ('+', '-'):
            residue = s
        elif re.fullmatch(r'\$\d+', s):
            symmetry = int(s[1:])
        else:
            raise insfile.ShelxError(record, 'BAD ATOM SELECTOR: '+token)
    if len(pieces) > 2 and not (listing_label and len(pieces) == 3
            and sum(p.isdigit() for p in pieces[1:]) == 1
            and sum(bool(re.fullmatch(r'\$\d+', p)) for p in pieces[1:]) == 1):
        raise insfile.ShelxError(record, 'BAD ATOM SELECTOR: '+token)
    return Selector(name, residue, symmetry, part)


class Resolver:
    """Reusable name multimap. Atom indices always refer to InsFile.atoms."""
    def __init__(self, ins):
        self.ins = ins
        self.by_name = {}
        self.by_residue = {}        # the atoms of each residue, in the order of the file
        self.heavy = []             # the atoms other than H and D, and the same by residue
        self.heavy_by_residue = {}
        for a in ins.atoms:
            self.by_name.setdefault((a.residue_number, a.name.upper()), []).append(a)
            self.by_residue.setdefault(a.residue_number, []).append(a)
            if not insfile._is_hydrogen(a):
                self.heavy.append(a)
                self.heavy_by_residue.setdefault(a.residue_number, []).append(a)
        self._links = None          # part_links(ins), made at the first instruction that needs it (not for each one)

    def part_links(self):
        if self._links is None:
            self._links = part_links(self.ins)
        return self._links

    def _select(self, token, instruction, residue):
        s = parse_selector(token, instruction.record)
        relative = isinstance(s.residue, str)
        if relative and not relative_allowed(instruction):
            raise insfile.ShelxError(instruction.record,
                'INCORRECT USE OF + OR - SYMBOLS IN '+instruction.keyword+' INSTRUCTION')
        in_class = class_suffix(instruction)
        # whether the name is looked up in the residue that the line is at: a name with no number, `_0` on a class or
        # `*`, and any number there for the commands that do not use it
        here = s.residue is None or in_class and not relative and (s.residue == 0 or number_unused(instruction))
        number = residue if here else s.residue
        if relative:
            number = relative_residue(s.residue, residue)
        element_adp = s.name.startswith('$') and instruction.keyword in ADP_COMMANDS
        if relative and number < FIRST_RELATIVE_RESIDUE:
            # as SHELXL 2025/1, which finds nothing by _+ or _- in a residue numbered below 10 (there is no chain ID;
            # findings/macromolecules.md); the line leaves that residue out as it does for a name that is not there
            if element_adp:
                return ()
            selected = []
        elif element_adp:
            selected = self._element(s, instruction, number if relative else None)
        elif (s.residue is None and s.name != 'LAST' and not s.name.startswith('$')
                and _zero_suffix(instruction) and instruction.keyword in ZERO_SUFFIX_COMMANDS):
            # shelxl finds no atom by a plain name under a suffix _0, though the atoms of residue 0 are there
            if instruction.keyword == 'SAME':
                raise insfile.ShelxError(instruction.record, 'CANNOT RESOLVE SAME_0')
            raise insfile.ShelxError(instruction.record,
                'No match for %s in %s_%s' % (token, instruction.keyword, instruction.suffix))
        else:
            selected = self._found(s, number)
        if element_adp and s.part is not None:
            selected = [a for a in selected if abs(a.part) == s.part]
        if not selected:
            if element_adp:
                return ()       # an element that no atom in question has is no error (resolve)
            if in_class and (here or relative):
                return ()
            raise insfile.ShelxError(instruction.record,
                'No match for %s in %s' % (token, instruction.keyword))
        operation = IDENTITY
        if s.symmetry is not None:
            operation = dict(instruction.operations).get(s.symmetry)
            if operation is None:
                raise insfile.ShelxError(instruction.record, 'Undefined EQIV $%d' % s.symmetry)
            # An unqualified symmetry reference matches the first disorder site.
            selected = selected[:1]
        return tuple(AtomRef(a.index, operation, a.part, s.symmetry) for a in selected)

    def _found(self, s, number):
        """The atoms that the selector `s` finds in residue `number`."""
        if s.name == 'LAST':
            selected = self.ins.atoms[-1:]
        elif s.name.startswith('$'):
            selected = [a for a in self.by_residue.get(number, ()) if a.element.upper() == s.name[1:]]
        else:
            selected = self.by_name.get((number, s.name), [])
        if s.part is not None:
            selected = [a for a in selected if abs(a.part) == s.part]
        return selected

    def _note_absent(self, token, instruction, residue, lacking, elements):
        """Note `token` of a class or `*` line in `lacking` when `residue` has no atom of it, or in `elements` when it
        is an `$El` that selects no atom there (DELU, SIMU, RIGU, ISOR).  No error."""
        s = parse_selector(token, instruction.record)
        if s.name.startswith('$') and instruction.keyword in ADP_COMMANDS:
            elements.append(token)
            return
        if isinstance(s.residue, str):
            return          # the ends of a chain have no next or previous atom: nothing to say (SHELXL says nothing)
        number = residue if s.residue in (None, 0) or number_unused(instruction) else s.residue
        if not self._found(s, number):
            lacking.append('%s_%s%s%s' % (s.name, number, listing.part_mark(s.part or 0),
                                          '' if s.symmetry is None else '_$%d' % s.symmetry))

    def _element(self, s, instruction, relative_number=None):
        """The atoms of `$El` in DELU, SIMU, RIGU and ISOR, as shelxl takes them (docs/findings/restraint-names.md):
        without a suffix those of every residue, with a number suffix those of residue 0, with a class or `*`
        none; a residue number on the element selects in that residue."""
        element = s.name[1:]
        if element not in {label.upper() for label in self.ins.sfac}:
            raise insfile.ShelxError(instruction.record,
                'UNKNOWN ELEMENT %s IN %s INSTRUCTION' % (element, instruction.keyword))
        if instruction.suffix and not instruction.suffix.isdigit():
            return []
        number = s.residue if relative_number is None else relative_number
        if number is None and instruction.suffix:
            number = 0
        atoms = self.ins.atoms if number is None else self.by_residue.get(number, ())
        return [a for a in atoms if a.element.upper() == element]

    def residues(self, instruction):
        """The residue numbers that an instruction is applied to (none for a class that no residue has)."""
        r = instruction.record
        residues = insfile.residues_of(self.ins, r) if r.suffix else [0]
        if r.suffix == '*':
            residues = [n for n in residues if n != 0]
        return residues

    def resolve(self, instruction):
        """What the line names, for each residue where it restrains something."""
        return tuple(item for item in self.expand(instruction) if not item.left_out)

    def expand(self, instruction):
        """`resolve`, and the residues that the line leaves out (`left_out`)."""
        r, tokens = instruction.record, instruction.tokens
        if tokens and instruction.keyword in ('BUMP', 'XNPD', 'SUMP'):
            raise insfile.ShelxError(r, 'ATOM NAMES NOT ALLOWED')
        selectors = [parse_selector(t, r) for t in tokens if t not in ('>', '<')]
        if (instruction.keyword == 'DFIX' and instruction.suffix
                and not instruction.suffix.isdigit() and instruction.suffix != '*'
                and any(s.symmetry is not None for s in selectors)):
            raise insfile.ShelxError(r, 'EQIV references with a DFIX class suffix are not supported')
        if (instruction.suffix and any(s.residue == 0 for s in selectors) and not number_unused(instruction)
                and (instruction.keyword != 'DFIX' or instruction.suffix == '*' or any(
                    s.symmetry is not None or s.part is not None or s.name.startswith('$')
                    for s in selectors) or any(t in ('>', '<') for t in tokens))):
            raise insfile.ShelxError(r, 'Explicit _0 with this restraint suffix is not supported')
        if (instruction.keyword == 'DFIX' and instruction.suffix
                and instruction.suffix.isdigit() and int(instruction.suffix) != 0):
            seen_zero = False
            for selector in selectors:
                if selector.residue == 0:
                    seen_zero = True
                elif seen_zero:
                    # Only a trailing block has a verified omission rule. The
                    # leading/interleaved controls disprove simple filtering.
                    raise insfile.ShelxError(r,
                        'Non-trailing _0 in numeric DFIX is not supported')
        for s in selectors:
            if s.symmetry is not None and s.symmetry not in dict(instruction.operations):
                raise insfile.ShelxError(r, 'Undefined EQIV $%d' % s.symmetry)
        if instruction.keyword in PAIR_COMMANDS:
            for token in tokens:
                if token == '>' or parse_selector(token, r).name.startswith('$'):
                    raise insfile.ShelxError(r, token+' NOT ALLOWED HERE')
        if instruction.keyword == 'SAME':
            for token in tokens:
                if token not in ('>', '<') and parse_selector(token, r).name.startswith('$'):
                    raise insfile.ShelxError(r, token+' NOT ALLOWED HERE')
        if instruction.keyword == 'CHIV':
            for token in tokens:
                if token not in ('>', '<') and parse_selector(token, r).name.startswith('$'):
                    element = parse_selector(token, r).name[1:]
                    if element not in {label.upper() for label in self.ins.sfac}:
                        raise insfile.ShelxError(r, 'UNKNOWN ELEMENT %s IN CHIV INSTRUCTION' % element)
                    raise insfile.ShelxError(r, '$%s NOT ALLOWED HERE' % element)
        if '<' in tokens and instruction.keyword != 'SAME':
            raise insfile.ShelxError(r, '< NOT ALLOWED HERE')
        if '>' in tokens and instruction.keyword == 'CHIV':
            # shelxl stops on a range in CHIV (INCORRECT USE OF > OR < SYMBOLS IN CHIV INSTRUCTION, with and without PART)
            raise insfile.ShelxError(r, 'INCORRECT USE OF > OR < SYMBOLS IN CHIV INSTRUCTION')
        if any(re.search(r'_(?:\+|\-)(?:_|$)', t) for t in tokens):
            # Relative residues are for the lines with a class or `*` (the ranges `>` were not tried with them).
            if not relative_allowed(instruction):
                if (instruction.keyword == 'DFIX' and len(tokens) == 2 and r.suffix and r.suffix.isdigit()
                        and re.fullmatch(r'[A-Za-z][A-Za-z0-9]*', tokens[0])
                        and re.fullmatch(r'[A-Za-z][A-Za-z0-9]*_[+-]', tokens[1])):
                    raise insfile.ShelxError(r, 'ODD NUMBER OF ENTRIES FOR '+r.keyword+'_'+r.suffix)
                raise insfile.ShelxError(r,
                    'INCORRECT USE OF + OR - SYMBOLS IN '+instruction.keyword+' INSTRUCTION')
            if any(t in ('>', '<') for t in tokens):
                raise insfile.ShelxError(r, 'takanawa does not support a range > or < together with _+ or _-')
        # shelxl counts the names of DFIX and DANG first, and those of a SADI with a class or `*`
        if instruction.keyword in ('DFIX', 'DANG') and (not tokens or len(tokens) % 2):
            raise insfile.ShelxError(r, 'WRONG NUMBER OF ATOM NAMES')
        if instruction.keyword == 'SADI' and len(tokens) % 2 and r.suffix and not r.suffix.isdigit():
            raise insfile.ShelxError(r, 'BAD SADI_' + r.suffix)
        if (instruction.keyword == 'DFIX' and _zero_suffix(instruction)
                and any(s.residue == 0 for s in selectors)):
            # Under a suffix _0 the names written with _0 are left out.  Only lists of such names alone were
            # tried in SHELXL (1: WRONG NUMBER OF ATOM NAMES; 2 and 4: no restraint).
            if not all(s.residue == 0 for s in selectors):
                raise insfile.ShelxError(r, 'Unverified _0 placement in numeric DFIX is not supported')
            if len(selectors) % 2:
                raise insfile.ShelxError(r, 'WRONG NUMBER OF ATOM NAMES')
            for token in tokens:
                self._select(token, instruction, 0)     # (each name still has to be an atom)
            return (ResolvedInstruction(instruction, 0, (), part_links=self.part_links()),)
        if (instruction.keyword == 'DFIX' and instruction.suffix
                and instruction.suffix.isdigit() and int(instruction.suffix) != 0
                and any(s.residue == 0 for s in selectors)):
            # Observed in SHELXL: an odd total with _0 entries gives WRONG NUMBER OF
            # ATOM NAMES. The trailing _0 block is omitted only for ZERO_TAIL_SHAPES.
            if len(selectors) % 2:
                raise insfile.ShelxError(r, 'WRONG NUMBER OF ATOM NAMES')
            zeros = sum(s.residue == 0 for s in selectors)
            if (len(selectors)-zeros, zeros) not in ZERO_TAIL_SHAPES:
                raise insfile.ShelxError(r,
                    'Unverified _0 placement in numeric DFIX is not supported')
        results = []
        for residue in self.residues(instruction):
            selections = []
            ordered_atoms = []
            ambiguous_ends = []
            lacking, without_atoms = [], []
            left_out = as_without_names = all_residues = False
            i = 0
            while i < len(tokens):
                token = tokens[i]
                if token in ('>', '<'):
                    raise insfile.ShelxError(r, 'BAD ATOM RANGE')
                start = self._select(token, instruction, residue)
                if not start:
                    if _element_adp(token, instruction):
                        without_atoms.append(token)
                        i += 1          # no atom of the element: the other names stand
                        continue
                    self._note_absent(token, instruction, residue, lacking, without_atoms)
                    if (instruction.keyword in ('SADI', 'CHIV') and r.suffix and not r.suffix.isdigit()
                            and (i+1 >= len(tokens) or tokens[i+1] not in ('>', '<'))):
                        # a name that a residue of the class lacks: SADI loses the pair with it, CHIV the name
                        selections.append(())
                        i += 1
                        continue
                    left_out = True     # Missing class selector skips this whole residue.
                    break
                if (r.suffix and r.suffix.isdigit() and int(r.suffix) != 0
                        and parse_selector(token, r).residue == 0):
                    # Numeric commands validate explicit residue-zero names but
                    # omit the trailing block before pairing (observed shapes only).
                    i += 1
                    continue
                if i+1 < len(tokens) and tokens[i+1] in ('>', '<'):
                    if i+2 >= len(tokens):
                        raise insfile.ShelxError(r, 'BAD ATOM RANGE')
                    end = self._select(tokens[i+2], instruction, residue)
                    if not end:
                        left_out = True
                        break
                    ambiguous_ends.extend(token_ for token_, matched in ((token, start), (tokens[i+2], end))
                                          if len({ref.index for ref in matched}) > 1)
                    if instruction.keyword == 'SAME' and any(
                            ref.symmetry is not None for ref in (*start, *end)):
                        raise insfile.ShelxError(r, 'SAME range with EQIV is not supported')
                    if start[0].symmetry is not None:
                        if end[0].symmetry is None:
                            raise insfile.ShelxError(r,
                                'INCORRECT USE OF > OR < SYMBOLS IN '+instruction.keyword+' INSTRUCTION')
                        i += 3  # Both symmetry bounds select no atoms.
                        continue
                    if end[0].symmetry is not None:
                        selections.append(start)  # Only the ordinary start survives.
                        ordered_atoms.extend(start)
                        i += 3
                        continue
                    # Range bounds are positions in the complete file, not the
                    # subset of atoms in the current residue. Interior H are skipped.
                    step = 1 if tokens[i+1] == '>' else -1
                    expanded = {}
                    if instruction.keyword == 'SAME' and any(
                            len({ref.index for ref in matched}) > 1 for matched in (start, end)):
                        # (shelxl lines the atoms up in an order of its own then: docs/findings/same.md, the PARTs)
                        raise insfile.ShelxError(r, 'SAME with a range whose end is a name of several PARTs (%s) is not supported: '
                            'write the PART, as C1^%s' % (', '.join(
                                token_ for token_, matched in ((token, start), (tokens[i+2], end))
                                if len({ref.index for ref in matched}) > 1), 'a'))
                    # shelxl takes every atom from the first start to the last end in the file, whatever its PART (starts and
                    # ends in no PART or in one or two, with atoms of other PARTs between them: found with ISOR, SIMU, DELU,
                    # RIGU and EADP, docs/findings/owner-reports.md, and with SAME, docs/findings/same.md).  The atoms of one
                    # name are one selection.  `<` is only for SAME.
                    a, b = min(ref.index for ref in start), max(ref.index for ref in end)
                    if step < 0:
                        a, b = max(ref.index for ref in start), min(ref.index for ref in end)
                    if (b-a)*step < 0:
                        raise insfile.ShelxError(r, 'BAD ATOM RANGE')
                    for k in range(a, b+step, step):
                        atom = self.ins.atoms[k]
                        if insfile._is_hydrogen(atom) and k != a and (k != b or instruction.keyword in ('SAME', 'SIMU')):
                            continue        # (a hydrogen atom at the end of the range is left out by SAME and SIMU)
                        expanded.setdefault((atom.residue_number, atom.name.upper()), []).append(AtomRef(k, part=atom.part))
                    selections.extend(tuple(group) for group in expanded.values())
                    ordered_atoms.extend(sorted(
                        (ref for group in expanded.values() for ref in group),
                        key=lambda ref: step*ref.index))
                    i += 3
                else:
                    selections.append(start)
                    ordered_atoms.extend(start)
                    i += 1
            if left_out:
                # (the names after the one that leaves the residue out are looked at for the warning only)
                for token in tokens[i+1:]:
                    if token not in ('>', '<'):
                        self._note_absent(token, instruction, residue, lacking, without_atoms)
                selections, ordered_atoms = [], []
            else:
                # (elements alone that select no atom are as no names at all)
                as_without_names = bool(tokens) and not selections and all(
                    _element_adp(t, instruction) for t in tokens)
                left_out = bool(tokens) and not selections and not as_without_names
                if not left_out and (not tokens or as_without_names) and instruction.keyword in ALL_ATOMS_COMMANDS:
                    atoms, all_residues = self._unnamed(instruction, residue, as_without_names)
                    selections = [(AtomRef(a.index, part=a.part),) for a in atoms]
            result = ResolvedInstruction(instruction, residue, tuple(selections),
                                         tuple(ordered_atoms), tuple(ambiguous_ends), self.part_links(),
                                         left_out, tuple(lacking), tuple(without_atoms),
                                         as_without_names, all_residues)
            if instruction.keyword in PAIR_COMMANDS and not left_out:
                self._refuse_same_atom(result)  # (and an odd list, without a downstream adapter as well)
            results.append(result)
        return tuple(results)

    def _unnamed(self, instruction, residue, empty_elements=False):
        """(the atoms other than H and D that an instruction without atom names applies to, whether they are all
        atoms because residue n of `_n` has none).  CHIV: those of the residue (shelxl restrains nothing by it).
        DELU, SIMU, RIGU and ISOR: all atoms without a suffix and with _0, those of residue n with _n, or all
        atoms where residue n has none; with a class or `*` those of each residue."""
        suffix = instruction.suffix
        here = self.heavy_by_residue.get(residue, [])
        if instruction.keyword in ADP_COMMANDS:
            if empty_elements or not suffix or _zero_suffix(instruction):
                return self.heavy, False
            if suffix.isdigit() and not here:
                return self.heavy, True
        return here, False

    def _refuse_same_atom(self, result):
        for a, b in result.pairs:
            if a.index == b.index and a.symmetry == b.symmetry:
                atom = self.ins.atoms[a.index]
                name = listing.display_name(atom.name.upper(), atom.element, atom.residue_number,
                                            a.part if a.part > 0 else 0, a.symmetry)
                instruction = result.instruction
                keyword = 'DFIX' if instruction.keyword == 'DANG' else instruction.keyword
                error = insfile.ShelxError(instruction.record,
                    'DUPLICATE ATOMS %s IN %s INSTRUCTION' % (name, keyword))
                if number_unused(instruction):
                    # (SHELXL's words do not say why: two residues were written, and one is used for both)
                    numbered = list(dict.fromkeys(t for t in instruction.tokens
                                                  if t not in ('>', '<') and parse_selector(t).residue is not None))
                    if numbered:
                        error.messages.append(
                            'Warning: %s_%s: the residue numbers written on the names (%s%s) are not used on a line with '
                            'a class or *, as by SHELXL (line %d)' % (
                                instruction.keyword, instruction.suffix, ', '.join(numbered[:5]),
                                ', ...' if len(numbered) > 5 else '', instruction.record.first_line))
                raise error


# the first residue that SHELXL 2025/1 finds by _+ and _- when the residues have no chain ID
FIRST_RELATIVE_RESIDUE = 10


def relative_allowed(instruction):
    """Whether the names of the line may be `_+` or `_-` (a class or `*` suffix; SAME was not tried)."""
    return class_suffix(instruction) and instruction.keyword != 'SAME'


def relative_residue(sign, residue):
    """The residue that `_+` or `_-` of a line at `residue` names."""
    return residue + (1 if sign == '+' else -1)


def skipped_relative(ins):
    """[(instruction, residue numbers)] of the lines with `_+` or `_-` where SHELXL finds no atom only because the
    residue is numbered below 10, although an atom of the name is there."""
    resolver, out = None, []
    for instruction in read_instructions(ins):
        if not relative_allowed(instruction) or not any(
                re.search(r'_[+-]', t) for t in instruction.tokens):
            continue
        resolver = resolver or Resolver(ins)
        selectors = [parse_selector(t, instruction.record) for t in instruction.tokens if t not in ('>', '<')]
        numbers = set()
        for residue in resolver.residues(instruction):
            for s in selectors:
                if not isinstance(s.residue, str):
                    continue
                number = relative_residue(s.residue, residue)
                if 0 <= number < FIRST_RELATIVE_RESIDUE and resolver._found(s, number):
                    numbers.add(number)
        if numbers:
            out.append((instruction, tuple(sorted(numbers))))
    return out


def class_suffix(instruction):
    """Whether the suffix of the line is a class or `*`."""
    return bool(instruction.suffix) and not instruction.suffix.isdigit()


def number_unused(instruction):
    """Whether shelxl uses no residue number that is written on a name of the line (UNNUMBERED_COMMANDS)."""
    return instruction.keyword in UNNUMBERED_COMMANDS and class_suffix(instruction)


def _zero_suffix(instruction):
    return bool(instruction.suffix) and instruction.suffix.isdigit() and int(instruction.suffix) == 0


def _element_adp(token, instruction):
    """Whether `token` is `$El` on a DELU, SIMU, RIGU or ISOR without a class or `*`."""
    return (instruction.keyword in ADP_COMMANDS
            and not (instruction.suffix and not instruction.suffix.isdigit())
            and token not in ('>', '<') and parse_selector(token, instruction.record).name.startswith('$'))


def resolve_instructions(ins):
    """Entry point for the connectivity and native restraint compiler steps."""
    resolver = Resolver(ins)
    return tuple(result for instruction in read_instructions(ins)
                 for result in resolver.resolve(instruction))
