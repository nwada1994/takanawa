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

from . import insfile, lexer

COMMANDS = frozenset('DFIX DANG SADI FLAT CHIV DELU SIMU RIGU ISOR SAME SUMP BUMP XNPD'.split())
PAIR_COMMANDS = frozenset(('DFIX', 'DANG', 'SADI'))
ADP_COMMANDS = frozenset(('DELU', 'SIMU', 'RIGU', 'ISOR'))
ALL_ATOMS_COMMANDS = ADP_COMMANDS | {'CHIV'}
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

    @property
    def atoms(self):
        return tuple(ref for selected in self.selections for ref in selected)

    @property
    def atom_groups(self):
        """Ordered lists for each signed PART, sharing PART-zero atoms.

        List restraints such as FLAT consume these groups separately. Pair
        restraints instead use the logical selector positions in ``pairs``.
        ``atoms`` contains each selected site once; shared sites occur once in
        each applicable group here.
        """
        atoms = self.ordered_atoms or self.atoms
        parts = tuple(dict.fromkeys(a.part for a in atoms if a.part))
        if not parts:
            return (atoms,)
        return tuple(tuple(a for a in atoms if a.part in (0, part))
                     for part in parts)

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
        return tuple((a, b) for i in range(0, len(self.selections), 2)
                     for a, b in product(self.selections[i], self.selections[i+1])
                     if compatible_parts(a, b))


def compatible_parts(a, b):
    """Explicit geometric restraints require equal signed PARTs, or PART zero."""
    return not a.part or not b.part or a.part == b.part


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
        for a in ins.atoms:
            self.by_name.setdefault((a.residue_number, a.name.upper()), []).append(a)

    def _select(self, token, instruction, residue):
        s = parse_selector(token, instruction.record)
        if isinstance(s.residue, str):
            # Experiments do not reproduce the manual's relative-residue behavior.
            # Never silently reinterpret _+ as a successfully resolved _n.
            raise insfile.ShelxError(instruction.record,
                'INCORRECT USE OF + OR - SYMBOLS IN '+instruction.keyword+' INSTRUCTION')
        class_zero = (s.residue == 0 and instruction.suffix
                      and not instruction.suffix.isdigit())
        number = residue if s.residue is None or class_zero else s.residue
        if s.name == 'LAST':
            selected = self.ins.atoms[-1:]
        elif s.name.startswith('$'):
            selected = [a for a in self.ins.atoms if a.residue_number == number
                        and a.element.upper() == s.name[1:]]
        else:
            selected = self.by_name.get((number, s.name), [])
        if s.part is not None:
            selected = [a for a in selected if abs(a.part) == s.part]
        if not selected:
            if (instruction.suffix and not instruction.suffix.isdigit()
                    and (s.residue is None or class_zero)):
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

    def resolve(self, instruction):
        r, tokens = instruction.record, instruction.tokens
        if tokens and instruction.keyword in ('BUMP', 'XNPD', 'SUMP'):
            raise insfile.ShelxError(r, 'ATOM NAMES NOT ALLOWED')
        selectors = [parse_selector(t, r) for t in tokens if t not in ('>', '<')]
        if (instruction.keyword == 'DFIX' and instruction.suffix
                and not instruction.suffix.isdigit() and instruction.suffix != '*'
                and any(s.symmetry is not None for s in selectors)):
            raise insfile.ShelxError(r, 'EQIV references with a DFIX class suffix are not supported')
        if (instruction.suffix and any(s.residue == 0 for s in selectors)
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
        if '<' in tokens and instruction.keyword != 'SAME':
            raise insfile.ShelxError(r, '< NOT ALLOWED HERE')
        if '>' in tokens and instruction.keyword == 'CHIV':
            # shelxl stops on a range in CHIV (INCORRECT USE OF > OR < SYMBOLS IN CHIV INSTRUCTION, with and without PART)
            raise insfile.ShelxError(r, 'INCORRECT USE OF > OR < SYMBOLS IN CHIV INSTRUCTION')
        if any(re.search(r'_(?:\+|\-)(?:_|$)', t) for t in tokens):
            # Only the observed two-name DFIX form is supported. Do not extend
            # its silent class/+ result to other commands, ranges or selectors.
            bounded = (instruction.keyword == 'DFIX' and len(tokens) == 2
                       and re.fullmatch(r'[A-Za-z][A-Za-z0-9]*', tokens[0])
                       and re.fullmatch(r'[A-Za-z][A-Za-z0-9]*_[+-]', tokens[1]))
            if (bounded and r.suffix and not r.suffix.isdigit()
                    and tokens[1].endswith('_+')):
                return ()
            if bounded and r.suffix and r.suffix.isdigit():
                raise insfile.ShelxError(r, 'ODD NUMBER OF ENTRIES FOR '+r.keyword+'_'+r.suffix)
            raise insfile.ShelxError(r,
                'INCORRECT USE OF + OR - SYMBOLS IN '+instruction.keyword+' INSTRUCTION')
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
        residues = insfile.residues_of(self.ins, r) if r.suffix else [0]
        if r.suffix == '*':
            residues = [n for n in residues if n != 0]
        for residue in residues:
            selections = []
            ordered_atoms = []
            ambiguous_ends = []
            i = 0
            while i < len(tokens):
                token = tokens[i]
                if token in ('>', '<'):
                    raise insfile.ShelxError(r, 'BAD ATOM RANGE')
                start = self._select(token, instruction, residue)
                if not start:
                    break  # Missing class selector skips this whole residue.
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
                        break
                    if instruction.keyword == 'CONN':
                        # CONN takes the first atom of a name that is in several PARTs, for each end of a range as well
                        start, end = start[:1], end[:1]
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
                    if instruction.keyword != 'SAME':
                        # shelxl takes every atom from the first start to the last end in the file, whatever its PART
                        # (starts and ends in no PART or in one or two, with atoms of other PARTs between them: found
                        # with ISOR, SIMU, DELU, RIGU and EADP, docs/findings/owner-reports.md).  `<` is only for SAME.
                        a, b = min(ref.index for ref in start), max(ref.index for ref in end)
                        if b < a:
                            raise insfile.ShelxError(r, 'BAD ATOM RANGE')
                        for k in range(a, b+1):
                            atom = self.ins.atoms[k]
                            if k not in (a, b) and insfile._is_hydrogen(atom):
                                continue
                            group = expanded.setdefault((atom.residue_number, atom.name.upper()), [])
                            group.append(AtomRef(k, part=atom.part))
                    # Each compatible pair bounds its own PART sequence. Merge
                    # equal logical names, retaining each site exactly once.
                    for first, last in (product(start, end) if instruction.keyword == 'SAME' else ()):
                        a, b = first.index, last.index
                        if (b-a)*step < 0:
                            raise insfile.ShelxError(r, 'BAD ATOM RANGE')
                        # Filtering a range by its endpoints can otherwise hide
                        # a second PART before SAME checks its correspondence.
                        parts = {self.ins.atoms[k].part for k in range(a, b+step, step)
                                 if not insfile._is_hydrogen(self.ins.atoms[k])
                                 and self.ins.atoms[k].part}
                        if len(parts) > 1:
                            raise insfile.ShelxError(r,
                                'SAME across disorder parts is not supported')
                        if not compatible_parts(first, last):
                            # never drop a SAME range for its ends: a start and an end in PART n and -n or in two PARTs
                            raise insfile.ShelxError(r, 'SAME across disorder parts is not supported')
                        for k in range(a, b+step, step):
                            atom = self.ins.atoms[k]
                            ref = AtomRef(k, part=atom.part)
                            if (k not in (a, b) and insfile._is_hydrogen(atom)
                                    or not compatible_parts(first, ref)
                                    or not compatible_parts(last, ref)):
                                continue
                            key = (atom.residue_number, atom.name.upper())
                            group = expanded.setdefault(key, [])
                            if ref not in group:
                                group.append(ref)
                    selections.extend(tuple(group) for group in expanded.values())
                    ordered_atoms.extend(sorted(
                        (ref for group in expanded.values() for ref in group),
                        key=lambda ref: step*ref.index))
                    i += 3
                else:
                    selections.append(start)
                    ordered_atoms.extend(start)
                    i += 1
            else:
                if tokens and not selections:
                    continue
                if not tokens and instruction.keyword in ALL_ATOMS_COMMANDS:
                    selections = [(AtomRef(a.index, part=a.part),) for a in self.ins.atoms
                        if (a.residue_number == residue or
                            instruction.keyword in ADP_COMMANDS and not instruction.suffix)
                        and not insfile._is_hydrogen(a)]
                result = ResolvedInstruction(instruction, residue, tuple(selections),
                                             tuple(ordered_atoms), tuple(ambiguous_ends))
                if instruction.keyword in PAIR_COMMANDS:
                    result.pairs  # Reject odd lists even without a downstream adapter.
                results.append(result)
        return tuple(results)


def resolve_instructions(ins):
    """Entry point for the connectivity and native restraint compiler steps."""
    resolver = Resolver(ins)
    return tuple(result for instruction in read_instructions(ins)
                 for result in resolver.resolve(instruction))
