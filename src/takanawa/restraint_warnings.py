"""What is wrong with the restraint lines that shelxl takes without a word (spec §5, D-163).

takanawa gives shelxl's result for them and says which line does not do what it says: a name that a residue of a
class lacks, a residue number on a name that is not used (also on the lines of EADP, EXYZ, BIND, FREE, CONF, RTAB,
MPLA and HTAB), a line that restrains nothing, a restraint written twice, a line without atom names that applies to
more atoms than its suffix says.  At most one warning is made for a line.  A SIMU without atom names, which is a
usual form, gets a note that says how much it restrains instead.  The rules of what shelxl does with these lines
are in docs/findings/restraint-names.md.
"""
from __future__ import annotations

from collections import Counter

from . import listing, restraints
from .shelx import insfile
from .shelx import restraints as source

KEYWORDS = ('DFIX', 'DANG', 'SADI', 'SAME', 'FLAT', 'CHIV', 'DELU', 'SIMU', 'RIGU', 'ISOR')
# the commands of which shelxl counts a restraint once however often it is written; the others each time
COUNTED_ONCE = ('SADI', 'DELU', 'SIMU', 'RIGU', 'ISOR')
SHOWN = 5           # the names, residues or lines that a warning lists before it gives their number


def _listed(items):
    items = list(dict.fromkeys(items))
    if len(items) <= SHOWN:
        return ', '.join(items)
    return '%s, ... (%d in all)' % (', '.join(items[:SHOWN]), len(items))


def _residue_number(token):
    """The residue number written on a name, or None."""
    try:
        number = source.parse_selector(token).residue
    except insfile.ShelxError:      # (a word of a line of the geometry that is no name)
        return None
    return number if isinstance(number, int) else None


def _values(instruction):
    """The numbers of a line, with the ones it leaves out."""
    try:
        return instruction.parameters
    except insfile.ShelxError:      # (too many numbers on a line from which no restraint was made)
        return instruction.numbers


class _Lines:
    """The restraint lines of one model, read one after the other (`read`)."""

    def __init__(self, ins, model):
        self.ins, self.model = ins, model
        self.resolver = source.Resolver(ins)
        self.used = getattr(model, 'restraint_used', {})
        self.isotropic = getattr(model, 'restraint_isotropic', ())
        self.texts = {}             # what a line says -> its line number
        self.distances = {}         # written pair of DFIX and DANG -> line number
        self.centres = {}           # CHIV centre -> line number
        self.planes = {}            # atoms of a FLAT plane -> line number
        self.compiled = {}          # id of a record -> the FLAT planes or chiral volumes of the line
        for item in (*model.flat_restraints, *model.chiv_restraints):
            self.compiled.setdefault(id(item.record), []).append(item)
        self.ignored = {note.split()[3] for note in model.notes if note.startswith('** CHIV centre ')}

    def name(self, ref):
        atom = self.ins.atoms[ref.index]
        return listing.display_name(atom.name.upper(), atom.element, atom.residue_number,
                                    ref.part if ref.part > 0 else 0, ref.symmetry)

    def pair_name(self, pair):
        return '-'.join(self.name(ref) for ref in pair)

    def read(self, instruction):
        """(what is wrong with the line, the note of a SIMU without atom names or None)."""
        # (the names, residues and pairs that the line leaves out are noted by `expand`; nothing is resolved here)
        items = self.resolver.expand(instruction)
        resolved = [item for item in items if not item.left_out]
        keyword, record = instruction.keyword, instruction.record
        line = record.first_line
        said = (keyword, (instruction.suffix or '').upper(), _values(instruction),
                tuple(t.upper() for t in instruction.tokens))
        # (SAME takes the atoms that follow it: the same words at another place are another restraint)
        repeats = None if keyword == 'SAME' else self.texts.get(said)
        if keyword != 'SAME':
            self.texts.setdefault(said, line)

        parts = []
        missing, void = self.missing(instruction, items)
        parts.extend(missing)
        parts.extend(self.residue_numbers(instruction))
        everything = self.beyond_its_names(instruction, items)
        if everything:
            parts.append(everything)
        if keyword in source.PAIR_COMMANDS:
            parts.extend(self.not_paired(resolved))
        nothing = self.nothing(instruction, resolved)
        if nothing is not None:
            if not void:
                parts.append(nothing)
        elif repeats is not None:
            parts.append('it repeats line %d, and is counted %s, as by SHELXL'
                         % (repeats, 'once' if keyword in COUNTED_ONCE else 'again'))
        parts.extend(self.twice(instruction, resolved, repeats is not None))

        note = None
        if keyword == 'SIMU' and not instruction.tokens and nothing is None and repeats is None:
            pairs = self.used[id(record)]
            count = '%d pair%s of %d atoms' % (len(pairs), '' if len(pairs) == 1 else 's',
                                               len({ref.index for pair in pairs.values() for ref in pair}))
            if everything:
                parts[parts.index(everything)] = '%s (%s)' % (everything, count)
            else:
                note = 'SIMU%s without atom names (line %d): %s restrained' % (
                    '_' + instruction.suffix if instruction.suffix else '', line, count)
        return parts, note

    def missing(self, instruction, items):
        """([what a class or `*` line cannot find], whether that leaves the line nothing)."""
        suffix = instruction.suffix
        if not suffix or suffix.isdigit():
            return [], False
        if not self.resolver.residues(instruction):
            return ['there is no residue%s, and the line restrains nothing'
                    % ('' if suffix == '*' else ' of class ' + suffix.upper())], True
        elements = [t for item in items for t in item.elements_without_atoms]
        if elements:
            return ['%s selects no atom on a line with a class or *, and the line restrains nothing'
                    % _listed(elements)], True
        names = [name for item in items for name in item.lacking]
        if not names:
            return [], False
        count = len(set(names))
        atoms = 'there is no atom %s' % _listed(names) if count == 1 else 'there are no atoms %s' % _listed(names)
        it = 'it' if count == 1 else 'them'
        if instruction.keyword == 'SADI':
            return ['%s, and the pairs with %s are left out' % (atoms, it)], False
        if instruction.keyword == 'CHIV':
            return ['%s, and %s left out' % (atoms, 'it is' if count == 1 else 'they are')], False
        left = list(dict.fromkeys(str(item.residue) for item in items if item.left_out and item.lacking))
        text = '%s, and %s %s %s left out' % (atoms, 'residue' if len(left) == 1 else 'residues',
                                             _listed(left), 'is' if len(left) == 1 else 'are')
        return [text], False

    def beyond_its_names(self, instruction, items):
        """A DELU, SIMU, RIGU or ISOR whose suffix or elements do not select what they say: an element that no
        atom has, and the lines that apply to all atoms for that."""
        suffix = instruction.suffix
        if instruction.keyword not in source.ADP_COMMANDS or suffix and not suffix.isdigit():
            return None
        if instruction.tokens:
            empty = list(dict.fromkeys(t for item in items for t in item.elements_without_atoms))
            if not empty:
                return None
            text = '%s %s no atom' % (_listed(empty), 'selects' if len(empty) == 1 else 'select')
            if any(item.as_without_names for item in items):
                text += ', and the line applies to all atoms, as by SHELXL'
            return text
        if any(item.all_residues for item in items):
            return ('it has no atom names and residue %d has no atom other than H: it applies to all atoms, as by SHELXL'
                    % int(suffix))
        return None

    def residue_numbers(self, instruction):
        """The names with a residue number on a line with a class or `*`, where neither SHELXL nor takanawa uses it:
        the name is the atom of the residue that the line is at (docs/findings/restraint-names.md).  Nothing when the
        number is that of the one residue of the class, and for SAME, which uses the number."""
        if not source.number_unused(instruction):
            return []
        residues = self.resolver.residues(instruction)
        tokens = instruction.tokens[1:] if instruction.keyword == 'RTAB' else instruction.tokens   # (RTAB: not its code)
        names = [t for t in tokens
                 if t not in ('>', '<') and _residue_number(t) is not None
                 and residues not in ([], [_residue_number(t)])]
        if not names:
            return []
        one = len(set(names)) == 1
        return ['the residue number%s of %s %s not used on a line with a class or *, as by SHELXL'
                % ('' if one else 's', _listed(names), 'is' if one else 'are')]

    def unconstrained(self, instruction):
        """More of an EADP or EXYZ line whose residue numbers are not used: that no residue has two of its atoms, so
        that the line, which was to tie atoms of several residues together, ties nothing."""
        if instruction.keyword not in ('EADP', 'EXYZ') or any(
                len({ref.index for ref in item.atoms}) > 1 for item in self.resolver.resolve(instruction)):
            return []
        return ['no residue has two of the atoms of the line, and it constrains nothing']

    def side(self, selection):
        """One name of a pair: the atom, or the name alone when it is in several PARTs."""
        if len(selection) == 1:
            atom = self.ins.atoms[selection[0].index]
            return listing.display_name(atom.name.upper(), atom.element, atom.residue_number, selection[0].part,
                                        selection[0].symmetry)
        atom = self.ins.atoms[selection[0].index]
        return listing.display_name(atom.name.upper(), atom.element, atom.residue_number, 0, selection[0].symmetry)

    def not_paired(self, resolved):
        """The pairs of DFIX, DANG and SADI that are none as their atoms are in different PARTs."""
        names = list(dict.fromkeys('%s-%s' % (self.side(a), self.side(b)) for item in resolved for a, b in item.unpaired))
        if not names:
            return []
        if len(names) == 1:
            return ['%s is not restrained, as its two atoms are in different PARTs' % names[0]]
        return ['%s are not restrained, as the two atoms of each are in different PARTs' % _listed(names)]

    def nothing(self, instruction, resolved):
        """Why the line restrains nothing, or None when it restrains something."""
        keyword, record = instruction.keyword, instruction.record
        general = 'it restrains nothing'
        if keyword == 'CHIV' and not instruction.tokens:
            return 'it has no atom names and restrains nothing'
        if not resolved:            # (every residue is left out, or there is none)
            return general
        if keyword in ('DFIX', 'DANG'):
            return None if any(item.pairs for item in resolved) else general
        if keyword == 'SADI':
            keys = {restraints._written_pair_key(pair) for item in resolved for pair in item.pairs}
            return None if len(keys) > 1 else general + ', as it does not have two different distances'
        if keyword == 'FLAT':
            planes = self.compiled.get(id(record), ())
            return None if any(len(p.atoms) > 3 for p in planes) else general + ', as a plane needs four atoms or more'
        if keyword == 'CHIV':
            if self.compiled.get(id(record)):
                return None
            centres = [ref for item in resolved for ref in item.atoms]
            if centres and all(self.ins.atoms[ref.index].label in self.ignored for ref in centres):
                return None                 # (said already: CHIV centre ignored)
            return general
        if self.used.get(id(record)):       # SAME, DELU, SIMU, RIGU, ISOR
            return None
        if id(record) in self.isotropic:
            return general + ', as the atoms that it would restrain are isotropic'
        return general

    def twice(self, instruction, resolved, repeated):
        """The restraints of the line that are written more than once (with other lines for DFIX, DANG, FLAT
        and CHIV; in the line itself for SADI).  Nothing for a line that repeats another (`repeated`)."""
        keyword, record = instruction.keyword, instruction.record
        line = record.first_line

        def written(refs):
            """The atoms of a restraint."""
            return tuple(sorted((ref.index, -1 if ref.symmetry is None else ref.symmetry) for ref in refs))

        parts = []
        if keyword == 'SADI':
            keys, first, again = set(), {}, {}
            for item in resolved:
                here = set()
                for pair in item.pairs:
                    key = restraints._written_pair_key(pair)
                    keys.add(key)
                    first.setdefault(key, self.pair_name(pair))
                    if written(pair) in here:
                        again[key] = None
                    here.add(written(pair))
            if again and len(keys) > 1:
                one = len(again) == 1
                parts.append('the pair%s %s %s named more than once, and %s once, as by SHELXL'
                             % ('' if one else 's', _listed([first[k] for k in again]), 'is' if one else 'are',
                                'it counts' if one else 'each counts'))
        elif keyword in ('DFIX', 'DANG'):
            here, again, before = {}, [], {}
            for item in resolved:
                seen = set()
                for pair in item.pairs:
                    key = restraints._written_pair_key(pair)
                    if written(pair) in seen:
                        again.append(self.pair_name(pair))
                    elif key not in here and key in self.distances:
                        before.setdefault(self.distances[key], []).append(self.pair_name(pair))
                    seen.add(written(pair))
                    here[key] = None
            for key in here:
                self.distances.setdefault(key, line)
            if not repeated:
                if again:
                    parts.append('it names %s more than once, and each time counts, as by SHELXL' % _listed(again))
                if before:
                    parts.append('%s %s restrained by line %s as well, and each restraint counts, as by SHELXL' % (
                        _listed([n for names in before.values() for n in names]),
                        'is' if sum(map(len, before.values())) == 1 else 'are', _listed(map(str, before))))
        elif keyword in ('FLAT', 'CHIV'):
            again, before = [], {}
            for item in resolved:
                counts = Counter(written((ref,)) for ref in item.atoms)
                again.extend(self.name(ref) for ref in item.atoms if counts[written((ref,))] > 1)
            for item in self.compiled.get(id(record), ()):
                if keyword == 'CHIV':
                    table, key, name = self.centres, item.atoms[0].index, self.name(item.atoms[0])
                else:
                    if len(item.atoms) < 4:
                        continue        # (a plane that restrains nothing is not written twice)
                    table = self.planes
                    key = tuple(sorted((ref.index, ref.symmetry or 0) for ref in item.atoms))
                    name = 'the plane of %s%s' % (' '.join(self.name(ref) for ref in item.atoms[:4]),
                                                  ' ...' if len(item.atoms) > 4 else '')
                if table.setdefault(key, line) != line:
                    before.setdefault(table[key], []).append(name)
            if not repeated:
                if again:
                    parts.append('it names %s more than once%s' % (
                        _listed(again), ', and each time counts, as by SHELXL' if keyword == 'CHIV' else ''))
                if before:
                    names = [n for names in before.values() for n in names]
                    parts.append('%s %s restrained by line %s as well, and each restraint counts, as by SHELXL' % (
                        _listed(names), 'is' if len(set(names)) == 1 else 'are', _listed(map(str, before))))
        return parts


def messages(ins, model):
    """(warnings, notes): the lines of takanawa's own about the restraint lines of `ins`, whose restraints
    `model` holds (`build.build`)."""
    lines = _Lines(ins, model)
    found, notes = {}, []
    for instruction in source.read_instructions(ins, source.UNNUMBERED_COMMANDS | set(KEYWORDS)):
        if instruction.keyword in KEYWORDS:
            parts, note = lines.read(instruction)
        else:               # (the lines that restrain nothing of their own: only the residue numbers)
            parts, note = lines.residue_numbers(instruction), None
            if parts:
                parts.extend(lines.unconstrained(instruction))
        if note:
            notes.append(note)
        if parts:
            name = instruction.keyword + ('_' + instruction.suffix if instruction.suffix else '')
            text = '; '.join(parts)
            if text.startswith('it '):
                text = text[3:]
            found.setdefault('%s: %s' % (name, text), []).append(instruction.record.first_line)
    warnings = ['Warning: %s (line%s %s)' % (text, '' if len(at) == 1 else 's', _listed(map(str, at)))
                for text, at in found.items()]
    return warnings, notes
