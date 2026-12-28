"""EADP and EXYZ: atoms that share their displacement parameters or their coordinates.

SHELXL's rules, as docs/findings/eadp-exyz.md has them from its output:

- the names are read as those of the restraint instructions are (shelx/restraints.py): an
  atom name, `_n`, `_LIG` and `_*` for residues, `A > B` for a range, `^a` for a PART; a name
  that more than one PART has stands for all of them; no name, a single atom and a repeated
  name make no group; a number is `WRONG NUMBER OF NUMERICAL PARAMETERS`; `<` is
  `< NOT ALLOWED HERE`; an element name (`$C`) is `$C NOT ALLOWED HERE`; a name that is not
  there is `No match for ... in EADP`; a symmetry equivalent (`C2_$1`) does nothing in EADP and
  stops EXYZ for good, so takanawa refuses both; the interior hydrogen atoms of a range are left
  out, as for the restraints;
- the lists of all the EADP instructions are merged where they share an atom (EADP C1 C2 and
  EADP C2 C3 make one group of three); EXYZ is merged the same way, apart from EADP;
- the first atom of a group *in the order of the file*, not in the order of the instruction,
  gives the group its parameters: the values and, for the U of EADP, their codes (a free value,
  a fixed one, a free variable).  The codes of the other atoms are dropped, and a free variable
  that only they used is no longer used (it is counted as an unused parameter);
- an isotropic atom and an anisotropic one in one EADP group stop the run
  (`MIXED ISOTROPIC/ANISOTROPIC EADP INVOLVING name`).

`apply` does this once, when the .ins is resolved: the other atoms of a group are given the
codes of the first one, so the rest of takanawa (the model, the .res, the checks) sees the
parameters the group really has, and `ins.shared_u` and `ins.shared_sites` keep the groups
(the atom with the lowest index first) for the constraints.  Whatever is not verified is left
to `policy.check` and to the model builder, which refuse it.

An atom on a special position needs no rule of its own (docs/findings/eadp-special.md): the
first atom of a group gives the others its parameters, with the constraints that its own site
puts on them (U22 = U11, U13 = 0 ...), and the constraints of the sites of the other atoms on U
are not applied, whether or not their symmetry allows the values.  The atoms of an EXYZ group may be written at
different positions, special ones too: all go to the place of the first atom, and the sof 11 of an atom is that of
where it is written (the model builder reads `ins.shared_sites_written`).
"""

from __future__ import annotations

from . import insfile

SHARED_COMMANDS = ("EADP", "EXYZ")


def _merged(groups):
    """Lists of atom indices merged wherever two of them share an atom; each result is a sorted
    tuple of at least two atoms, in the order of the first atom of each group."""
    parent = {}

    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    for group in groups:
        for i in group:
            parent.setdefault(i, i)
        for i in group[1:]:
            parent[find(i)] = find(group[0])
    merged = {}
    for i in sorted(parent):
        merged.setdefault(find(i), []).append(i)
    return [tuple(v) for v in sorted(merged.values()) if len(v) > 1]


def _members(instruction, resolver):
    """The lists of atoms (indices, each once) the instruction stands for: one per residue."""
    record = instruction.record
    if instruction.numbers:
        raise insfile.ShelxError(record, "WRONG NUMBER OF NUMERICAL PARAMETERS")
    for token in instruction.tokens:
        if token.startswith("$"):
            # an element selector ($C): SHELXL does not allow it here
            raise insfile.ShelxError(record, "%s NOT ALLOWED HERE" % token)
        if token.upper().split("_")[0] == "LAST":
            raise insfile.ShelxError(
                record, "takanawa does not read LAST in %s (line %d); the form is not verified"
                % (instruction.keyword, record.first_line))
    out = []
    for resolved in resolver.resolve(instruction):
        for ref in resolved.atoms:
            if ref.operation != "x,y,z" or ref.symmetry is not None:
                raise insfile.ShelxError(
                    record, "takanawa does not read a symmetry equivalent atom in %s "
                    "(line %d)" % (instruction.keyword, record.first_line))
        indices = list(dict.fromkeys(ref.index for ref in resolved.atoms))
        if indices:
            out.append(indices)
    return out


def apply(ins):
    """Resolve the EADP and EXYZ instructions of `ins` (insfile.InsFile) and give each group's
    atoms the parameters of the first of them."""
    from . import lexer, restraints

    ins.shared_u, ins.shared_sites, ins.shared_refused = [], [], []
    ins.shared_sites_written = {}
    if not any(r.kind == lexer.INSTRUCTION and r.keyword in SHARED_COMMANDS
               and id(r) in ins.residue_at for r in ins.records):
        return                  # nothing to read: an .ins without them is read as it always was
    instructions = restraints.read_instructions(ins, SHARED_COMMANDS)
    if not instructions:
        return
    resolver = restraints.Resolver(ins)
    found = {"EADP": [], "EXYZ": []}
    for instruction in instructions:
        found[instruction.keyword].extend(_members(instruction, resolver))
    ins.shared_u = _merged(found["EADP"])
    ins.shared_sites = _merged(found["EXYZ"])
    atoms = ins.atoms
    # checked before anything is set aside: a riding U with an anisotropic parent stops here with
    # the same message as in SHELXL
    for group in ins.shared_u:
        first = atoms[group[0]]
        for i in group[1:]:
            if atoms[i].is_isotropic != first.is_isotropic:
                raise insfile.ShelxError(
                    atoms[i].record, "MIXED ISOTROPIC/ANISOTROPIC EADP INVOLVING %s"
                    % insfile.display_name(atoms[i]))
    # a U that is not verified: the group is kept apart, untouched, for policy.check to refuse
    refused = [g for g in ins.shared_u if any(_unverified_u(atoms[i]) for i in g)]
    ins.shared_refused = [("EADP", g) for g in refused]
    ins.shared_u = [g for g in ins.shared_u if g not in refused]
    # fixed or free-variable coordinates are not verified either
    refused = [g for g in ins.shared_sites if any(c.kind != "free" for i in g for c in atoms[i].site)]
    ins.shared_refused += [("EXYZ", g) for g in refused]
    ins.shared_sites = [g for g in ins.shared_sites if g not in refused]
    for group in ins.shared_u:
        first = atoms[group[0]]
        for i in group[1:]:
            atoms[i].u = first.u
    for group in ins.shared_sites:
        first = atoms[group[0]]
        # where each atom was written: SHELXL works out its special position from that
        # (the model builder, docs/findings/eadp-special.md)
        for i in group:
            ins.shared_sites_written[i] = tuple(c.written for c in atoms[i].site)
        for i in group[1:]:
            atoms[i].site = first.site


def _unverified_u(atom):
    """A U that a group cannot take from its first atom as verified (policy refuses the group):
    a riding U (U = -T), and a U written with a negative free variable (-31.0).  Alone such a U is a
    fixed value (20-1); if the first atom of a group has one, SHELXL refines the free variable
    (docs/findings/eadp-exyz.md).  Checked on every atom, before the codes of the others are dropped."""
    return atom.riding_u_factor is not None or any(c.kind == "fv_minus_1" for c in atom.u)
