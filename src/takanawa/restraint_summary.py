"""SHELXL's first `Summary of restraints for` (MORE 2 and more; step L-6e, docs/findings/listing-diagnostics.md,
section 2.3): the restraints that were read, in the blocks of their kinds, before the first cycle.

The blocks come in the order DFIX and DANG, SAME and SADI, FLAT, CHIV, DELU, SIMU, ISOR, RIGU, with SUMP before them
all; the blank lines before a block are 1, 2 in front of CHIV and SIMU.  The pairs of the DFIX and DANG are in lines of
a target and a sigma, those of SAME and SADI one line for the distances of a group, those of DELU, SIMU and RIGU in lines
of a sigma, filled to 12 less the length of the longest name in the line (found for 94 % of the groups of SHELXL's past
listings; the rule of the line length was not found, so a block with a line that is filled is named)."""

from __future__ import annotations

from . import listing

HEADING = " Summary of restraints for  %s"
HEADING_WIDTH = 103
FILL = 12                   # pairs in a line: FILL less the length of the longest name of the line
UNVERIFIED_FILL = ("Warning: Summary of restraints: the lines of the pairs of the %s block are filled to a count that "
                   "SHELXL's own rule was not found for (found for 94 %% of its groups); the line breaks may differ")
# forms that are written but were not observed in SHELXL's listings (findings/listing-diagnostics.md, sections 2.3, 9
# and 13): the lower limit of a negative DFIX as a negative target, a target given by a free variable
UNVERIFIED_FORM = ("Warning: Summary of restraints: %s are written in a form that was not observed in SHELXL's "
                   "listings and may differ")
NEGATIVE_DFIX = "the lower limits of the negative DFIX targets (written as negative targets)"
FVAR_TARGET = "the targets given by a free variable (DFIX, DANG and CHIV; written as the value of the free variable)"
BLOCKS = (
    ("DFIX", "Distance, sigma and atom pairs for DFIX and DANG"),
    ("SAME", "Sigma and equivalent (non)bonds for SAME, SADI and NCSY"),
    ("FLAT", "Sigma and atoms for FLAT"),
    ("CHIV", "Atom, chiral volume, sigma and bonded atoms for CHIV"),
    ("DELU", "Sigma and atom pairs for rigid bond (DELU) restraints"),
    ("SIMU", "Sigma and atom pairs for similar-Uij (SIMU) restraints"),
    ("ISOR", "Sigma and atoms for isotropic restraints (ISOR)"),
    ("RIGU", "Sigma and atom pairs for rigid perpendicular motion (RIGU) restraints"),
)
SUMP_HEADING = " c, sigma, c1, #fv1, c2, #fv2, ... for SUMP:  c = c1*fv1 + c2*fv2 + ..."
BLANKS_BEFORE = {"CHIV": 2, "SIMU": 2}


def _pair(pair, ins):
    return " - ".join(listing.restraint_atom(ref, ins) for ref in pair)


def _fill(items, head):
    """The lines of `items` ((text, [name lengths]) each) after `head`, with as many items as the longest name so
    far leaves room for; returns (lines, whether any line was filled)."""
    lines, current, names, filled = [], [], 0, False
    for text, lengths in items:
        room = FILL - max([names] + lengths)
        if current and len(current) >= room:
            lines.append(head + "   ".join(current))
            current, names, filled = [], 0, True
        current.append(text)
        names = max([names] + lengths)
    if current:
        lines.append(head + "   ".join(current))
    return lines, filled


def _pair_items(pairs, ins):
    return [(_pair(p, ins), [len(listing.restraint_atom(r, ins)) for r in p]) for p in pairs]


def _variables(ins):
    """The free variables of the .ins by their numbers (FVAR 1 is the scale factor), as `Target.value` takes them."""
    return {number: value for number, value in enumerate(ins.fvar, 1)}


def distance_lines(model, ins):
    fvar = _variables(ins)
    rows = sorted(((-d.target.value(fvar) if d.lower_bound else d.target.value(fvar), d.sigma, d)
                   for d in model.distance_restraints), key=lambda t: (t[0], t[1]))
    lines, filled, k = [], False, 0
    while k < len(rows):
        key = rows[k][:2]
        group = []
        while k < len(rows) and rows[k][:2] == key:
            group.append(rows[k][2].atoms)
            k += 1
        text, f = _fill(_pair_items(group, ins), "%11.4f%7.3f   " % key)
        lines += text
        filled |= f
    return lines, filled


def equivalent_lines(model, ins):
    """The groups of equal distances, in the order of shelxl: with a SAME, that of the groups it displays (`display_group`)."""
    lines, filled = [], False
    groups = [group for group in model.sadi_restraints if len(group.pairs) > 1]
    for group in sorted(groups, key=lambda group: group.display_group or 0):
        indices = group.display_indices or tuple(range(len(group.pairs)))
        pairs = group.display_pairs or group.pairs
        ordered = [pairs[i] for i in sorted(range(len(pairs)), key=lambda i: indices[i])]
        text, f = _fill(_pair_items(ordered, ins), "%9.4f   " % group.sigma)
        lines += text
        filled |= f
    return lines, filled


def flat_lines(model, ins):
    return ["%9.4f   %s" % (f.sigma, " ".join(listing.restraint_atom(r, ins) for r in f.atoms))
            for f in model.flat_restraints], False


def chiv_lines(model, ins):
    out, fvar = [], _variables(ins)
    for c in model.chiv_restraints:
        centre, *others = c.atoms
        out.append(" %-5s%7.4f  %6.4f  %s" % (listing.restraint_atom(centre, ins), c.target.value(fvar),
                                             c.sigma, "  ".join(listing.restraint_atom(r, ins) for r in others)))
    return out, False


def _by_sigma(restraints):
    groups = {}
    for r in restraints:
        groups.setdefault(r.sigma, []).append(r.atoms)
    return sorted(groups.items())


def adp_pair_lines(restraints, ins, order=None):
    lines, filled = [], False
    for sigma, pairs in _by_sigma(restraints):
        if order:
            ranked = sorted(range(len(pairs)),
                            key=lambda i: order.get(tuple(r.index for r in pairs[i]), len(order)))
            pairs = [pairs[i] for i in ranked]
        text, f = _fill(_pair_items(pairs, ins), "%9.4f   " % sigma)
        lines += text
        filled |= f
    return lines, filled


def isotropic_lines(restraints, ins):
    groups = {}
    for r in restraints:
        groups.setdefault(r.sigma, []).extend(r.atoms)
    return ["%9.4f    %s" % (sigma, "  ".join(listing.restraint_atom(r, ins) for r in atoms))
            for sigma, atoms in sorted(groups.items())], False


def sump_lines(model, ins):
    out = []
    for s in model.sump_restraints:
        terms = "".join("%12.5f%5.0f." % (coefficient, variable) for coefficient, variable in s.terms)
        out.append("%10.5f%10.5f%s" % (s.target, s.sigma, terms))
    return out


def summary(model, ins, order=None):
    """([(blank lines before, line)], [warnings]) of the first Summary of restraints: the heading, each block with the
    blank lines before it, the lines of its rows.  The caller writes the lines and leaves the blank lines that follow
    to the next section."""
    order = order or {}
    simu = [r for r in model.similar_adp_restraints if r.kind == "SIMU"]
    isor = [r for r in model.similar_adp_restraints if r.kind == "ISOR"]
    blocks = {
        "DFIX": distance_lines(model, ins),
        "SAME": equivalent_lines(model, ins),
        "FLAT": flat_lines(model, ins),
        "CHIV": chiv_lines(model, ins),
        "DELU": adp_pair_lines(model.delu_restraints, ins, order.get("DELU")),
        "SIMU": adp_pair_lines(simu, ins, order.get("SIMU")),
        "ISOR": isotropic_lines(isor, ins),
        "RIGU": adp_pair_lines(model.rigu_restraints, ins, order.get("RIGU")),
    }
    lines, warnings = [(0, (HEADING % ins.title).ljust(HEADING_WIDTH))], []
    sump = sump_lines(model, ins)
    if sump:
        lines.append((1, SUMP_HEADING))
        lines += [(0, line) for line in sump]
    for key, heading in BLOCKS:
        rows, filled = blocks[key]
        if not rows:
            continue
        lines.append((BLANKS_BEFORE.get(key, 1), " " + heading))
        lines += [(0, line) for line in rows]
        if filled:
            warnings.append(UNVERIFIED_FILL % key)
    if any(d.lower_bound for d in model.distance_restraints):
        warnings.append(UNVERIFIED_FORM % NEGATIVE_DFIX)
    if any(r.target.variable is not None for r in (*model.distance_restraints, *model.chiv_restraints)):
        warnings.append(UNVERIFIED_FORM % FVAR_TARGET)
    return lines, warnings
