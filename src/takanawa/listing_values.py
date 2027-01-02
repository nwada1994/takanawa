"""The values of the name.lst sections that need only the model, not the cycles (step L-6a,
docs/findings/listing-format.md): the MORE level, whether the model makes H atoms by AFIX, the table
of the default X-H distances, the constraints of the atoms on special positions, the cell contents
and the occupancy sums, and the symmetry operators that only a restraint uses."""

from __future__ import annotations

from fractions import Fraction
from types import SimpleNamespace

from . import fcf, listing
from .shelx import hfix, insfile, restraints as source
from .shelx.restraints import IDENTITY

MORE_DEFAULT = 1.0


def more_level(ins):
    """The number of the last MORE instruction before HKLF, 1 (SHELXL's default) when there is none."""
    after = {id(r) for r in ins.after_hklf}
    level = MORE_DEFAULT
    for record in ins.by_keyword("MORE"):
        if id(record) in after:
            continue
        try:
            level = float(record.words[0].replace("D", "E").replace("d", "e")) if record.words else 0.0
        except ValueError:
            level = float("nan")
    return level


def level_of(more):
    """The level of MORE that every section of name.lst follows (step L-6r, docs/findings/output-review.md,
    section 2): the integer part of its absolute value (SHELXL read MORE 2.5 as 2, and MORE -1 and -2 write the
    sections that MORE 1 and 2 write: the parameter and correlation tables, the idealized hydrogen atoms, the
    contents of the cell), and 1 for a MORE that is no number (the listings are written as for MORE 1 and the
    warnings of the reflection sections and of the parameter table name it).  Every condition of a section that
    depends on MORE reads this one level; `more_level` reads the instruction, the tables of the restraints
    (`restraint_table_level`) and the warnings that name the value read the number as it is written."""
    if more != more or more in (float("inf"), float("-inf")):
        return 1
    return abs(int(more))


def listing_level(ins):
    """`level_of` the MORE of the .ins (1 without one; `ins` None: 1)."""
    return level_of(more_level(ins) if ins is not None else MORE_DEFAULT)


def most_disagreeable_rows(level):
    """The rows of the table of the most disagreeable reflections: 99 with MORE 2 and more (and -2), 50 below that
    (the number of reflections when there are fewer).  Counted in 14414 of the 14434 saved listings of SHELXL with the
    table (MORE 2, 2.5, 3, 3.5, 4, 5, -2: 99 rows in all 4622, none other; MORE 1, 1.5, -1 and none: 50).  Of the other
    20, 3 were looked at (a row marked with a star was not counted) and 17 were not looked at (step L-6r,
    docs/findings/output-review.md, section 12.1)."""
    return 99 if level >= 2 else 50


# L.S. 0 keeps the overall scale factor of the input, which is not the scale of the least squares: R1, wR2 and GooF take
# the former, the table of the most disagreeable reflections and the analysis of variance the latter.  SHELXL's saved
# listings with a converged osf (the two k within 0.43 %) agree with takanawa's tables; the probe with an osf of 2.0 or
# 0.5 does not (docs/findings/ls0-and-sigma0.md).  Between them the difference is named from 0.5 %, just above the
# 0.43 % that the saved listings agree within; 0.43 to 0.5 % is not seen either way (step L-6r, review 1)
OSF_SCALES_DIFFER = 0.005
TWO_SCALES_WARNING = ("Warning: L.S. 0 keeps the overall scale factor of the input (%.5f); the scale of the least squares "
                      "differs from it by %+.1f %% in k, and the table of the most disagreeable reflections and the "
                      "analysis of variance take that scale where R1, wR2 and GooF take the input's: they may differ "
                      "from SHELXL's by more than the digits written")


def scales_differ(k_res, k_least_squares):
    """Whether the scale of the osf of the input and the scale of the least squares differ enough to be named."""
    return abs(k_res / k_least_squares - 1.0) >= OSF_SCALES_DIFFER


# the MORE values whose restraint tables were compared with SHELXL on a selection with rows below and above the
# threshold of the table
RESTRAINT_TABLE_CHECKED = (-2, -1, 0, 1, 1.5, 2, 2.5, 3, 3.5, 4, 5)


def restraint_table_level(more):
    """(level, unverified) of the tables of the restraints for the MORE as it is written: 3 where every row is
    listed (MORE 3 and more; also any value that was not compared, so that no row is left out), 0 for MORE 0, 1
    below that.  `unverified` is True for a value that was not compared (`RESTRAINT_TABLE_CHECKED`), which the
    table names."""
    unverified = more not in RESTRAINT_TABLE_CHECKED
    if unverified or more in (3, 3.5, 4, 5):
        return 3, unverified
    return (0 if more == 0 else 1), unverified


def conjugate_gradient(ins):
    """True when the last of the L.S. and CGLS instructions before HKLF is CGLS: SHELXL solves by conjugate
    gradients then, and its listing has no parameter table, no correlations and no esds under the atoms
    (docs/findings/listing-atoms.md); takanawa solves by conjugate gradients too (cg.py, spec §5)."""
    after = {id(r) for r in ins.after_hklf}
    last = [r.keyword for r in ins.records if r.keyword in ("L.S.", "CGLS") and id(r) not in after]
    return bool(last) and last[-1] == "CGLS"


# the figures of the conjugate gradient line of a CGLS cycle that takanawa solves with the full matrix (linear constraints,
# double precision, no C++ kernel): SHELXL writes the iterations of its conjugate gradients (1 to 55 in the listings seen),
# the ratio of residuals that they reach (0.00000 or 0.00001) and the memory of its sparse matrix; takanawa writes 1,
# 0.00000 and 0 there
CG_ITERATIONS = 1
CG_RATIO_OF_RESIDUALS = 0.0
CG_MEMORY = 0


def esds_solved(ins):
    """Whether the run solves the full normal matrix and so has covariances: not with CGLS."""
    return not conjugate_gradient(ins)


def su_written(ins, cycles):
    """Whether name.lst writes the su (step L-6r, docs/findings/output-review.md, section 4): after at least one cycle
    that solved the full matrix.  Not at L.S. 0 (no cycle) and not with CGLS: SHELXL's conjugate gradients give it no
    covariance matrix, so its table of the atoms has no esd rows and its BOND, CONF, RTAB, HTAB and MPLA tables have
    the form of L.S. 0 without su (a run of step L-6r on the probe and a comparison on COD 2244206).  The table of the
    atoms, the tables of the geometry and the block of the free variables all take this one decision (the free
    variables only `esds_solved`: at L.S. 0 takanawa has always written their su, the block being its own line)."""
    return bool(cycles) and esds_solved(ins)


FLOATING_ORIGIN_CGLS_WARNING = (
    "Warning: Floating origin restraints: with CGLS SHELXL generates no origin-fixing restraint (no line 'Floating "
    "origin restraints generated', none in its number of restraints); takanawa's normal equations are singular "
    "along the polar axes without them, so it keeps the origin-fixing rows in them and does not count them: the "
    "structure can sit shifted along the polar axes against SHELXL's")
FLOATING_ORIGIN_MORE0_WARNING = (
    "Warning: Floating origin restraints: with MORE 0 the blank lines between the line 'Floating origin restraints "
    "generated' and the counts of the rejected reflections are not verified (SHELXL's form was seen with the "
    "line 'Reflections read' after it)")


def origin_directions(space_group):
    """The number of directions along which the origin of the space group can float (the continuous structure
    seminvariants: P1 3, Cc 2, Pca2_1 1, none for a space group with an inversion centre or no polar axis); the
    same count as `Refinement.n_origin_fixing`."""
    from cctbx import sgtbx
    return len(sgtbx.structure_seminvariants(space_group).select(discrete=False).vectors_and_moduli())


def fixes_origin(ins):
    """True when an atom has all three coordinates fixed (10 + x, 10 + y, 10 + z) and an occupancy that is not fixed
    at 0: SHELXL generates no floating origin restraint then, for any of the polar directions (a P1 input with all
    three coordinates of an atom fixed: no line, 0 restraints; with the x of an atom fixed only: the line and 2
    restraints; docs/findings/listing-diagnostics.md, sections 13 and 14).  An atom at occupancy 0 scatters nothing
    and holds no origin; a fixed atom that a constraint moves is refused by `build` in a polar space group with
    cycles, and so is a partly fixed atom (step L-6o, section 14.5)."""
    return any(insfile.all_coordinates_fixed(atom) and not insfile.zero_occupancy_fixed(atom, ins.fvar)
               for atom in ins.atoms)


def origin_restraints_generated(ins):
    """True when SHELXL generates the origin-fixing restraints of a polar space group (they count among the
    restraints, and the line `Floating origin restraints generated` is written when there is a cycle): not with
    CGLS and not with an atom that has all three coordinates fixed (step L-6o)."""
    return not conjugate_gradient(ins) and not fixes_origin(ins)


def floating_origin(model):
    """`floating_origin_of` for a model."""
    return floating_origin_of(model.ins, model.xray_structure.space_group())


def floating_origin_of(ins, space_group):
    """True when SHELXL writes ` Floating origin restraints generated` (name.lst only, after the connectivity table
    and the first Summary of restraints, in front of the reflection data): the space group is polar, the refinement
    has a cycle and solves the full matrix (L.S. 1 or more: not L.S. 0, not CGLS) and no atom has all its
    coordinates fixed.  Found in 821 of 3336 listings of SHELXL with a polar space group (none without a polar
    space group, none with L.S. 0 or CGLS or a fixed atom, in all of which the line is missing) and by 3 runs
    (docs/findings/listing-diagnostics.md, section 13)."""
    if not (ins.ls_cycles or 0) > 0 or origin_directions(space_group) == 0:
        return False
    return origin_restraints_generated(ins)


def makes_hydrogens(model):
    """True when the model has riding hydrogen groups from AFIX or HFIX (the ones whose default
    X-H distances SHELXL tabulates)."""
    from smtbx.refinement.constraints.geometrical import hydrogens
    return any(isinstance(c, hydrogens.hydrogens) for c in model.constraints)


def xh_default_distances(temperature):
    """The distances of the columns of `listing.XH_COLUMNS` at `temperature` (Celsius): the room
    temperature distance of the riding group class that makes the H, with the warming of smtbx
    (+0.01 Angstrom below -20, +0.02 below -70), which the placement of H uses as well."""
    from .shelx import constraints
    distances = []
    for _, name, element in listing.XH_COLUMNS:
        cls = constraints.riding_hydrogen_type(name)
        pivot = SimpleNamespace(scattering_type=element)
        distances.append(cls.ideal_bond_length(object.__new__(cls), pivot, temperature))
    return distances


def unit_cell_rows(model, fvar=None):
    """[(SFAC label, UNIT number, number of atoms of the atom list in the cell)] per SFAC entry."""
    ins = model.ins
    contents = fcf.atom_contents(ins, model.xray_structure, fvar)
    return list(zip(ins.sfac, ins.unit, contents))


def occupancy_sums(model, fvar):
    """(non-hydrogen, H and D): the occupancies of the atoms of the asymmetric unit, a special
    position counted by its share of the cell (fcf.atom_contents divided by the atoms of a general
    position), with the free variables at `fvar`."""
    ins = model.ins
    contents = fcf.atom_contents(ins, model.xray_structure, fvar)
    cells = model.xray_structure.space_group().order_z()
    heavy = light = 0.0
    for label, count in zip(ins.sfac, contents):
        if label.upper() in ("H", "D"):
            light += count / cells
        else:
            heavy += count / cells
    return heavy, light


def restraint_operations(ins, warn=None):
    """The operations (as `x,y,z` text) of the EQIV equivalents that the restraints name (`_$1`):
    SHELXL lists them in the legend of the equivalent atoms though no bond uses them.  When a
    restraint cannot be read, the operations found so far are returned and `warn` gets a warning
    (the restraints report their own errors, and the run goes on)."""
    operations = set()
    try:
        resolver = source.Resolver(ins)
        for instruction in source.read_instructions(ins):
            for item in resolver.resolve(instruction):
                refs = [*item.atoms, *getattr(item, "ordered_atoms", ())]
                for selection in getattr(item, "selections", ()):
                    refs.extend(selection)
                operations.update(r.operation for r in refs
                                  if r.symmetry is not None and r.operation != IDENTITY)
    except Exception as e:  # noqa: BLE001 - the restraints report their own errors
        if warn is not None:
            warn("Warning: the legend of the equivalent atoms may be incomplete (%s: %s)"
                 % (type(e).__name__, e))
    return operations


def special_position_counts(model):
    """The atoms whose count in the cell contents and the occupancy sum rests on a form that was not
    seen in a SHELXL listing: ([names near a special position without being on it], [names of an
    atom of the default occupancy on a special position that is no inversion centre], [names of an
    atom of a negative PART with the default occupancy on a special position that is no two-fold
    axis]).  Seen: general positions; an inversion centre with the default occupancy (counted as its
    share of the cell); any special position with an occupancy written out; a PART -1 atom exactly on
    a two-fold axis (counted as a general position, in three listings).  SHELXL counted an atom 0.07
    to 0.13 A from a special position as a general position, which takanawa's tolerance (0.2 A) does
    not.  The model has moved such an atom onto the special position; the site as written
    (`atom.site`) shows how near it was."""
    ins, xs = model.ins, model.xray_structure
    cells = xs.space_group().order_z()
    settings = xs.special_position_settings()
    exact = xs.crystal_symmetry().special_position_settings(min_distance_sym_equiv=1e-3)
    near, other, negative = [], [], []
    for atom, scatterer in zip(ins.atoms, xs.scatterers()):
        sof = atom.sof_read or atom.sof
        if sof.kind != "fixed" or sof.p != 1.0:
            continue
        symmetry = settings.site_symmetry(atom.written_at or scatterer.site)
        if symmetry.multiplicity() >= cells:
            continue
        name = insfile.display_name(atom)
        site = atom.written_at or tuple(coordinate.value(ins.fvar) for coordinate in atom.site)
        on_site = exact.site_symmetry(site)
        if atom.part < 0:
            if not (on_site.multiplicity() < cells and on_site.point_group_type() == "2"):
                negative.append(name)
        elif on_site.multiplicity() >= cells:
            near.append(name)
        elif symmetry.point_group_type() != "-1":
            other.append(name)
    return near, other, negative


# `Special position constraints for ...` (docs/findings/move-omit-atoms.md)
_UIJ = ((0, 0), (1, 1), (2, 2), (1, 2), (0, 2), (0, 1))     # U11 U22 U33 U23 U13 U12
_UIJ_NAMES = ("U11", "U22", "U33", "U23", "U13", "U12")


def _reduced(rows, size):
    """The reduced row echelon form of `rows` (exact fractions): (rows, pivot columns)."""
    m = [[Fraction(x) for x in row] for row in rows]
    pivots = []
    for column in range(size):
        r = len(pivots)
        p = next((i for i in range(r, len(m)) if m[i][column]), None)
        if p is None:
            continue
        m[r], m[p] = m[p], m[r]
        m[r] = [x / m[r][column] for x in m[r]]
        for i in range(len(m)):
            if i != r and m[i][column]:
                m[i] = [a - m[i][column] * b for a, b in zip(m[i], m[r])]
        pivots.append(column)
    return m[:len(pivots)], pivots


def _relations(conditions, size):
    """What the conditions a . v = 0 leave of a vector v of `size` components, the components taken from the first
    as independent where they can be: [(j, [(i, c), ...])] for the others, component j being the sum of c times
    component i (an empty list: 0)."""
    reduced, pivots = _reduced(conditions, size)
    basis = []                              # of the solutions: one vector for each column without a pivot
    for free in (c for c in range(size) if c not in pivots):
        vector = [Fraction(0)] * size
        vector[free] = Fraction(1)
        for row, column in zip(reduced, pivots):
            vector[column] = -row[free]
        basis.append(vector)
    chosen, relations = [], []
    for j in range(size):
        if not any(vector[j] for vector in basis):
            relations.append((j, []))
            continue
        system = [[vector[i] for i in chosen] + [vector[j]] for vector in basis]
        solved, columns = _reduced(system, len(chosen) + 1)
        if len(chosen) in columns:          # not a combination of the ones chosen: independent
            chosen.append(j)
        else:
            relations.append((j, [(chosen[c], row[-1]) for row, c in zip(solved, columns) if row[-1]]))
    return relations


def _coordinate_items(matrices, site):
    """`x =  0.5000` for the coordinates the position fixes, then `y =  1.0 * x + 0.0000` for those that follow
    another one."""
    conditions = [[round(r[3 * i + j]) - (i == j) for j in range(3)]
                  for r in (m.r().as_double() for m in matrices) for i in range(3)]
    fixed, dependent = [], []
    for j, terms in _relations(conditions, 3):
        if not terms:
            fixed.append("%s = %7.4f" % ("xyz"[j], site[j] if abs(site[j]) >= 5e-5 else -0.0))
            continue
        offset = site[j] - sum(float(c) * site[i] for i, c in terms)
        text = " +".join("%5.1f * %s" % (c, "xyz"[i]) for i, c in terms)
        dependent.append("%s =%s %s %.4f" % ("xyz"[j], text, "-" if offset < -5e-5 else "+", abs(offset)))
    return fixed + dependent


def _u_items(matrices):
    """`U22 = 1.0 * U11`, `U23 = 0`: the relations of the Uij under the rotations of the position."""
    conditions = []
    for m in matrices:
        r = [round(x) for x in m.r().as_double()]
        for p, (i, j) in enumerate(_UIJ):           # U' = R U R^T
            row = [r[3 * i + k] * r[3 * j + l] + (r[3 * i + l] * r[3 * j + k] if k != l else 0)
                   for k, l in _UIJ]
            row[p] -= 1
            conditions.append(row)
    items = []
    for j, terms in _relations(conditions, 6):
        text = " +".join("%4.1f * %s" % (c, _UIJ_NAMES[i]) for i, c in terms)
        items.append("%s =%s" % (_UIJ_NAMES[j], text or " 0"))
    return items


def _retained_input(atom):
    """Which parameters of the atom record were fixed or tied to a free variable (sof: any but the 11 that
    SHELXL replaces by the share of the position)."""
    words = []
    if any(c.kind != "free" for c in atom.site):
        words.append("xyz")
    if atom.sof_from != "default" and (atom.sof_read or atom.sof).written != 11.0:
        words.append("sof")
    if any(c.kind != "free" for c in atom.u):
        words.append("Uij")
    return words


def special_position_constraints(model):
    """[(name, constraints, retained)] of the atoms that SHELXL lists under `Special position constraints for`:
    those on a special position, in the order of the file, without the atoms of a negative PART and of the AFIX
    groups of H atoms (m of `hfix.H_PER_GROUP`: their places follow from the parent).  An atom that EXYZ moved
    is taken where it is written."""
    ins, xs = model.ins, model.xray_structure
    settings, table = xs.special_position_settings(), xs.site_symmetry_table()
    order_z = xs.space_group().order_z()
    blocks = []
    for atom, scatterer in zip(ins.atoms, xs.scatterers()):
        if atom.part < 0 or atom.afix // 10 in hfix.H_PER_GROUP:
            continue
        if atom.written_at is not None:
            symmetry = settings.site_symmetry(atom.written_at)
            if symmetry.is_point_group_1():
                continue
            site = symmetry.exact_site()
        elif table.is_special_position(atom.index):
            symmetry, site = table.get(atom.index), scatterer.site
        else:
            continue
        matrices = symmetry.matrices()
        items = _coordinate_items(matrices, site)
        if scatterer.flags.use_u_aniso():
            items += _u_items(matrices)
        items.append("sof = %.5f" % (symmetry.multiplicity() / order_z))
        blocks.append((insfile.display_name(atom), items, _retained_input(atom)))
    return blocks


# The reflection sections (step L-6b, docs/findings/listing-reflections.md).  What MORE decides, as
# observed (MORE -2 to 4; the others are named): with MORE 0 no row is listed (the counts are); with MORE 3
# the reflections outside SHEL and OMIT's limit are listed too (50 of each) with the absent ones, all
# in the order of the file and the absent ones without limit, and so are the inconsistent equivalents;
# below that only the absent reflections are listed, 50 of them and ` ** etc. **`.  MORE 4 lists as MORE 3.
MORE_OBSERVED_REFLECTION_LISTINGS = (-2, -1, 0, 1, 2, 3, 4)


def rejection_listing(report, more):
    """(rows, etc): the rows of `Why rejected` as (reason, h, k, l, Fo^2, sigma) in the order SHELXL
    writes them (the order of the file), and whether ` ** etc. **` follows them."""
    from .reflections import LIST_LIMIT
    level = level_of(more)
    if level == 0:
        return [], False
    absent = [(position, "absent", *row) for position, *row in report.violation_rows]
    etc = False
    if level >= 3:
        rows = sorted(list(report.resolution_rows) + absent, key=lambda r: r[0])
    else:
        rows = absent[:LIST_LIMIT]
        etc = len(absent) >= LIST_LIMIT     # SHELXL writes it when the list reaches 50, 50 included
    return [row[1:] for row in rows], etc


def rejection_counts(report):
    """[(reason, n)] of the lines that count the rejected reflections, in SHELXL's order."""
    counts = (("nonint", report.n_non_integral), ("sintheta", report.n_beyond_limit),
              ("shel", report.n_outside_shel), ("omit", report.n_outside_omit_limit),
              ("absent", report.n_systematic_absences))
    return [(reason, n) for reason, n in counts if n]


def inconsistent_listing(report, more):
    """(rows, etc) of the list of the inconsistent equivalents (only with MORE 3 or more), the rows as
    (h, k, l, mean, sigma, n, esd)."""
    from .reflections import LIST_LIMIT
    rows = list(report.inconsistent or ())
    if level_of(more) < 3 or not rows:
        return [], False
    return rows[:LIST_LIMIT], len(rows) >= LIST_LIMIT


def twin_heading(component):
    """The heading of `Reflection statistics` for the twin component that is counted (reflections.twst_selection): the one
    component, or all of them together."""
    return listing.TWIN_COMPONENTS_COMBINED if component is None else listing.twin_component(component)


def reflection_statistics_of(fo, ins):
    """(Statistics or None, heading, stop) of the merged data `fo` (HKLF 4) for `Reflection statistics`: the set that the
    TWIN and TWST ask for (reflections.twin_statistics_set; without a TWIN the data), and the heading.  `stop` is True
    (and there are no statistics) when TWST asks for a component that the TWIN does not have: SHELXL writes the heading and
    stops (reflections.TWST_STOP)."""
    from . import reflections
    component, stop = reflections.hklf4_twst(ins)
    heading = twin_heading(component)
    if stop:
        return None, heading, True
    unique = reflections.twin_statistics_set(fo, ins, component)
    return reflections.reflection_statistics(unique, ins.latt < 0, reflections.cif_full_d(ins)), heading, False


def hklf5_twst(data, ins, with_basf):
    """(component, stop) of HKLF 5 data (hklf5.Hklf5Set): `reflections.twst_selection` with the domains of the data as the
    components when there is a BASF, and whether the component has no line (SHELXL stops: reflections.TWST_STOP)."""
    from . import hklf5, reflections
    component = reflections.twst_selection(ins, data.n_domains if with_basf else None)
    return component, component is not None and hklf5.twst_lines(data, component) == 0


def hklf5_statistics_of(data, ins, with_basf):
    """(Statistics or None, heading, stop) of HKLF 5 data (hklf5.Hklf5Set) for `Reflection statistics`: the lines with
    |batch| = k for TWST k with a BASF (TWST 1 without a TWST), all the lines for TWST 0 and without a BASF (findings,
    section 3.8 and T-2).  The `possible` columns are those of the set's own d_min, as for HKLF 4; they agree with SHELXL's for
    the synthetic inputs and the COD structures of the comparisons (findings, `T-1a, first part`, section 3, item 7)."""
    from . import hklf5, reflections
    component, stop = hklf5_twst(data, ins, with_basf)
    heading = twin_heading(component)
    if stop:
        return None, heading, True
    unique = hklf5.statistics_set(data, data.fo_sq.crystal_symmetry(), component)
    return reflections.reflection_statistics(unique, ins.latt < 0, reflections.cif_full_d(ins)), heading, False


# the line SHELXL gives with an ACTA when no reflection of the input has an equivalent (docs/findings/acta.md): on the terminal
# before the `Data:` line, in name.lst after the absence violations
MERGED_WARNING = "WARNING: Input data appear to be merged: CIF file will be incomplete"


def appears_merged(report):
    """Whether the data read have no equivalents (as many reflections used as unique ones: SHELXL's own test is not known; one
    reflection that is a second of its class takes the line away)."""
    return (not report.hklf5 and report.n_merged > 0
            and report.n_read - report.n_rejected == report.n_merged)


def reflection_lines(report, more, floating=False, merged_warning=False):
    """[(blank lines before, line)] of the sections of name.lst about the reflections that are read,
    from `Why rejected` (or the counts of the rejected reflections) to the inconsistent equivalents; the
    lines the listing then goes on with are `Unique reflections` and the statistics.  The blank lines
    are SHELXL's (docs/findings/listing-reflections.md, section 3): the heading and `Reflections read` have
    two in front of them, the counts of the rejected reflections without the rows one, and one more
    comes with MORE 0, where the listing stops at the instructions' last line.  After the line `Floating
    origin restraints generated` (`floating`) SHELXL leaves one more, and with MORE 0 the extra blank line of
    the echo of the instructions is in front of that line instead (docs/findings/listing-diagnostics.md,
    section 13)."""
    rows, etc = rejection_listing(report, more)
    counts = rejection_counts(report)
    # (with MORE 0 the extra blank line of the echo of the instructions is in front of the line of the MERG message of HKLF 5
    # data instead of in front of `Reflections read`: SHELXL's .lst with the message has one blank line less there)
    carried = 1 if level_of(more) == 0 and not floating and not report.merg_message else 0
    # (with the line of the MERG message of HKLF 5 data the blank line that comes after `Floating origin restraints generated`
    # is in front of that message: job.run)
    after = 1 if floating and not report.merg_message else 0
    lines = []
    if rows:
        lines.append((2 + carried + after, listing.WHY_REJECTED_HEADING))
        lines.extend((0, listing.rejected_row(*row)) for row in rows)
        if etc:
            lines.append((1, listing.ETC))
    for number, (reason, n) in enumerate(counts):
        lines.append(((1 if rows else 1 + carried + after) if number == 0 else 0, listing.rejection_count(n, reason)))
    lines.append((2 + (carried + after if not rows and not counts else 0),
                  listing.reflections_read(report.n_read, report.n_rejected)))
    if report.index_range is not None:
        lines.append((1, listing.index_range(report.index_range, report.max_two_theta)))
    lines.append((1, listing.absence_violations(report.n_absence_violations)))
    if report.hklf5:
        # nothing is merged: no inconsistent equivalents (the `Data suppressed` line follows, job._print_data)
        return lines
    if merged_warning:
        lines.append((1, listing.stars(MERGED_WARNING)))
    listed, etc = inconsistent_listing(report, more)
    if listed:
        lines.append((3, listing.INCONSISTENT_HEADING))
        lines.append((0, listing.INCONSISTENT_COLUMNS))
        lines.extend((0, listing.inconsistent_row(*row)) for row in listed)
        if etc:
            lines.append((1, listing.ETC))
    lines.append((1, listing.inconsistent_count(report.n_inconsistent)))
    return lines
