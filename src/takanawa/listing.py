"""The lines of shelxl's standard output and name.lst (spec §9.2, §9.3).

takanawa writes every section and line that shelxl writes, in SHELXL's wording, column layout, blank lines and
trailing blanks (D-87: the figures takanawa does not hold are written in the form with 0 or the nearest value and
named by a warning, a line ` ** ... **`, as are the lines that only takanawa writes, D-89); each line is picked
out by the fixed words in it, which takanawa writes as shelxl does (docs/findings/listing.md).  These functions give the lines,
one line each without the line feed; the sections and their conditions are in job.py.
"""

from __future__ import annotations

# The header of the table of the most disagreeable reflections in name.lst (spec §9.3), which
# is matched exactly.
WORST_HEADER = ("     h   k   l          Fo^2          Fc^2    Error/esd"
                "  Fc/Fc(max)  Resolution(A)")

_COORDINATES = ("x", "y", "z")


# The 30 rows of SHELXL's time profile, in its order (docs/findings/listing-format.md).  takanawa
# measures the rows named in TIMED_ROWS; the others are 0 (spec §9.3, D-89).
TIME_PROFILE_ROWS = (
    "Read and process instructions", "Fit rigid groups", "Interpret restraints etc.",
    "Generate connectivity array", "Analyse DFIX and DANG restraints",
    "Analyse SAME, SADI and NCSY restraints", "Generate CHIV restraints",
    "Check if bonds in residues restrained", "Generate DELU and RIGU restraints",
    "Generate SIMU restraints", "Generate ISOR restraints", "Analyse electron density",
    "Analyse other restraints etc.", "Read intensity data, sort/merge etc.",
    "Set up constraints", "OSF, H-atoms from difference map", "Set up l.s. refinement",
    "Generate idealized H-atoms", "Structure factors and derivatives", "Sum l.s. matrices",
    "Generate and apply antibumping restraints", "Apply other restraints",
    "Solve l.s. equations", "Generate HTAB table", "Other dependent quantities, CIF, tables",
    "Analysis of variance", "Merge reflections for Fourier and .fcf", "Fourier summations",
    "Peaksearch", "Analyse peaklist")
TIMED_ROWS = ("Read and process instructions", "Fit rigid groups", "Read intensity data, sort/merge etc.",
              "Structure factors and derivatives", "Solve l.s. equations", "Fourier summations")


def time_profile(times=None):
    """The lines of `Time profile in seconds` (the heading line first, with the blank lines after
    it and the rows; the blank lines before it are the caller's).  `times` maps the name of a row
    in TIMED_ROWS to its seconds; the other rows are 0."""
    times = times or {}
    return ([" Time profile in seconds", " -----------------------", ""] +
            ["%10.2f: %s" % (times.get(label, 0.0), label) for label in TIME_PROFILE_ROWS])


# The frames of the start and the end of the run.  SHELXL's start frame is 67 plus signs wide with the
# name of the program, the copyright and the version of SHELXL in it, and the file name and the time
# in the last line; takanawa writes its own name and version in the same places and none of SHELXL's
# text (docs/findings/listing-format.md).
START_FRAME_WIDTH = 67
END_FRAME_WIDTH = 77


def _framed(texts, width):
    return [" +  " + text.ljust(width - 6) + "  +" for text in texts]


def start_frame(label, started, version):
    """The five lines of the frame at the start of the run: ' +++ … +', the program line, the version
    line, the file name (25 characters, longer names are cut) with the time `started`
    (HH:MM:SS on DD-Mon-YYYY) and the closing bar."""
    inner = START_FRAME_WIDTH - 6
    first = "takanawa -  SHELXL-compatible refinement"
    right = "Version " + version
    second = "built on cctbx/smtbx".ljust(max(inner - len(right), 0))[:max(inner - len(right), 0)] + right
    third = "%-25.25s  started at %s" % (label, started)
    bar = " " + "+" * START_FRAME_WIDTH
    return [bar] + _framed([first, second, third], START_FRAME_WIDTH) + [bar]


def end_frame(label, clock, seconds):
    """The three lines of the frame at the end of the run, around the line of total_elapsed()."""
    bar = " " + "+" * END_FRAME_WIDTH
    return [bar, total_elapsed(label, clock, seconds), bar]


def command_line(name, flags, threads):
    """' Command line parameters: name -a50000 -b3000 -c624 -g0 -m0 -tN': the flags in SHELXL's
    order with its default for each one not given, -a at least 50000 (SHELXL raised -a1000 to
    50000), and -t the number of threads in use (SHELXL's default is the number of processors).
    The paragraph of explanations that follows in SHELXL is not written.  takanawa's own `--gpu` ends the line when it was given."""
    given = dict(flags or {})
    values = [("a", max(given.get("a", 50000), 50000)), ("b", given.get("b", 3000)),
              ("c", given.get("c", 624)), ("g", given.get("g", 0)), ("m", given.get("m", 0)),
              ("t", threads)]
    return " Command line parameters: " + " ".join([name] + ["-%s%d" % item for item in values]
                                                   + (["--gpu"] if given.get("gpu") else []))


def running(threads, processors):
    return " Running %2d threads on %2d processors" % (threads, processors)


def data(n_unique, n_suppressed, r_int, r_sigma):
    # R(sigma) is negative when the intensities sum to less than zero: SHELXL writes it with no space
    # after the `=` (F7.4; docs/findings/listing-reflections.md, section 11)
    return (" Data:%8d unique,%7d suppressed   R(int) = %6.4f   R(sigma) =%7.4f"
            % (n_unique, n_suppressed, r_int or 0.0, r_sigma or 0.0))


def data_suppressed(n_suppressed, r_sigma):
    """The line of name.lst that HKLF 5 data have where HKLF 4 data have `Unique reflections` and the line of R(int):
    nothing is merged, so only R(sigma) of the measurements (step T-1a)."""
    return "%8d  Data suppressed,     R(sigma) =%7.4f" % (n_suppressed, r_sigma or 0.0)


def friedel_merging(r_int, r_sigma, anomalous):
    """The reflection statistics line in the listing, before data memory."""
    return (" R(int) = %6.4f     R(sigma) =%7.4f      Friedel opposites %smerged"
            % (r_int or 0.0, r_sigma or 0.0, "not " if anomalous else ""))


def cycle_wr2(wr2, cycle, n_data, used, total):
    """`cycle` is the number of the cycle whose statistics these are; the
    final structure factor calculation has used = 0."""
    return (" wR2 = %7.4f before cycle %3d for %7d data and %6d / %6d parameters"
            % (wr2, cycle, n_data, used, total))


def cycle_goof(goof, restrained_goof, n_restraints):
    return (" GooF = S = %9.3f;     Restrained GooF = %10.3f for %7d restraints"
            % (goof, restrained_goof, n_restraints))


# SHELXL fills the two shift lines with blanks to a fixed width (docs/findings/listing-format.md)
MEAN_SHIFT_WIDTH = 65
MAX_SHIFT_WIDTH = 67
MAX_SHIFT_TERMINAL_WIDTH = 78


def parameter_field(label, atom):
    """The 16 columns after 'for ' in the shift lines: the parameter and the
    atom, padded as shelxl pads them.  The label is a coordinate ('x', 'y',
    'z'), 'U11' etc., 'U' or 'occ' (isotropic U, occupancy), 'tors' (the
    torsion of a riding group), or 'FVAR n'."""
    if label == "FVAR":                 # the name of a free variable: FVAR  2
        return ("FVAR  %s" % atom).ljust(16)
    if label in _COORDINATES:
        head = "%3s  " % label
    else:
        head = "%4s " % label
    return head + atom.ljust(11)


def shift_mean_max(mean, maximum, label, atom, clock=None):
    """' Mean shift/esd = … Maximum = … for …'.  The clock (HH:MM:SS) is on the
    standard output only."""
    field = parameter_field(label, atom)
    if label == "EXTI":
        # the extinction parameter has no atom: 14 columns in name.lst, 16 where the clock follows
        field = "EXTI".ljust(16 if clock is not None else 14)
    elif label == "SWAT":
        # the two diffuse solvent parameters: SWAT and the number with two spaces between, 14
        # columns in name.lst and 16 where the clock follows (shelxl's, from the 27b comparison)
        field = ("SWAT  %s" % atom).ljust(16 if clock is not None else 14)
    elif label == "BASF":
        # the twin fraction: BASF and its number with two spaces between, 14 columns in
        # name.lst and 16 where the clock follows (shelxl's, from the 28a comparison)
        field = ("BASF  %s" % atom).ljust(16 if clock is not None else 14)
    line = " Mean shift/esd =%8.3f  Maximum =%10.3f for %s" % (mean, maximum, field)
    if clock is not None:
        line += "at " + clock
    else:
        line = line.rstrip().ljust(MEAN_SHIFT_WIDTH)
    return line


def shift_max(max_shift, atom, max_du, du_atom, clock=False):
    """' Max. shift = … A for …  Max. dU = … for …' (the largest displacement of
    an atom in Angstrom, and the largest change of its U), filled with blanks to the width of
    SHELXL's line: 67 characters in name.lst and 78 on the terminal (`clock` true).  `max_du` None:
    no 'Max. dU', as SHELXL writes where no parameter of an atom is refined.  `max_shift` None: no 'Max. shift', as
    SHELXL writes in a cycle of BLOC that refines no position."""
    if max_shift is None:
        line = " Max. dU =%6.3f for %s" % (max_du, du_atom)
    else:
        line = " Max. shift =%6.3f A for %s" % (max_shift, atom)
        if max_du is not None:
            line += "        Max. dU =%6.3f for %s" % (max_du, du_atom)
    return line.ljust(MAX_SHIFT_TERMINAL_WIDTH if clock else MAX_SHIFT_WIDTH)


# The lines SHELXL writes in a cycle that CGLS solves, in place of the line 'Mean shift/esd' and the table of the
# parameters (found in 3 runs of step L-6r and in the listings of 33 runs of the differential comparison):
#   Conjugate gradient solution of sparse normal equations
#      1 Iterations   Ratio of residuals =  0.00000   Maximum memory (B) =      456
#   Parameter shifts / values:     OSF -0.00139/0.38475   FVAR  2  -0.00064/0.59936
CONJUGATE_GRADIENT_HEADING = " Conjugate gradient solution of sparse normal equations"
PARAMETER_SHIFTS_HEADING = " Parameter shifts / values:     "
PARAMETER_SHIFTS_WIDTH = 120      # a line holds the first 3 or the next 4 of the parameters (SHELXL's limit is not known: this one holds 3 or 4 items whatever their signs)


def conjugate_gradient_iterations(iterations, ratio, memory):
    """'   1 Iterations   Ratio of residuals =  0.00000   Maximum memory (B) =      456'."""
    return "%4d Iterations   Ratio of residuals = %8.5f   Maximum memory (B) = %8d" % (iterations, ratio, memory)


def parameter_shift(label, atom, shift, value):
    """One item of the 'Parameter shifts / values' lines: the parameter (OSF, FVAR n, BASF n, EXTI, SWAT n), its shift
    in the cycle and its value after it."""
    if label == "OSF":
        name = "OSF "
    elif label == "EXTI":
        name = "EXTI".ljust(9)
    else:
        name = "%s %2d  " % (label, int(atom))
    return "%s%.5f/%.5f" % (name, shift, value)


def parameter_shift_lines(items):
    """The 'Parameter shifts / values' lines for the items of `parameter_shift`: the first line starts with the
    heading, the next lines with one blank; the items are three blanks apart, each line ends with a blank and takes
    as many items as fit in `PARAMETER_SHIFTS_WIDTH` columns (the first line 3 of 24 columns, the next ones 4)."""
    lines = []
    line = PARAMETER_SHIFTS_HEADING
    started = False
    for item in items:
        if started and len(line) + len(item) + 3 > PARAMETER_SHIFTS_WIDTH:
            lines.append(line + " ")
            line, started = " ", False
        line += ("   " if started else "") + item
        started = True
    lines.append(line + " ")
    return lines


def free_variables_warning(values, uncertainties=None):
    """The warning that gives the free variables after the last cycle, which SHELXL does not write: `values` are the
    (number, value) pairs, `uncertainties` the su by number (none: they are not written)."""
    if uncertainties is None:
        items = ["FVAR %d %.5f" % (number, value) for number, value in values]
        return "Warning: free variables after the last cycle (a line SHELXL does not write; value): %s" % "; ".join(items)
    items = ["FVAR %d %.5f %.5f" % (number, value, uncertainties[number]) for number, value in values]
    return "Warning: free variables after the last cycle (a line SHELXL does not write; value and su): %s" % "; ".join(items)


def final_wr2(wr2, goof, restrained_goof):
    return (" wR2 = %6.4f, GooF = S = %5.3f, Restrained GooF = %5.3f for all data"
            % (wr2, goof, restrained_goof))


def final_r1(r1_gt, n_gt, r1_all, n_all):
    return (" R1 = %6.4f for %d Fo > 4sig(Fo) and %6.4f for all %d data"
            % (r1_gt, n_gt, r1_all, n_all))


def _flack_value(x, su, lowest):
    return "%8.3f(%d)" % (max(lowest, min(999.999, x)), min(999, int(su * 1000 + 0.5)))


def classical_flack(x, su):
    """Post-refinement classical absolute-structure estimate."""
    return ' Flack x = %s by classical fit to all intensities' % _flack_value(x, su, -99.999)


def parsons_flack(x, su, n_quotients, found_pairs):
    """(line of the terminal, line of name.lst) after the classical value: x from the quotients, or why there is none."""
    if not found_pairs:
        line = ' No quotients, so Flack x determined by classical fit to all intensities'
    elif x is None:
        line = " ** Only %d quotients: too few to estimate Flack x by Parsons' method **" % n_quotients
    else:
        text = "%s from %d selected quotients (Parsons' method)" % (_flack_value(x, su, -999.0), n_quotients)
        return ' Flack x = ' + text, ' ' * 11 + text
    return line, line


CLASSICAL_PREFERRED = " ** Classical Flack determination preferred because s.u. lower **"
TOO_FEW_FRIEDEL_PAIRS = " ** Warning: too few Friedel pairs to determine Flack parameter reliably **"
ABSOLUTE_STRUCTURE = {
    "unreliable": " ** Absolute structure cannot be determined reliably **",
    "wrong": " ** Absolute structure probably wrong - invert and repeat refinement **",
    "twin": " ** Possible inversion twin or centrosymmetric space group **",
}


def r1_merged(r1, n):
    """R1 over the reflections after merging Friedel opposites, as shelxl
    prints it for the Fourier calculation."""
    return " R1 = %7.4f for %6d unique reflections after merging for Fourier" % (r1, n)


NPD_MARK = "** NON POSITIVE DEFINITE **"


def atom_name(label, element):
    """The name as shelxl lists it: when the name begins with the element symbol of the
    atom's SFAC entry, the symbol is written the usual way ('CL1' of a chlorine is 'Cl1',
    'cl4' is 'Cl4'; 'CL2' of a carbon, or 'C5' of a chlorine, stays; docs/findings/npd.md)."""
    n = len(element)
    if n and label[:n].upper() == element.upper():
        return element[:1].upper() + element[1:].lower() + label[n:]
    return label


def part_mark(part):
    """The mark that follows a name for the PART of the atom: ^a for PART 1 and for PART -1, ^b for PART 2 and -2 (the
    letter of |PART|, as the listings of SHELXL give both signs: out/restraint-names/negative_parts); none for PART 0,
    and none beyond the 26 letters (not seen)."""
    return "^" + chr(96 + abs(part)) if part and abs(part) <= 26 else ""


def display_name(name, element, residue=0, part=0, symmetry=None):
    """The name of an atom as SHELXL lists it, in the order of its listings: the name with the symbol of its element as
    SFAC gives it (`atom_name`), `_n` for the residue (none for 0), `^a` for the PART (`part_mark`), `_$n` for the
    equivalent of EQIV (`C2^a_$1`: out/restraint-names/eqiv_parts and eqiv_part0, `C4_1_$1` and `O2B_3^b` for the
    residue with the equivalent and with the PART; all three together were not seen).  The one place that makes
    the names of the listings (step L-6r, docs/findings/output-review.md, section 3)."""
    text = atom_name(name, element)
    if residue:
        text += "_%d" % residue
    text += part_mark(part)
    if symmetry:
        text += "_$%d" % symmetry
    return text


def principal_header():
    """Heading of the table of principal values in name.lst, in SHELXL's words (step L-6a)."""
    return " Principal mean square atomic displacements U"


# The heading of the table of the most disagreeable reflections; the paragraph that SHELXL writes under
# it is not written (spec §9.3).
WORST_HEADING = " Most Disagreeable Reflections (* if suppressed or used for Rfree)."


def principal_row(label, values, npd=False, split_positions=None):
    """A row of the table of principal values: the three values from the largest down, the atom,
    and for an NPD atom the mark, or for an elongated one the proposed split positions."""
    line = "%9.4f%9.4f%9.4f   %s  " % (values[0], values[1], values[2], label)
    if npd:
        line += " " + NPD_MARK
    elif split_positions is not None:
        first, second = split_positions
        line += "  may be split into " + "%7.4f %7.4f %7.4f" % first
        line += "  and " + "%7.4f %7.4f %7.4f" % second
    return line


def split_npd_summary(n_split, n_npd):
    """The count of atoms that may be split and of NPD atoms.  shelxl gives it as a
    ' ** Warning: ... **' when either is not 0, and as the bare counts otherwise."""
    text = "%6d  atoms may be split and%6d  atoms NPD" % (n_split, n_npd)
    return stars("Warning:" + text) if n_split or n_npd else text


def peak(kind, value, frac, distance, atom):
    """' Highest peak …' or ' Deepest hole …' (kind is the first two words)."""
    return (" %s %7.2f  at%8.4f%8.4f%8.4f  [%6.2f A from %s ]"
            % (kind, value, frac[0], frac[1], frac[2], distance, atom))


def worst_row(hkl, fo_sq, fc_sq, error_esd, fc_rel, resolution, starred=False):
    """A row of the Most Disagreeable table; `starred` writes the ` *` that SHELXL puts in the first
    two columns of a reflection whose Fc^2 is negative (a twin with BASF < 0), whose Fc^2 and
    Fc/Fc(max) it writes as |Fc^2| and sqrt|Fc^2| / Fc(max)."""
    return ("%6d" % hkl[0] if not starred else " *%4d" % hkl[0]) + "%4d%4d%14.2f%14.2f%11.2f%12.3f%11.2f" % (
        hkl[1], hkl[2], fo_sq, fc_sq, error_esd, fc_rel, resolution)


def total_elapsed(name, clock, seconds):
    """The line of the frame at the end of the run; the name is cut at 13 characters."""
    return (" +  %-13.13s finished at %s   Total elapsed time:%10.2f secs  +"
            % (name, clock, seconds))


def stars(message):
    return " ** %s **" % message


# The lines of name.lst and of the standard output that come from the input and the
# model, and the values takanawa does not hold (docs/findings/listing-basics.md).

def echo(line):
    """A line of the .ins as shelxl writes it at the start of name.lst: one space in front and
    no trailing blanks; a blank line is written as two spaces."""
    text = line.rstrip(" ")
    return " " + text if text else "  "


def cell_summary(volume, f000, mu, cell_wt, rho):
    """' V = …  F(000) = …  Mu = …  Cell Wt = …  Rho = …', after the UNIT line of the echo."""
    return (" V = %11.2f     F(000) = %9.1f     Mu = %6.2f mm-1      Cell Wt = %11.2f    Rho = %6.3f"
            % (volume, f000, mu, cell_wt, rho))


def cycle_memory(number, vector=0, memory=(0, 0, 0)):
    """' Least-squares cycle …', before each cycle of name.lst.  The callers pass the measured memory as
    the second figure and 0 in the others (job._memory_figures; listing-basics.md, section 4)."""
    return (" Least-squares cycle %3d   Maximum vector length = %4d   Memory required = %6d /%7d /%9d"
            % (number, vector, *memory))


def final_parameters(n_parameters, vector=0, memory=(0, 0, 0)):
    """' Total number of l.s. parameters = …' in the final structure-factor calculation."""
    return (" Total number of l.s. parameters = %5d  Maximum vector length = %4d   Memory required = %6d /%7d /%9d"
            % (n_parameters, vector, *memory))


def data_memory(used, maximum):
    """' Maximum memory for data reduction = …', in name.lst after the reflections are read."""
    return " Maximum memory for data reduction = %8d /%9d" % (used, maximum)


def read_instructions():
    return " Read instructions and data"


# the lines of the first structure-factor calculation that name the classes of the data that name.fab has no A + iB for
# (ABIN, step T-3): SHELXL names the first 20 and counts them all in the error
PARTIAL_FACTORS_LISTED = 20


def partial_factors_missing(hkl, component=1):
    """' No partial structure factors A and B for reflection h k l' for one class of the data; for a line of HKLF 5 data whose
    batch number is 2 or more (a measurement of that domain, or a component) it ends with ' (twin component n)'."""
    line = " No partial structure factors A and B for reflection%4d%4d%4d" % tuple(hkl)
    return line + " (twin component %2d)" % component if component > 1 else line


def absences(violations, bad_equivalents):
    """' Systematic absence violations: …' in the standard output, after the Data line."""
    return " Systematic absence violations: %4d    Bad equivalents: %4d" % (violations, bad_equivalents)


def rms_bond_length(value):
    return " R.m.s. bond length deviation (from DFIX values) %7.4f (A)" % value


def rms_bond_angle(value):
    return " R.m.s. bond angle deviation (estimated from DANG) %5.2f (deg.)" % value


FMAP_HEADER = " FMAP and GRID set by program"
ELECTRON_DENSITY = " Electron density synthesis with coefficients Fo-Fc"


def fmap_line(code, axis, layers):
    return " FMAP%4d%4d%4d" % (code, axis, layers)


def grid_line(start, step):
    """' GRID …': the layer start and step as reals (F7.3), the across and down ones as
    integers (I4), all times 100 as the GRID instruction gives them (docs/findings/listing-basics.md)."""
    def integer(v):
        return "%4d" % round(v)
    return (" GRID   %7.3f%s%s   %7.3f%s%s"
            % (start[0], integer(start[1]), integer(start[2]),
               step[0], integer(step[1]), integer(step[2])))


# The columns also define the presentation order of the restraint types.
_RESTRAINT_COLUMNS = ('ANTIBUMP', 'DFIX', 'DANG', 'SAME/SADI', 'CHIV/Z',
                       'CHIV/NZ', 'FLAT', 'DELU', 'RIGU', 'SIMU', 'ISOR', 'SUMP')
_RESTRAINT_FORMATS = (('SUMP', 11, 'values'), ('BUMP', 0, 'values'), ('DFIX', 1, 'values'),
                      ('DANG', 2, 'values'), ('SADI', 3, 'pairs'),
                      ('FLAT', 6, 'flat'), ('CHIV', 4, 'values'),
                      ('DELU', 7, 'delu'), ('SIMU', 9, 'adp'),
                      ('ISOR', 10, 'adp'), ('RIGU', 8, 'rigu'))
_RESTRAINT_COLUMN = {kind: column for kind, column, _ in _RESTRAINT_FORMATS}


def _restraint_number(value, width):
    text = ('%*.4f' % (width, value))
    return text if len(text) <= width else '*' * width


def restraint_atom(ref, ins):
    """The name of an atom of a restraint: its PART is the one the restraint names (`ref.part`) and its equivalent
    that of the EQIV (`ref.symmetry`)."""
    a = ins.atoms[ref.index]
    return display_name(a.name, a.element, a.residue_number, ref.part, ref.symmetry)


def restraint_table(rows, ins, cycle, more=0):
    """Format the restraints evaluated for a single set of coordinates."""
    import math

    from .restraints import ADP_COMPONENTS

    def atom(ref):
        return restraint_atom(ref, ins)

    by_kind = [[] for _ in _RESTRAINT_COLUMNS]
    groups = {}
    for row in rows:
        column = _RESTRAINT_COLUMN[row.kind]
        if row.kind == 'CHIV' and not row.zero_target:
            column += 1
        if row.kind == 'FLAT':
            from dataclasses import replace
            by_kind[column].extend(replace(row, value=value) for value in row.flat_values)
        else:
            by_kind[column].append(row)
        if row.kind == 'SADI':
            groups.setdefault(row.group, []).append(row)
    if not rows:
        return []
    selected = []
    for kind, column, style in _RESTRAINT_FORMATS:
        if style == 'pairs':
            for group in groups.values():
                row = max(group, key=lambda r: abs(r.value - r.target))
                error = abs(row.value - row.target)
                if more == 3 or error > 3 * row.sigma:
                    pairs = (row.atoms if row.pair_indices[0] < row.pair_indices[1]
                             else row.atoms[::-1])
                    names = ' '.join(atom(a) for pair in pairs for a in pair)
                    suffix = '  etc.' if max(row.pair_indices) > 1 else ''
                    selected.append(_restraint_number(error, 30) + _restraint_number(row.sigma, 10)
                                    + '    SAME/SADI %s%s' % (names, suffix))
            continue
        if kind == 'DANG':
            continue
        if kind == 'DFIX':
            kind_rows = [r for r in rows if r.kind in ('DFIX', 'DANG')]
            first_of_residue = {}       # the least index of an atom, for each residue number
            for a in ins.atoms:
                first_of_residue[a.residue_number] = min(a.index, first_of_residue.get(a.residue_number, a.index))
            def distance_key(row):
                suffix = row.record.suffix if row.record is not None else None
                expanded = bool(suffix and not suffix.isdigit())
                residue_start = first_of_residue.get(ins.atoms[row.atoms[0].index].residue_number, 0) if expanded else 0
                return row.target, row.sigma, expanded, residue_start
            kind_rows.sort(key=distance_key)
        else:
            kind_rows = [r for r in rows if r.kind == kind]
        if style == 'adp':
            adp_groups = []          # the rows of one pair (SIMU) or atom (ISOR): 6, or 1 for two isotropic atoms
            for row in kind_rows:
                if row.group in (0, 1):
                    adp_groups.append([])
                adp_groups[-1].append(row)
            if kind == 'ISOR':
                adp_groups.sort(key=lambda g: (g[0].sigma, g[0].atoms[0].index))
            kind_rows = [group[i] for group in adp_groups for i in ((0, 1, 2, 5, 4, 3) if len(group) == 6 else (0,))]
        for row in kind_rows:
            error = row.value - row.target
            if more == 3 or abs(error) > 3 * row.sigma:
                names = ' '.join(atom(a) for a in row.atoms)
                if style == 'adp':
                    component = ADP_COMPONENTS[row.group]
                    selected.append(' ' * 20 + _restraint_number(error, 10)
                                    + _restraint_number(row.sigma, 10)
                                    + '    %s %s %s' % (kind, component, names))
                    continue
                if style in ('delu', 'rigu'):
                    label = kind if style == 'delu' else 'RIGU ' + ('zz', 'xz', 'yz')[row.group - 1]
                    selected.append(' ' * 20 + _restraint_number(error, 10)
                                    + _restraint_number(row.sigma, 10)
                                    + '    %s %s' % (label, names))
                    continue
                if style == 'flat':
                    suffix = ('  etc.' if any(more == 3 or abs(v) > 3 * row.sigma
                                               for v in row.flat_values[:row.flat_index]) else '')
                    selected.append(_restraint_number(abs(error), 30) + _restraint_number(row.sigma, 10)
                                    + '    FLAT %s%s' % (names, suffix))
                    continue
                selected.append(''.join(_restraint_number(v, 10)
                                        for v in (row.value, row.target, error, row.sigma))
                                + '    %s' % row.kind + (' ' + names if names else ''))
    lines = []
    if selected:
        lines += [' Disagreeable restraints before cycle %4d' % cycle, '',
                  '   Observed   Target    Error     Sigma     Restraint', '']
        lines += selected + ['', '']
    lines += [' Summary of restraints applied in cycle %4d' % cycle, '',
              '               ANTIBUMP  DFIX    DANG SAME/SADI CHIV/Z CHIV/NZ   FLAT    DELU    RIGU    SIMU    ISOR    SUMP', '']
    lines += ['       Number' + ''.join('%8d' % len(group) for group in by_kind), '']
    for label, value in [(' rms sigma    ', lambda r: r.sigma),
                         (' rms deviation', lambda r: r.value-r.target)]:
        lines.append(label + ''.join(_restraint_number(math.sqrt(sum(value(r)**2 for r in group)/len(group)) if group else 0, 8)
                                     for group in by_kind))
        lines.append('')
    lines.append('')
    return lines


def extinction_parameter(number, value, su, shift_over_su):
    """The extinction parameter row in the least-squares cycle listing."""
    return "%6d%12.5f%12.5f%10.3f   EXTI    " % (number, value, su, shift_over_su)


def basf_parameter(number, value, su, shift_over_su, component=1):
    return "%6d%12.5f%12.5f%10.3f   BASF %2d " % (number, value, su, shift_over_su, component)


def swat_parameter(number, value, su, shift_over_su, which):
    """A diffuse solvent parameter row of the least-squares cycle listing: g (1) or U (2)."""
    return "%6d%12.5f%12.5f%10.3f   SWAT  %d " % (number, value, su, shift_over_su, which)


def final_swat(g, u):
    """The line after the final statistics that gives the diffuse solvent parameters."""
    return " Final diffuse solvent parameters (SWAT) are%10.5f%10.5f" % (g, u)


# The sections whose values takanawa holds and whose form is only a format (step L-6a,
# docs/findings/listing-format.md).  Each function gives lines without the line feed; the blank
# lines between the sections are the caller's.

def unique_reflections(n_unique, n_suppressed):
    """' Unique reflections, of which N suppressed', after the reflections are read."""
    return " %8d  Unique reflections, of which %7d  suppressed" % (n_unique, n_suppressed)


# The reflection sections at the start of name.lst (docs/findings/listing-reflections.md)
WHY_REJECTED_HEADING = ("   h   k   l        Fo^2      Sigma    Why rejected (first 50 of each listed)")
REJECTED_REASONS = {
    "nonint": "non-integral transformed indices",
    "sintheta": "sin(theta) greater than 1",
    "shel": "resolution outside SHEL limits",
    "omit": "resolution outside OMIT limit",
    "absent": "systematically absent but >3sig(I)",
}
REJECTION_COUNTS = {
    "nonint": "Reflections with non-integral indices rejected",
    "sintheta": "Reflections with sin(theta) > 1 rejected",
    "shel": "Reflections outside SHEL resolution limits rejected",
    "omit": "Reflections outside OMIT resolution limit rejected",
    "absent": "Systematically absent reflections rejected",
}
ETC = " ** etc. **"


def _field(form, width, value):
    """`value` in a field of `width` characters, as Fortran writes it: stars where it does not fit."""
    text = form % value
    return text if len(text) == width else "*" * width


def rejected_row(reason, h, k, l, fo_sq, sigma):
    """A row of `Why rejected`: the index, Fo^2 and sigma, and the reason ('nonint', 'sintheta', 'shel', 'omit', 'absent').
    The index of 'nonint' is h' of the matrix of HKLF, which is not an integer."""
    form, width = ("%6.2f", 6) if reason == "nonint" else ("%4d", 4)
    index = "".join(_field(form, width, value) for value in (h, k, l))
    return "%s%12.2f%10.2f     %s" % (index, fo_sq, sigma, REJECTED_REASONS[reason])


def rejection_count(n, reason):
    """The line that counts the reflections rejected for a reason, after the rows of `Why rejected`."""
    return " %8d  %s" % (n, REJECTION_COUNTS[reason])


def reflections_read(n_read, n_rejected):
    return " %8d  Reflections read, of which %7d  rejected" % (n_read, n_rejected)


# written to name.lst only (not to the terminal), after the first Summary of restraints (docs/findings/
# listing-diagnostics.md, section 13)
FLOATING_ORIGIN = " Floating origin restraints generated"


def index_range(ranges, max_two_theta):
    """The ranges of h, k, l and Max. 2-theta of the reflections inside the resolution limits."""
    h0, h1, k0, k1, l0, l1 = ranges
    return (" %3d =< h =<%3d,%7d =< k =<%3d,%7d =< l =<%3d,   Max. 2-theta =%8.2f"
            % (h0, h1, k0, k1, l0, l1, max_two_theta))


def absence_violations(n):
    return " %8d  Systematic absence violations (I>3sig(I)) before merging" % n


INCONSISTENT_HEADING = " Inconsistent equivalents (first 50 only):"
INCONSISTENT_COLUMNS = "   h   k   l      Fo^2   Sigma(Fo^2)  N  Esd of mean(Fo^2)"


def inconsistent_row(h, k, l, mean, sigma, n, esd):
    return "%4d%4d%4d%12.2f%10.2f%5d%10.2f" % (h, k, l, mean, sigma, n, esd)


def inconsistent_count(n):
    return " %8d  Inconsistent equivalents" % n


def twin_component(number):
    """The heading of the statistics of one twin component: the number in a field of two characters, twice (`component 1`,
    `component10`, and stars from 100 on: SHELXL's Fortran format, docs/findings/hklf5-abin-twst.md, T-2)."""
    field = "%2d" % number if number < 100 else "**"
    return "twin component%s only (TWST%s set)" % (field, field)


TWIN_COMPONENT_ONE = twin_component(1)
TWIN_COMPONENTS_COMBINED = "all twin components combined (TWST 0 set)"


def statistics_heading(twin_heading):
    return " Reflection statistics for %s" % twin_heading


def reflection_statistics(statistics, twin_heading=TWIN_COMPONENTS_COMBINED):
    """The lines of `Reflection statistics`: the found and possible unique reflections for all the
    data and for d > 0.833 A, or the d of the full data of an ACTA (the rows of the Friedel pairs when the lattice is
    non-centrosymmetric)."""
    lines = [statistics_heading(twin_heading),
             " Number of data for d >%6.3fA (CIF: max) and d >%6.3fA (CIF: full)" % (statistics.d_min, statistics.d_full),
             " (ignoring systematic absences):"]

    def row(label, counts):
        head = " " + label
        return head + ("%d" % counts[0]).rjust(50 - len(head)) + "%8d" % counts[1]
    lines.append(row("Unique reflections found (point group)", statistics.found_point))
    lines.append(row("Unique reflections possible (point group)", statistics.possible_point))
    lines.append(row("Unique reflections found (Laue group)", statistics.found_laue))
    lines.append(row("Unique reflections possible (Laue group)", statistics.possible_laue))
    if statistics.friedel_found is not None:
        lines.append(row("Unique Friedel pairs found", statistics.friedel_found))
        lines.append(row("Unique Friedel pairs possible", statistics.friedel_possible))
    return lines


def final_structure_heading(title):
    """The heading of the final structure-factor calculation, filled with blanks to 116 characters."""
    return (" Final Structure Factor Calculation for  %s" % title).ljust(116)


def occupancy_sum(non_hydrogen, hydrogen):
    """' Occupancy sum of asymmetric unit = … for non-hydrogen and … for H and D atoms'."""
    return (" Occupancy sum of asymmetric unit = %8.2f for non-hydrogen and %8.2f for H and D atoms"
            % (non_hydrogen, hydrogen))


def weight_line(a, b):
    """' Weight = 1 / [ sigma^2(Fo^2) + ( a * P )^2 + b * P ]   where  P = …', the weights of a cycle."""
    return (" Weight = 1 / [ sigma^2(Fo^2) + ( %6.4f * P )^2 + %6.2f * P ]   where  P = ( Max ( Fo^2, 0 ) + 2 * Fc^2 ) / 3"
            % (a, b))


def _stars(form, value, width):
    """`value` in a field of Fortran's: asterisks where it does not fit."""
    text = form % value
    return text if len(text) == width else "*" * width


def weight_lines(a, b, c=0.0, d=0.0, e=0.0, f=1 / 3.0):
    """The lines of the .lst under a cycle for the weights of WGHT a b c d e f: one line with c = d = e = 0 and f = 1/3, two
    in SHELXL's general form otherwise."""
    from .shelx.write_res import WGHT_F_TOLERANCE          # (write_res imports insfile, which imports this module)
    if c == 0 and d == 0 and e == 0 and abs(f - 1 / 3.0) <= WGHT_F_TOLERANCE:
        return [weight_line(a, b)]
    first, second = (1.0, 0.0) if c == 0 else (0.0, 1.0) if c > 0 else (1.0, -1.0)
    return [" Weight = [%s +%s * exp (%s*s^2 ) ] / [ sigma^2(Fo^2) +%s +%s*P + (%s*P)^2 +%s*s ]"
            % (_stars("%8.2f", first, 8), _stars("%8.2f", second, 8), _stars("%8.2f", c, 8), _stars("%7.4f", d, 7),
               _stars("%7.2f", b, 7), _stars("%6.4f", a, 6), _stars("%7.4f", e, 7)),
            " where s = sin(theta)/lambda  and  P = Max ( %s*Fo^2, 0 ) +%s*Fc^2"
            % (_stars("%8.5f", f, 8), _stars("%8.5f", 1.0 - f, 8))]


ANALYSIS_OF_VARIANCE_HEADING = (" Analysis of variance for reflections employed in refinement"
                                "      K = Mean[Fo^2] / Mean[Fc^2]  for group")


def _row(label, first_end, values, fmt, first_width):
    """A row of the analysis of variance: the label, then the values in columns of 9, the first ending at the
    column `first_end`."""
    cells = [fmt % v for v in values]
    return label.ljust(first_end - first_width) + cells[0].rjust(first_width) + "".join(c.rjust(9) for c in cells[1:])


def analysis_of_variance_lines(analysis):
    """The lines of the analysis of variance after the heading as (blank lines before, line): the table of
    Fc/Fc(max) and the table of the resolution (the heading is `ANALYSIS_OF_VARIANCE_HEADING`, two blank lines
    after it).  The values of the table of the resolution come after those of the Fc/Fc(max) with two blank lines
    between."""
    lines = []
    for k, (label, table, digits) in enumerate((("Fc/Fc(max)", analysis.fc, 3), ("Resolution(A)", analysis.resolution, 2))):
        edges = ["inf" if e == float("inf") else ("%.*f" % (digits, e)) for e in table.edges]
        # the first value ends in column 23 under Fc/Fc(max) and in column 22 under the resolution
        first = 12 if k == 0 else 8
        lines.append((2, " " + label.ljust(len(label) if k else 10)
                      + edges[0].rjust(first) + "".join(e.rjust(8 if e == "inf" else 9) for e in edges[1:])))
        counts = ["%d." % n for n in table.n]
        lines.append((1, " Number in group".ljust(16) + counts[0].rjust(11) + "".join(c.rjust(9) for c in counts[1:])))
        lines.append((1, "GooF".rjust(16) + "".join(("%.3f" % v).rjust(11 if i == 0 else 9) for i, v in enumerate(table.goof))))
        lines.append((1, "K".rjust(14) + "".join(("%.3f" % v).rjust(13 if i == 0 else 9) for i, v in enumerate(table.k))))
        if table.r1 is not None:
            lines.append((1, "R1".rjust(15) + "".join(("%.3f" % v).rjust(12 if i == 0 else 9) for i, v in enumerate(table.r1))))
    return lines


Q_PEAKS_HEADING = " Fourier peaks appended to .res file"
Q_PEAKS_COLUMNS = ("              x       y       z       sof     U      Peak   "
                   "Distances to nearest atoms (including eq.)")
PEAK_DISTANCES_HEADING = " Shortest distances between peaks (including symmetry equivalents)"
PEAK_PAIRS_PER_LINE = 7


def q_peak_row(number, frac, occupancy, height, nearest):
    """A row of the table of the peaks: ' Q1    1   0.4032  0.6234  0.4193   1.00000  0.05    0.78   0.70 C4  0.71 C5 ...'
    (the occupancy as 1 / the multiplicity of the site, not 10 + it as the .res has it; `nearest` is
    [(distance, name)])."""
    line = " %-5s%2d%9.4f%8.4f%8.4f%10.5f%6.2f%8.2f" % (
        "Q%d" % number, 1, frac[0], frac[1], frac[2], occupancy, 0.05, height)
    if nearest:
        line += "   " + "  ".join("%.2f %s" % entry for entry in nearest)
    return line


def peak_distance_lines(pairs):
    """The rows of the table of the shortest distances between peaks: 7 pairs a row (`%7d%4d%6.2f` each)."""
    cells = ["%7d%4d%6.2f" % pair for pair in pairs]
    return ["".join(cells[k:k + PEAK_PAIRS_PER_LINE]) for k in range(0, len(cells), PEAK_PAIRS_PER_LINE)]


def recommended_weights(a, b):
    """' Recommended weighting scheme:  WGHT a b', the values of the WGHT written to the .res."""
    return " Recommended weighting scheme:  WGHT%10.4f%10.4f" % (a, b)


# The AFIX types of the table of default X-H distances, with the element that sets the distance
# (shelx/constraints.py has the classes of the riding groups): the header SHELXL writes and the
# class and element whose room-temperature distance the column gives.
XH_COLUMNS = (
    ("1", "tertiary_xh_site", "C"), ("2", "secondary_xh2_sites", "C"),
    ("3", "terminal_tetrahedral_xh3_sites", "C"), ("4", "secondary_planar_xh_site", "C"),
    ("4[N]", "secondary_planar_xh_site", "N"), ("3[N]", "terminal_tetrahedral_xh3_sites", "N"),
    ("15[B]", "polyhedral_bh_site", "B"), ("8[O]", "terminal_tetrahedral_xh_site", "O"),
    ("9", "terminal_planar_xh2_sites", "C"), ("9[N]", "terminal_planar_xh2_sites", "N"),
    ("16", "terminal_linear_ch_site", "C"))
XH_AFIX_LINE = " AFIX m =    1     2     3     4   4[N]  3[N]  15[B]  8[O]   9   9[N]   16"


def xh_distances(temperature, distances):
    """The lines of `Default effective X-H and X-D distances`: the heading with the temperature in
    Celsius, the AFIX types and the distances `distances` (one per XH_COLUMNS entry, Angstrom)."""
    head = " Default effective X-H and X-D distances for T = %6.1fC " % temperature
    values = " d(X-H) =" + "".join("%6.2f" % d for d in distances)
    return [head, XH_AFIX_LINE, values]


def unit_cell_contents(rows):
    """The lines of `Unit-cell contents from UNIT instruction and atom list resp.` after the
    heading's blank line: the rows are (SFAC label, the UNIT number, the number of atoms in the cell)."""
    return [" %-3s%11.2f%10.2f" % (label.upper(), unit, atoms) for label, unit, atoms in rows]


UNIT_CELL_CONTENTS_HEADING = " Unit-cell contents from UNIT instruction and atom list resp."


# The tables of the atoms and of the parameters of the cycles (step L-6c, docs/findings/listing-atoms.md).
# Each function gives lines without the line feed; the blank lines are the caller's.

ATOM_HEADER = (" ATOM           x        y        z         sof        U11      U22      U33"
               "      U23      U13      U12       Ueq")
ATOM_TITLE_WIDTH = 77


def atom_title(title):
    """The line above the table of the atoms: two blanks and the TITL, filled with blanks to 77 characters."""
    return ("  " + title).ljust(ATOM_TITLE_WIDTH)


def atom_row(name, site, sof, u, ueq=None):
    """A row of the table of the atoms: the name, x y z, the sof, and the six U_ij and Ueq of an atom with a
    U tensor, or the one U of an isotropic atom (`u` has 1 or 6 values; `ueq` is for the tensor)."""
    head = " %-10s%9.5f%9.5f%9.5f%11.5f" % (name, *site, sof)
    if len(u) == 1:
        return head + "%11.5f" % u[0]
    return head + "%11.5f" % u[0] + "%9.5f" * 5 % tuple(u[1:]) + "%10.5f" % ueq


def atom_su_row(first, site_su, sof_su, u_su, ueq_su=None, riding=False):
    """The row of the esds under an atom: the first column (the mean positional esd, Angstrom), the esds of
    x y z, of the sof, of the U_ij and of Ueq (an isotropic atom has one U esd).  A riding atom has no first
    column and no coordinate esds: the row starts at the sof column (the blanks are 38 characters)."""
    start = " " * 38 if riding else "%10.5f%10.5f%9.5f%9.5f" % (first, *site_su)
    tail = "%11.5f" % sof_su + "%11.5f" % u_su[0]
    if len(u_su) > 1:
        tail += "%9.5f" * 5 % tuple(u_su[1:]) + "%10.5f" % ueq_su
    return start + tail


def osf_parameter(number, value, su, shift_over_su):
    """The OSF row of the parameter table in a least-squares cycle."""
    return "%6d%12.5f%12.5f%10.3f    OSF" % (number, value, su, shift_over_su)


def free_variable_parameter(number, value, su, shift_over_su, which):
    return "%6d%12.5f%12.5f%10.3f   FVAR %2d " % (number, value, su, shift_over_su, which)


def atom_parameter(number, value, su, shift_over_su, label, atom):
    """A row of the parameter table for an atom's parameter: `label` is x, y, z, U11 ... U12 (an isotropic
    atom's U is U11) or tors, `atom` the name of the atom."""
    return "%6d%12.5f%12.5f%10.3f   %s" % (number, value, su, shift_over_su,
                                            parameter_field(label, atom).rstrip())


PARAMETER_HEADING = "     N      value        esd    shift/esd  parameter"
CORRELATION_HEADING = " Largest correlation matrix elements"


def no_correlation(limit):
    return " No correlation matrix elements larger than %6.3f" % limit


def correlation_lines(elements):
    """The rows of the table of the largest correlation matrix elements: `elements` are (r, name, other)
    in the order of the table, three columns of equal length filled downwards (the first column from the
    top, then the second); an entry is the value and the two names (the later parameter first, without the
    blank at the end of OSF and EXTI, which the earlier one keeps; a name is the parameter and the atom with a
    blank between), and the first two columns are filled with blanks to 40 characters."""
    texts = ["%10.3f %s / %s" % (r, name.rstrip(), other) for r, name, other in elements]
    rows = -(-len(texts) // 3)
    lines = []
    for r in range(rows):
        parts = [texts[c * rows + r] for c in range(3) if c * rows + r < len(texts)]
        lines.append("".join(part.ljust(40) for part in parts[:-1]) + parts[-1])
    return lines
