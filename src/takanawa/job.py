"""One refinement job, as shelxl runs one: name.ins + name.hkl -> name.res.

What shelxl does around the refinement (docs/findings/command-line.md):
- the file names are the name with .ins, .hkl, .res and .lst appended;
- messages go to the terminal and to name.lst; errors are lines of the form
  ' ** ... **' and still end with exit code 0;
- once name.ins has been opened, name.res is emptied, so a run that stops
  with an error leaves an empty name.res rather than an old one.  name.fcf is
  emptied once the reading (the .ins and the reflections) is done, so an error
  in the reading leaves an old one, and an error in the set-up of the model or
  later leaves an empty one (docs/findings/command-line.md); it is written when
  the refinement is done (LIST 4 or 6, LIST 6 by default: spec §9.4).

The lines of the standard output and of name.lst are those of listing.py and the modules of the sections (spec §9.2,
§9.3; every section and line shelxl writes, as shelxl writes it, D-87; what only takanawa writes is a warning, D-89).
"""

from __future__ import annotations

import os
import re
import sys
import time
from dataclasses import dataclass
from pathlib import Path
from types import SimpleNamespace

from . import __version__, adp, atom_listing, blas, cellsummary, cycle_tables, fcf, fork_blocks, fourier, geometry_listing, gpu, grids, hydrogen_listing, listing, listing_values, native_rows, peaks_listing, reflections, restraint_summary, rfree, rms, variance, weighting
from . import swat as swat_module

gl = geometry_listing       # the tables of the geometry (CONF, RTAB, MPLA, HTAB)
from .refine import NegativeOccupancyError
from .restraints import ADP_COMPONENTS
from .shelx import insfile, lexer, policy
from .shelx.restraints import IDENTITY

# abin, hklf5 and torsion are what a run of ordinary data (HKLF 4, no ABIN, no HFIX 137/147) never uses: they are imported where they are
# used (tests/unit/test_import_light.py says which modules an ordinary run leaves out)


@dataclass
class JobResult:
    res_path: Path
    reflection_report: reflections.Report
    initial: object         # statistics before the first cycle
    cycles: list
    final: object           # statistics of the refined model
    fvar: list[float]
    notes: list[str]
    warnings: list[str]
    refinement: object = None   # the Refinement, for development tools
    difference: object = None   # the fourier.FourierResult of an FMAP 2 (highest peak, deepest hole, Q peaks)
    difference_error: str | None = None     # why there is none, when the calculation failed
    wght_limited: bool = False
    wght: tuple | None = None       # the WGHT suggested for the next run (a, b), as the .res has it
    timing: dict | None = None      # seconds of the rows of the time profile that takanawa measures
    free_variable_su: dict | None = None    # the su of the free variables, where they were made before the final calculation (an L.S. 0 of `--gpu`)
    absolute: object = None         # the absolute_structure.Result of name.lst, for name.cif
    end_warnings: tuple = ()        # takanawa's warnings about the end of the cycles, written after them (SWAT)


class Stop(Exception):
    """An error that ends the run the way shelxl's ' ** ... ** ' errors do."""


class TwstStop(Stop):
    """TWST asks for a twin component that has no reflection: SHELXL writes the heading of `Reflection statistics`, the
    error `** No reflections with given TWST component number **` and its time profile; name.res is empty and name.fcf, which
    SHELXL empties before the first cycle, is left as it was (step T-2, docs/findings/hklf5-abin-twst.md)."""


class AbinStop(Stop):
    """name.fab lacks the A + iB of some classes of the data: SHELXL's first structure-factor calculation lists the first 20
    of them (`No partial structure factors A and B for reflection h k l`) and stops with `** TERMINATED BECAUSE n PARTIAL
    STRUCTURE FACTORS MISSING **`; name.res is the input as a .res (no END), name.fcf is empty (step T-3,
    docs/findings/hklf5-abin-twst.md).  `lines` are the 20 lines, `refinement` the model they were found for (the table of the
    atoms of L.S. 0 and the cycle heading of the others come from it), `n_cycles` the cycles asked for."""

    def __init__(self, count, lines, refinement, n_cycles):
        super().__init__("TERMINATED BECAUSE %d PARTIAL STRUCTURE FACTORS MISSING" % count)
        self.count = count
        self.lines = lines
        self.refinement = refinement
        self.n_cycles = n_cycles


class FabOpenStop(Stop):
    """name.fab, which ABIN reads, is not there: SHELXL stops after the cell contents of name.lst, and writes to the terminal,
    after the line of the systematic absences, a blank line, the error and a blank line; no end frame (step T-3)."""


class ReadStop(Stop):
    """An error that SHELXL gives while it reads the instructions and the data: the terminal has `Read instructions
    and data` before it (and the messages of the reading), name.lst the table of the operators."""


def _hklf5():
    """takanawa.hklf5, imported when a run stops with an error of the reading (what is left of an ordinary run is not asked for it)."""
    from . import hklf5
    return hklf5


class Listing:
    """Lines to the terminal and to name.lst; `stdout_only` and `lst_only` for
    the lines that only one of them has (the clock is on the terminal only).

    The blank lines of name.lst are not written where they are asked for: they wait until the next
    line comes, and `gap(n)` sets how many wait (the count that SHELXL puts in front of that line,
    docs/findings/listing-format.md); a blank line asked for with lst_only() or line() adds one to
    the waiting count, so a table that ends with blank lines leaves them to the next heading's gap.
    A warning (`stars`, `lst_stars`) is written at once, ahead of the waiting blank lines, so it
    stays with the lines before it and never stands between a heading and its blank lines.  The
    terminal's lines carry the blank lines SHELXL writes there and no others (`stdout_only`)."""

    def __init__(self, lst_path, stream=None):
        self.stream = stream if stream is not None else sys.stdout
        self.file = open(lst_path, "w", encoding="latin-1", errors="replace")
        self._blank = 0
        self._extra = 0             # one blank line more than the gap of the next line (extra_blank)
        self._last = ""             # the last line written to name.lst
        self._borrowed = 0          # blank lines that a note (`lst_note`) took from the gap of the next heading
        self._early = []            # the warnings of the reading that the terminal has after `Read instructions and data`

    def line(self, text=""):
        self.stdout_only(text)
        self.lst_only(text)

    def stdout_only(self, text=""):
        print(text, file=self.stream, flush=True)

    def lst_only(self, text=""):
        if not text:
            self._blank += 1
            return
        if self._blank or self._extra:
            self.file.write("\n" * (self._blank + self._extra))
            self._blank = self._extra = 0
        print(text, file=self.file)
        self._last = text

    def gap(self, n):
        """n blank lines before the next line of name.lst (whatever blank lines waited, `extra_blank` stays), less the one that a
        note (`lst_note`) took."""
        self._blank = max(n - self._borrowed, 0)
        self._borrowed = 0

    def extra_blank(self):
        """One blank line more before the next line of name.lst, whatever `gap` asks for: SHELXL's tables of
        the geometry end with a blank line that the heading after them adds to its own (the blank line after
        the heading of an empty CONF table, the one after the last plane of MPLA)."""
        self._extra = 1

    def stars(self, message):
        self.stdout_only(listing.stars(message))
        self.lst_warning(listing.stars(message))

    def early_stars(self, message):
        """A warning of the reading of the instructions: in name.lst at once, on the terminal after the line
        `Read instructions and data` (`flush_early`), where SHELXL's own warnings of the reading stand (all 2259
        lines of its 6610 saved standard outputs; step L-6r).  The names that OMIT does not find are in name.lst
        alone, and a blank line stands between them and the count of them, as SHELXL has it."""
        if message.startswith("Unknown atom "):
            self.apart_from_lines_above()
            self.lst_warning(listing.stars(message))
            return
        if message.startswith("Warning: no match for ") and self._last.startswith(" ** Unknown atom "):
            self.lst_warning("")
        self.lst_warning(listing.stars(message))
        self._early.append(listing.stars(message))

    def early_note(self, text):
        """A line of takanawa's own about the reading that is no warning (`SIMU without atom names ...`): in name.lst
        as `lst_note` writes it, on the terminal with the warnings of `early_stars`."""
        self.lst_note(" " + text)
        self._early.append(" " + text)

    def flush_early(self):
        """The warnings of `early_stars` on the terminal (the run stops before the line, or it is written)."""
        for text in self._early:
            self.stdout_only(text)
        self._early.clear()

    def lst_note(self, text):
        """A line of takanawa's own in name.lst only that is no warning (the `GPU:` line): a paragraph of its own, with a blank line
        before it (written now, ahead of the waiting blank lines) and a blank line after it, which is one of the blank lines of the
        heading that comes next (`gap`): the blank lines between the two lines that shelxl writes next to each other stay as many as
        shelxl's, which the format checks count (listing_format_check).  The blank line is borrowed only when a blank line was
        written before the note (after a warning there is none, and the heading keeps all of its own); a borrowing that no
        heading took (the run stops before it) is given back by `end_borrowing`."""
        wrote = self.apart_from_lines_above()
        self.lst_warning(text)
        self._borrowed = 1 if wrote else 0

    def end_borrowing(self):
        """No heading comes that would take the blank line of a note (the run stopped): the next `gap` is what it asks for."""
        self._borrowed = 0

    def lst_stars(self, message):
        """A ' ** ... ** ' line in name.lst only (shelxl writes some warnings there alone)."""
        self.lst_warning(listing.stars(message))

    def lst_warning(self, text):
        print(text, file=self.file)
        self._last = text

    def apart_from_lines_above(self):
        """A blank line in name.lst before the warnings that follow, unless the last line is blank or a warning
        already (a warning is written ahead of the waiting blank lines, so under a table's last row it would
        otherwise stand with no blank line between).  Whether a blank line was written."""
        if self._last.strip() and not self._last.lstrip().startswith("**"):
            self.lst_warning("")
            return True
        return False

    def flush(self):
        """What is still in the buffers of name.lst and of the terminal, written out (before a fork)."""
        self.file.flush()
        flush = getattr(self.stream, "flush", None)
        if flush is not None:
            flush()

    def close(self):
        self.file.close()


def input_echo(text, cell):
    """The lines shelxl writes to name.lst from the .ins before it reads it
    (docs/findings/listing-basics.md, section 1): every line up to HKLF, or up to a MORE 0 (which
    is written, and ends the echo, and so does an EQIV that defines a number again), with the cell summary `cell`
    after the UNIT line.  Raises the
    lexer's LexError for an .ins that cannot be read."""
    out = []
    equivalents = set()
    in_fragment = False     # inside FRAG ... FEND, whose lines are not read as EQIV (insfile.fragment_ids)
    for record in lexer.lex(text):
        out.extend(listing.echo(line) for line in record.lines)
        if record.kind != lexer.INSTRUCTION:
            continue
        if record.keyword == "FRAG":
            in_fragment = True
        elif record.keyword == "FEND":
            in_fragment = False
        if record.keyword == "EQIV" and record.words and not in_fragment and re.fullmatch(r"\$\d+", record.words[0]):
            # an EQIV that defines a number again is an error of the reading: the echo ends with its line
            # (`** EQIV $CODE ALREADY DEFINED **`; step L-6r, the survey input `eqiv`).  The number is read as
            # restraints.py reads it: $01 is $1
            number = int(record.words[0][1:])
            if number in equivalents:
                break
            equivalents.add(number)
        if record.keyword == "UNIT" and cell is not None:
            out += ["", listing.cell_summary(cell.volume, cell.f000, cell.mu, cell.cell_wt, cell.rho), ""]
        if record.keyword == "HKLF":
            break
        if record.keyword == "MORE" and record.words and _is_zero(record.words[0]):
            break
    return out


def _is_zero(word):
    try:
        return float(word.replace("D", "E").replace("d", "e")) == 0.0
    except ValueError:
        return False


def _input_listing(text):
    """input_echo for the .ins text; without the cell summary when the .ins does not give one, and
    nothing when the .ins cannot be read (the reading then reports the error)."""
    try:
        cell = cellsummary.summary(insfile.read(text))
    except Exception:       # noqa: BLE001 - the summary is a line of the listing, the reading reports errors
        cell = None
    try:
        return input_echo(text, cell)
    except lexer.LexError:
        return []


# shelxl compares the cell contents from UNIT with the atoms of the .ins, one SFAC
# entry at a time; a difference above CONTENTS_TOLERANCE in any entry gives this
# line in name.lst only, and on the terminal too with an ACTA (docs/findings/unit.md, acta.md)
CONTENTS_TOLERANCE = 0.1
CONTENTS_WARNING = "Cell contents from UNIT instruction and atom list do not agree"


def cell_contents_warning(model):
    """The line shelxl writes to name.lst when the UNIT contents and the atoms of the
    cell differ (CONTENTS_WARNING), or None.  The contents of an SFAC entry are the
    occupancies times the multiplicities of the sites, for the atoms of the .ins and
    for the Q peaks before HKLF (shelxl counts those; the ones after END are not
    read).  Without one UNIT number per SFAC entry shelxl stops: not checked here."""
    ins = model.ins
    if len(ins.unit) != len(ins.sfac):
        return None
    xs = model.xray_structure
    contents = fcf.atom_contents(ins, xs)
    if any(abs(c - n) > CONTENTS_TOLERANCE for c, n in zip(contents, ins.unit)):
        return CONTENTS_WARNING
    return None


def _name_fin_requests_stop(stop_file):
    """The check made after each cycle: True when stop_file exists, and then the file
    is removed, as shelxl does when it stops (its contents do not matter)."""
    def requested():
        if stop_file is None or not Path(stop_file).exists():
            return False
        Path(stop_file).unlink()
        return True
    return requested


def _empty(path):
    if path is not None:
        Path(path).write_text("")


def _check_hklf_matrix(ins):
    """The lines of the warnings about the matrix, sm, m and the number after m of HKLF; a singular matrix stops, in SHELXL's
    words (docs/findings/hklf-matrix.md)."""
    hklf = ins.hklf
    if not hklf:
        return []
    messages = []
    matrix = ins.hklf_matrix
    if matrix is not None:
        determinant = reflections.hklf_determinant(matrix)
        if abs(determinant) < reflections.HKLF_SINGULAR:
            raise ReadStop("HKLF MATRIX SINGULAR")
        if determinant < 0:
            messages.append("Warning: HKLF matrix changes hand of axes")
    if ins.hklf_format in (4, 5) and (len(hklf) > 12 and hklf[12] != 0 or len(hklf) > 13):
        messages.append("Warning: the numbers after sm on HKLF (m and what follows it) have no effect with HKLF %d"
                        % ins.hklf_format)
    return messages


def _check_zero_index(report):
    """SHELXL takes a transformed index of 0 0 0 (a row whose h' is within the limit of it) as a reflection; takanawa does not."""
    if report.zero_index:
        raise policy.Refused(["takanawa does not support an HKLF matrix that takes a reflection to 0 0 0"])


def refine_files(ins_path, hkl_path=None, res_path=None, n_cycles=None,
                 merge_algorithm="shelx", disp_defaults=None, log=None,
                 strict=False, warn=None, on_data=None, warn_lst=None,
                 stop_file=None, fcf_file=None, restraint_tables=None, experimental_twin=False,
                 on_exti_warning=None, on_model=None, on_merg_warning=None, fab_path=None, note=None, on_swat_warning=None,
                 on_hklf_warning=None):
    """Refine as SHELXL would for `L.S. n` (or `n_cycles`) and write the .res.

    strict: refuse what spec §5 says takanawa does not do (the takanawa
    command does this; development tools may read anything they can build).
    on_data(report) is called once the reflections are read and merged, before
    the first cycle.  The statistics written to the .res are those of the
    refined model, as in SHELXL's final structure-factor calculation.
    warn_lst(message) gets the warnings that SHELXL writes to name.lst only
    (the cell contents, after the statistics).
    on_model(model, contents_warning) is called after on_data with the model built and the warning
    about the cell contents, or None (the sections of name.lst that need only the model).
    stop_file (name.fin): a file of that name that is there when the .ins is
    opened is removed and does not stop the run; one that appears during the
    run stops it after the cycle in progress, and is removed (docs/findings/stop-fin.md).
    fcf_file (name.fcf) is emptied once the reading is done (see the module
    docstring; docs/findings/command-line.md).
    fab_path (name.fab, next to the .ins unless given) is read when the .ins has an ABIN that uses it (abin.py).
    note(message) gets the lines of takanawa's own about the reading that are no warnings (restraint_warnings).
    """
    from .refine import Refinement, find_bad_ueq_dependence
    from .shelx import build, write_res

    timing = {}
    started = time.perf_counter()
    ins_path = Path(ins_path)
    hkl_path = Path(hkl_path) if hkl_path else ins_path.with_suffix(".hkl")
    fab_path = Path(fab_path) if fab_path else ins_path.with_suffix(".fab")
    res_path = Path(res_path) if res_path else ins_path.with_suffix(".res")
    if res_path.resolve() == ins_path.resolve():
        raise ValueError("refusing to overwrite the input %s" % ins_path)

    text = ins_path.read_text(encoding="latin-1")
    if stop_file is not None:
        # shelxl removes a name.fin that is there once the .ins is open (I-15)
        Path(stop_file).unlink(missing_ok=True)
    warnings = []
    # the reading of the .ins: what is wrong with the text itself stops here, with the old
    # name.fcf in place
    parsed = insfile.read(text)
    hklf_messages = _check_hklf_matrix(parsed)      # (before takanawa's own refusals: SHELXL stops here)
    if strict:
        verdict = policy.check(parsed)
        warnings = verdict.warnings
        if warn:
            for w in warnings:
                warn(w)
        if verdict.errors:
            raise policy.Refused(verdict.errors)
    for message in hklf_messages:
        warnings.append(message)
        if on_hklf_warning:
            on_hklf_warning(message)
        elif warn:
            warn(message)
    if not hkl_path.exists():
        raise Stop("CANNOT OPEN FILE %s" % hkl_path.name)
    # shelxl reads the reflections next (NO REFLECTION DATA), then finds the Ueq dependence
    # and the riding group that holds a heavy atom, all with the old name.fcf in place; it
    # sets the model up (an AFIX group that does not fit stops there, name.fcf emptied) and
    # empties name.fcf after that (docs/findings/command-line.md)
    read_started = time.perf_counter()
    after_parsed = {id(record) for record in parsed.after_hklf}
    hklf5_mode = policy.is_hklf5(parsed)
    hklf5_lines = None          # the lines of an HKLF 5 file (hklf5.read)
    hklf5_error = None          # a line SHELXL stops at: raised after the connectivity table, where SHELXL has it
    raw = None
    if hklf5_mode:
        from . import hklf5
        basf_values = [word for record in parsed.by_keyword("BASF") if id(record) not in after_parsed
                       for word in record.words]
        has_basf = any(id(record) not in after_parsed for record in parsed.by_keyword("BASF"))
        try:
            hklf5_lines = hklf5.read(hkl_path.read_text(encoding="latin-1"), len(basf_values) if has_basf else None)
        except hklf5.FormatError as e:
            hklf5_error = e
        except hklf5.Unsupported as e:
            raise policy.Refused([str(e)]) from None
        if hklf5_lines is not None and has_basf and len(basf_values) > hklf5_lines.n_domains - 1:
            # shelxl takes the extra BASF values as parameters; D-130 refuses them
            raise policy.Refused(["takanawa does not support more BASF values (%d) than the domains of the HKLF 5 "
                                  "data less one (%d: the largest batch number is %d)"
                                  % (len(basf_values), hklf5_lines.n_domains - 1, hklf5_lines.n_domains)])
    else:
        raw = reflections.read_hklf4(hkl_path.read_text(encoding="latin-1"),
                                     build.crystal_symmetry(parsed))
    timing["Read intensity data, sort/merge etc."] = time.perf_counter() - read_started
    bad_ueq = find_bad_ueq_dependence(parsed)
    if bad_ueq is not None:
        raise Stop("BAD Ueq DEPENDENCE FOR %s" % bad_ueq)
    if parsed.riding_error is not None:
        raise parsed.riding_error

    try:
        model = build.build(text, disp_defaults=disp_defaults)
    except Exception as e:
        # SHELXL sets up the connectivity after the reading, and has emptied name.fcf
        # by then, so an error here leaves it empty (docs/findings/command-line.md);
        # a few of its checks of the AFIX groups are still part of the reading
        if not getattr(e, "reading", False):
            _empty(fcf_file)
        raise
    if strict and model.unsupported:
        raise policy.Refused(model.unsupported)
    ins = model.ins
    ignored = {id(record) for record in ins.after_hklf}
    if (strict and not hklf5_mode and any(id(record) not in ignored for record in ins.by_keyword("TWIN"))
            and model.xray_structure.space_group().is_centric()
            and not policy.is_general_twin(ins)):
        raise policy.Refused(["TWIN with centrosymmetric symmetry is not verified yet"])
    if strict and not hklf5_mode and policy.is_general_twin(ins):
        from . import twin as twin_module
        matrix, number = policy.general_twin(ins)
        pair = twin_module.equivalent_components(model.xray_structure.space_group(), matrix, number)
        if pair is not None:
            raise policy.Refused(["TWIN components %d and %d are related by a symmetry operation of the space group, so they have "
                                  "the same intensities and BASF cannot be determined (SHELXL's values there are not verified)"
                                  % pair])
    abin_wanted = policy.abin_used(parsed)
    if abin_wanted:
        if not hklf5_mode and not (strict or experimental_twin) and any(
                id(record) not in ignored and not policy.is_inversion_twin(record.words) for record in ins.by_keyword("TWIN")):
            # (a development tool that skips the policy, and does not ask for the general twin, must not give a TWIN of another
            # law one A + iB for the index of the measurement: the lines of a general twin have A + iB of their own,
            # native_rows.twin_partial)
            raise ValueError("ABIN with a TWIN other than the inversion twin is not supported")
        if strict and model.xray_structure.space_group().is_centric() and ins.latt is not None and ins.latt < 0:
            # (a centre written as SYMM with LATT -n: whether shelxl takes A + iB as for LATT n was not compared)
            raise policy.Refused(["takanawa does not support ABIN with a centre of symmetry that SYMM gives (LATT < 0) yet"])
        if strict and model.torsion_groups:
            raise policy.Refused(["takanawa does not place the hydrogen atoms of CH3 and OH groups without coordinates "
                                  "(HFIX 137, 147, ...) with a difference map from data with ABIN yet"])
    from .restraints import same_element_warnings
    from . import restraint_warnings
    line_warnings, line_notes = restraint_warnings.messages(ins, model)
    for message in same_element_warnings(ins) + line_warnings + list(model.axis_warnings):
        warnings.append(message)
        if warn:
            warn(message)
    if note:
        for message in line_notes:
            note(message)
    if any(abs(atom.part) > 26 for atom in ins.atoms):
        # the names of a PART beyond 26 have no letter (listing.part_mark); SHELXL's form was not seen (step L-6r)
        message = ("Warning: the names of the atoms of a PART beyond 26 have no letter (SHELXL's form was not seen)")
        warnings.append(message)
        if warn:
            warn(message)
    after_hklf = {id(record) for record in ins.after_hklf}
    exti_records = [record for record in ins.by_keyword("EXTI")
                    if id(record) not in after_hklf]
    exti_value = None       # the EXTI of the .ins (a negative one is 0), read once
    if exti_records:
        words = exti_records[-1].words
        exti_value = max(0.0, float(words[0].replace("D", "E").replace("d", "e"))) if words else 0.0
        if exti_value > 1.0:
            message = "Warning: unusual EXTI or SWAT parameter warning condition not verified for EXTI > 1"
            warnings.append(message)
            if on_exti_warning:
                on_exti_warning(message)
            elif warn:
                warn(message)
    swat_words = [record.words for record in ins.by_keyword("SWAT") if id(record) not in after_hklf]
    if (swat_words and len(swat_words[-1]) <= 2 and all(insfile.is_number(word) for word in swat_words[-1])
            and swat_module.unusual(*swat_module.read_words(swat_words[-1]))):
        warnings.append(swat_module.UNUSUAL_WARNING)
        if on_swat_warning:
            on_swat_warning(swat_module.UNUSUAL_WARNING)
        elif warn:
            warn(swat_module.UNUSUAL_WARNING)
    if restraint_tables is not None:
        from . import bond_listing
        from .shelx import connectivity
        graph = connectivity.build(ins, model.xray_structure)
        restraint_tables.bond_graph = graph
        restraint_tables.model = model
        has_bond_h = any(r.keyword == 'BOND' and any(word.upper() == '$H' for word in r.words)
                         for r in ins.records if id(r) not in {id(item) for item in ins.after_hklf})
        restraint_tables.bond_hydrogen_images = []
        restraint_tables.bond_hydrogens = (bond_listing.hydrogen_neighbours(
            graph, restraint_tables.bond_hydrogen_images) if has_bond_h else None)
        # for name.cif, which also takes the atoms that are bonded as the model starts (the parameters move later)
        restraint_tables.cif_hydrogens = None
        restraint_tables.cif_hydrogens_error = None
        if ins.acta is not None:
            try:
                restraint_tables.cif_hydrogens = (restraint_tables.bond_hydrogens if has_bond_h
                                                  else bond_listing.hydrogen_neighbours(graph))
            except Exception as error:      # noqa: BLE001 - only name.cif needs them: the refinement goes on
                restraint_tables.cif_hydrogens_error = "%s: %s" % (type(error).__name__, error)
        restraint_tables.bond_operators = bond_listing.Operators(ins)
        radius_notes = {}
        # the equivalents that only a restraint names (DFIX C1 C2_$1) are in the legend as well
        restraint_tables.bond_operators.used_ops.update(
            listing_values.restraint_operations(ins, warn=restraint_tables.out.early_stars))
        restraint_tables.bond_operators.used_ops.update(geometry_listing.htab_operations(ins))
        # shelxl leaves three blank lines after the echo of the .ins; with MORE 0 it writes no
        # connectivity table (the legend only when an equivalent is named)
        restraint_tables.out.gap(3)
        more0 = listing_values.listing_level(ins) == 0
        lines = bond_listing.connectivity_lines(graph, restraint_tables.bond_operators,
                                                radius_notes)
        if more0:
            lines = restraint_tables.bond_operators.legend()
        for line in lines:
            restraint_tables.out.lst_only(line)
        if more0 and lines:
            # the legend of the equivalents without the connectivity table is not seen in a SHELXL listing
            restraint_tables.out.early_stars("Warning: the legend of the equivalent atoms written for MORE 0 "
                                       "(SHELXL's form is not verified)")
        for text in bond_listing.note_lines(radius_notes, 'connectivity table'):
            restraint_tables.out.early_stars(text)
        uncertain_order = bond_listing.order_warnings(graph, restraint_tables.bond_operators)
        if uncertain_order:
            restraint_tables.out.early_stars('Warning: connectivity equal-distance order not verified: '
                                       + bond_listing.summarize_warnings(uncertain_order))
        uncertain_operators = bond_listing.operator_order_warnings(
            graph, restraint_tables.bond_operators, equal_distances=bool(uncertain_order))
        if uncertain_operators:
            restraint_tables.out.early_stars('Warning: symmetry operator numbering not verified: '
                                       + bond_listing.summarize_warnings(uncertain_operators))
        restraint_tables.configure(ins, model.xray_structure, model.sadi_restraints)
        restraint_tables.write_summary(model)
        restraint_tables.write_floating_origin(model)
    prepare_started = time.perf_counter()
    hklf5_set = None
    merg_message = False
    if hklf5_mode:
        if any(id(record) not in after_parsed for record in parsed.by_keyword("TWIN")):
            raise ReadStop("ILLEGAL TWIN/HKLF COMBINATION")     # SHELXL: whatever the TWIN is, before the MERG message
        if parsed.merg != 0:
            # SHELXL does not merge HKLF 5 data; it says so unless MERG 0 is written (before it reads the lines)
            message = "MERG code changed to 0 for compatibility with HKLF and BASF parameters"
            warnings.append(message)
            merg_message = True
            if on_merg_warning:
                on_merg_warning(message)
            elif warn:
                warn(message)
        if hklf5_error is not None:
            raise hklf5_error
        if model.torsion_groups:
            raise policy.Refused(["takanawa does not place the hydrogen atoms of CH3 and OH groups without coordinates "
                                  "(HFIX 137, 147, ...) with a difference map from HKLF 5 data yet"])
        from . import hklf5
        hklf5_set, report = hklf5.prepare(hklf5_lines, model.xray_structure.crystal_symmetry(), model.wavelength,
                                          reflections.options_for(model))
        fo_sq = hklf5_set.fo_sq
        report.merg_message = merg_message
        _check_zero_index(report)
        if has_basf and (parsed.ls_cycles or 0) > 0:
            empty = hklf5_set.domains_without_lines(len(basf_values))
            if empty:
                raise policy.Refused(["takanawa does not support a BASF to refine when no line of its domain is left: no line of "
                                      "batch +-%d is kept (the file has none, or SHEL and OMIT leave none) for BASF %d "
                                      "with HKLF 5 yet" % (empty[0], empty[0] - 1)])
        unverified = hklf5_set.groups_not_verified() if has_basf and (parsed.ls_cycles or 0) > 0 else None
        if unverified is not None:
            message = ("Warning: %d groups of the HKLF 5 data have two or more components of batch 1 or -1 and an "
                       "observation of another batch (the first at line %d of the reflection file): the su of BASF is not "
                       "verified for them" % unverified)
            warnings.append(message)
            if warn:
                warn(message)
    else:
        options = reflections.options_for(model, merge_algorithm=merge_algorithm)
        fo_sq, report = reflections.prepare(raw, model.wavelength, options)
        _check_zero_index(report)
    if report.n_beyond_limit:
        # SHELXL takes them out without a word on the terminal (only name.lst counts them); 0.5.0 used them
        message = ("Warning: %d reflection(s) with sin(theta) > 1 for the wavelength of CELL rejected"
                   % report.n_beyond_limit)
        warnings.append(message)
        if warn:
            warn(message)
    fo_all = fo_sq          # the merged reflections as they are: the refinement's (fo_sq) and, with R_free, the free ones
    free_set = None
    if hklf5_set is None and rfree.free_every(parsed):
        # L.S. n -m (docs/findings/rfree.md): every m-th reflection of the .fcf's order is left out of the refinement
        free_set = rfree.split(fo_all, rfree.free_every(parsed))
        fo_sq = free_set.work
    elif hklf5_set is None and rfree.flags_from_batches(parsed):
        # L.S. n -1: the reflections whose measurements all have a negative batch number in the file
        numbers = reflections.read_batch_numbers(hkl_path.read_text(encoding="latin-1"))
        measured, places = reflections.read_array(raw, model.wavelength, options.hklf_matrix)
        numbers = None if numbers is None else numbers[places]
        free_set = rfree.FreeSet(fo_all, rfree.batch_free_mask(measured, numbers, fo_all))
        fo_sq = free_set.work
    # the instructions: everything up to here but the reading of the intensities
    timing["Read and process instructions"] = (prepare_started - started
                                               - timing["Read intensity data, sort/merge etc."])
    timing["Read intensity data, sort/merge etc."] += time.perf_counter() - prepare_started
    # TWST: the component of `Reflection statistics`, and whether it has no reflection (SHELXL stops after the heading, with
    # name.fcf not yet emptied: it is emptied before the first cycle)
    if hklf5_set is not None:
        from . import hklf5
        twst_component, twst_stop = listing_values.hklf5_twst(hklf5_set, parsed, has_basf)
        # (a component without a line stops, as SHELXL does, whatever the data are: the counts are not asked for)
        reason = None if twst_stop else hklf5.twst_not_verified(hklf5_set, twst_component)
        if reason is not None:
            raise policy.Refused([reason])
    else:
        _, twst_stop = reflections.hklf4_twst(parsed)
    if not twst_stop:
        _empty(fcf_file)
    if model.torsion_groups and hklf5_set is None:
        from . import torsion
        torsion.place(model, fo_sq)         # the torsion angle of the HFIX 137, 147 groups
    for h in report.omit_hkl_not_found:
        # shelxl matches only the representative (spec §7, D-24); of HKLF 5 data only the index of a line as written
        message = ("Warning: OMIT %d %d %d removed no reflection (it must be the index of a line of the data as "
                   "written)" % h if hklf5_set is not None else
                   "Warning: OMIT %d %d %d removed no reflection (it must be the "
                   "representative of its class, the largest (l, k, h), and the "
                   "class must be in the data)" % h)
        warnings.append(message)
        if warn:
            warn(message)
    if on_data is not None:
        # the statistics of the reflections for name.lst: only the listing wants them
        try:
            if hklf5_set is not None:
                (report.statistics, report.statistics_heading,
                 report.twst_stop) = listing_values.hklf5_statistics_of(hklf5_set, ins, has_basf)
            else:
                (report.statistics, report.statistics_heading,
                 report.twst_stop) = listing_values.reflection_statistics_of(fo_all, ins)
        except Exception as e:      # noqa: BLE001 - a line of the listing only
            report.statistics_error = "%s: %s" % (type(e).__name__, e)
        on_data(report)
    if twst_stop:
        # SHELXL stops after the heading of the statistics (the listing has it when it is written)
        raise TwstStop(reflections.TWST_STOP)
    contents = cell_contents_warning(model)
    if contents is not None:
        warnings.append(contents)
        if warn_lst:
            warn_lst(contents)
    if on_model is not None:
        on_model(model, contents)
    partial = _partial_factors(fab_path, model) if abin_wanted else None
    if n_cycles is None:
        n_cycles = ins.ls_cycles or 0
    damping, limse = ins.damp
    extinction = None
    if exti_value is not None:
        from cctbx import xray
        extinction = xray.shelx_extinction_correction(
            model.xray_structure.unit_cell(), model.wavelength, exti_value)
        extinction.grad = True
    swat_records = [record for record in ins.by_keyword("SWAT")
                    if id(record) not in after_hklf]
    swat = None
    if swat_records:
        if len(swat_records) != 1 or len(swat_records[-1].words) > 2 or not all(
                insfile.is_number(word) for word in swat_records[-1].words):
            # the policy refuses these in the takanawa command; a development tool that skips
            # it (strict=False) must not take a second SWAT or a word that is no number for one
            raise ValueError("SWAT: expected one instruction with at most two numbers")
        swat = swat_module.Swat(*swat_module.read_words(swat_records[-1].words))
    twin_records = [record for record in ins.by_keyword("TWIN")
                    if id(record) not in after_hklf]
    basf_records = [record for record in ins.by_keyword("BASF")
                    if id(record) not in after_hklf]
    twin_components = ()
    twin_law_rows = None
    if twin_records:
        from cctbx import sgtbx, xray
        general_twin = experimental_twin or (strict and policy.is_general_twin(ins))
        if general_twin:
            if (experimental_twin and strict) or len(twin_records) != 1:
                raise ValueError("experimental TWIN requires one instruction and strict=False")
            from .twin import components_of, law_rows
            words = twin_records[0].words
            if len(words) not in (9, 10):
                raise ValueError("experimental TWIN requires an explicit matrix")
            matrix = [float(word.replace('D', 'E').replace('d', 'e')) for word in words[:9]]
            number = float(words[9].replace('D', 'E').replace('d', 'e')) if len(words) == 10 else 2.0
            if not number.is_integer():
                raise ValueError("invalid twin component count")
            fractions = ([float(word.replace('D', 'E').replace('d', 'e'))
                          for record in basf_records for word in record.words]
                         if basf_records else None)
            twin_components = components_of(matrix, int(number), fractions)
            twin_law_rows = law_rows(matrix, int(number))
        elif len(twin_records) != 1 or not policy.is_inversion_twin(twin_records[0].words):
            # the policy refuses these in the takanawa command; a development tool that skips
            # it (strict=False) must not take another matrix, or a second TWIN, for the inversion
            raise ValueError("TWIN: only the inversion twin with two components is verified "
                             "(%s)" % " ".join(["TWIN", *twin_records[0].words]))
        else:
            value = float(basf_records[0].words[0].replace("D", "E").replace("d", "e")) if basf_records else 0.5
            component = xray.twin_component(
                sgtbx.rot_mx((-1, 0, 0, 0, -1, 0, 0, 0, -1)), value, bool(basf_records))
            twin_components = (component,)
    if strict and twin_law_rows is not None:
        import numpy as np
        from . import twin as twin_module
        from .reflections import representatives
        base = representatives(np.array(list(fo_sq.indices()), dtype=np.int64).reshape(-1, 3), fo_sq.space_group(),
                               not fo_sq.anomalous_flag())
        matrix, number = policy.general_twin(ins)
        pair = twin_module.equivalent_components(model.xray_structure.space_group(), matrix, number, base)
        if pair is not None:
            raise policy.Refused(["TWIN components %d and %d are related by a symmetry operation of the space group, so they have "
                                  "the same intensities and BASF cannot be determined (SHELXL's values there are not verified)"
                                  % pair])
        # (counted on the merged data before the reflections whose every component is absent are left out, the free ones among them)
        ties = report.noisy_twin_ties
        if ties:
            raise policy.Refused(["TWIN with a matrix whose numbers are not integers or multiples of 1/16 makes %d component indices within "
                                  "%g of a half (x.5; %g where a number of the matrix has five decimals or more): whether SHELXL rounds "
                                  "them up or down depends on the last digit of its single precision, which was not found "
                                  "(docs/findings/twin.md); write the matrix with integers or with halves, quarters, ... "
                                  "(multiples of 1/16)" % (ties, twin_module.TIE_DISTANCE, twin_module.TIE_DISTANCE_LONG)])
        count = report.uncertain_twin_lines
        if count:
            raise policy.Refused(["TWIN with a matrix whose numbers are not integers makes %d component indices on a plane or "
                                  "axis of the systematic absences that are neither integers nor halves: what SHELXL does "
                                  "with them was not found (docs/findings/twin.md)" % count])
    refinement = Refinement(model, fo_sq, damping=damping, limse=limse,
                            extinction=extinction, twin_components=twin_components, twin_law_rows=twin_law_rows, swat=swat,
                            hklf5=hklf5_set,
                            basf=[float(word.replace("D", "E").replace("d", "e")) for word in basf_values]
                            if hklf5_set is not None and has_basf else None,
                            abin=partial, free=free_set)
    refusal = refinement.extra_parameters_refusal()
    if refusal is not None:
        raise policy.Refused([refusal])
    if refinement.bloc is not None and warn is not None:
        for message in refinement.bloc_warnings(n_cycles):
            warn(message)
    if partial is not None:
        # (the reflections of the refinement: shelxl asks for the A + iB of the classes that they are in, not of those that only free
        # reflections of R_free are in, which have none; docs/findings/rfree.md, ABIN)
        entries = _classes_without_partial_factors(partial, fo_sq, hklf5_set, model, twinned=bool(twin_components),
                                                   law_rows=twin_law_rows)
        if entries:
            _stop_for_missing_factors(refinement, entries, n_cycles, res_path)
    # for `--gpu`: the structure is known, so the card is wanted or not before the first evaluation (gpu.plan)
    if gpu.wanted():
        gpu.plan(n_cycles, refinement.single.reason,
                 native_rows.LIB is not None and blas.ssyrk() is not None and native_rows.usable(refinement.ls),
                 refinement.n_parameters, refinement.ls.observations.fo_sq.size(), fork_blocks.SETTINGS.workers,
                 final_su=_final_su_is_asked(refinement), conjugate_gradients=refinement.ls.cg is not None)
    initial = refinement.evaluate()
    cycles = refinement.run(n_cycles, callback=log,
                            should_stop=_name_fin_requests_stop(stop_file))
    end_warnings = []
    if swat is not None and swat.undetermined(len(refinement.cycles)):
        end_warnings.append(swat_module.UNDETERMINED_WARNING)
    warnings += end_warnings
    final = refinement.evaluate()
    free_su = None
    if n_cycles == 0 and gpu.wanted() and gpu.PLAN.state is None:
        # an L.S. 0 that asks for the su of the free variables is the matrix of the final su alone, which `--gpu` makes on the card where
        # the structure is big enough for it (`gpu.plan` has not said otherwise): made here, where nothing else is written, so that the
        # .lst says that the card was used (or not) above the final calculation and not where the listing first asks for the su.  The
        # su are kept for the listing (the matrix is not made twice), and the state of the final structure is made again, as the matrix
        # changes what the .res and the .fcf are made from (Fc^2 and the weights with the scale of its own build).
        try:
            free_su = refinement.free_variable_su()
        except Exception:       # noqa: BLE001 - the listing asks again and says what is the matter, as it does without `--gpu`
            pass
        final = refinement.evaluate()
    fvar = refinement.fvar()
    osf_input = model.free_variables[0] if model.free_variables else 1.0
    if n_cycles == 0 and osf_input > 0 and not policy.is_osf_one(osf_input):
        # at L.S. 0 SHELXL keeps the osf of the input (unless it is 1.0 in single precision,
        # which it estimates; not reproduced yet) and takes R1 and the statistics with it
        # (docs/findings/ls0-and-sigma0.md)
        final = refinement.statistics_at_osf(osf_input ** 2)
        fvar[0] = osf_input
    k_res = (osf_input ** 2 if n_cycles == 0 and osf_input > 0 and not policy.is_osf_one(osf_input)
             else None)
    if swat is not None and n_cycles > 0:
        # the calculation after the cycles has the multiplier of the limited spacing (swat.py),
        # which the cycles had not: SHELXL takes its statistics and its .fcf as an L.S. 0 run
        # at the osf of the last cycle does
        k_res = fvar[0] ** 2
        final = refinement.statistics_at_osf(k_res)
    refinement.k_res = k_res
    if free_set is not None:
        final.free = refinement.free_statistics(final.r1_scale)
    fourier_started = time.perf_counter()
    difference, difference_error = _difference_map(refinement, k_res)
    timing["Fourier summations"] = time.perf_counter() - fourier_started
    timing.update(getattr(refinement, "timing", {}))
    peaks = None
    if fourier_map_is_made(refinement) and difference_error is None:
        peaks = write_res.peak_lines(difference)
    suggested_wght, wght_limited = weighting.suggest_for_with_limit(refinement)
    htab_lines = _htab_for_res(refinement, restraint_tables)
    tail = write_res.tail_lines(
        ins.title, stats=final, n_restraints=refinement.n_restraints,
        restrained_goof=refinement.listed_restrained_goof(final),
        wght=suggested_wght, peaks=peaks, htab=htab_lines)
    res_path.write_text(write_res.write(ins, refinement.stored_structure(), fvar, tail,
                                        res_name=res_path.name,
                                        extinction=extinction.value if extinction is not None else None,
                                        swat=swat.values if swat is not None else None,
                                        basf=([f.value for f in refinement.twin_fractions] if hklf5_set is not None
                                              else [c.value for c in twin_components] if general_twin
                                              else twin_components[0].value)
                                        if basf_records and (twin_components or hklf5_set is not None) else None),
                        encoding="latin-1")
    return JobResult(res_path=res_path, reflection_report=report,
                     initial=initial, cycles=cycles, final=final, fvar=fvar,
                     notes=model.notes, warnings=warnings, refinement=refinement,
                     difference=difference, difference_error=difference_error,
                     wght_limited=wght_limited, wght=tuple(suggested_wght), timing=timing, free_variable_su=free_su,
                     end_warnings=tuple(end_warnings))


def _final_su_is_asked(refinement):
    """Whether the .lst of a run without a cycle (L.S. 0) writes an su that only the matrix of the final structure gives: that of the free
    variables, which the listing writes when the run solves the full matrix (`_final`; not with CGLS).  The su of the atoms and of the
    geometry are not written without a cycle (`listing_values.su_written`).  The card makes that matrix only for such a run (`gpu.plan`)."""
    return bool(refinement.free_variables()) and listing_values.esds_solved(refinement.model.ins)


def _partial_factors(fab_path, model):
    """The A + iB of name.fab (abin.PartialFactors) for ABIN: SHELXL opens the file after the cell contents of name.lst
    (`** CANNOT OPEN FILE name.fab **` there when it is not), and reads it at the first structure-factor calculation."""
    if not fab_path.exists():
        raise FabOpenStop("CANNOT OPEN FILE %s" % fab_path.name)
    from . import abin
    try:
        indices, values = abin.read(fab_path.read_text(encoding="latin-1"))
        return abin.PartialFactors(indices, values, model.xray_structure.crystal_symmetry(), symm=model.ins.symm)
    except abin.FabError as e:
        raise Stop(str(e)) from None


def _classes_without_partial_factors(partial, fo_sq, hklf5_set, model, twinned=False, law_rows=None):
    """[(index, component number)] of what name.fab has no A + iB for, in the order SHELXL names them.  HKLF 4 data: the classes of
    the data, each once, by the largest (l, k, h) of the class (the order of name.fcf); with an inversion twin (`twinned`) each of them is
    two entries, the second component's at -h first (` (twin component  2)`) and the reflection's own after it, and the count is of
    entries (docs/findings/hklf5-abin-twst.md, `ABIN and HKLF 5`, 6).  HKLF 5 data: a line of a group that is kept (the
    components too: each takes A + iB of its own index) whose class has no line, by the line, at the index it is written at, in the
    order of the file (a class that many lines are in is named for each of them), with the batch number of the line (the number of its
    domain: the name has ' (twin component n)' at 2 or more); a systematically absent line asks for no class, and the lines of the
    groups that SHEL, OMIT or a systematic absence dropped are not asked for (docs/findings/hklf5-abin-twst.md, `ABIN and HKLF 5`)."""
    if hklf5_set is None and law_rows is not None:
        # a general twin: the lines of every component of every reflection, the reflections in the order of name.fcf (the largest
        # (l, k, h) of the class), the components of a reflection from the last to the first, a line named at the index that the matrix
        # makes of the representative with the number of its component (one that the symmetry extinguishes asks for no class),
        # docs/findings/twin.md, `ABIN and general twins`
        import numpy as np
        from . import twin as twin_module
        sg = model.xray_structure.space_group()
        base = reflections.representatives(np.array([tuple(h) for h in fo_sq.indices()], dtype=np.int64).reshape(-1, 3), sg,
                                           not fo_sq.anomalous_flag())
        base = base[np.lexsort((base[:, 0], base[:, 1], base[:, 2]))]
        entries = []
        parts = [(np.asarray(base), np.zeros(len(base), dtype=bool))]
        for law in law_rows:
            rounded, exact = twin_module.component_indices(base, law)
            parts.append((rounded, twin_module.absent_real(sg, exact)))
        wanted = [partial.missing(rounded) for rounded, _ in parts]
        missing_sets = [set(m) for m in wanted]
        for i in range(len(base)):
            for k in range(len(parts), 0, -1):       # (the last component first, the reflection's own line after the others)
                rounded, absent = parts[k - 1]
                if i in missing_sets[k - 1] and not absent[i]:
                    entries.append((tuple(int(v) for v in rounded[i]), k))
        return entries
    if hklf5_set is None:
        indices = [tuple(int(v) for v in h) for h in fo_sq.indices()]
        sg = model.xray_structure.space_group()
        classes = {reflections.representative(indices[i], sg, friedel=not fo_sq.anomalous_flag()) for i in partial.missing(indices)}
        found = sorted(classes, key=lambda h: (h[2], h[1], h[0]))
        if twinned:
            return [entry for h in found for entry in ((tuple(-v for v in h), 2), (h, 1))]
        return [(h, 1) for h in found]
    import numpy as np
    indices = np.vstack([np.array([tuple(h) for h in fo_sq.indices()], dtype=np.int64).reshape(-1, 3),
                         hklf5_set.component_hkl.reshape(-1, 3)])
    rows = np.concatenate([hklf5_set.measurement_lines, hklf5_set.component_lines])
    batch = np.concatenate([hklf5_set.scale_index, hklf5_set.component_scale_index])
    lines = sorted((int(rows[i]), tuple(int(v) for v in indices[i]), int(batch[i])) for i in partial.missing(indices))
    return [(h, k) for _, h, k in lines]


def _stop_for_missing_factors(refinement, entries, n_cycles, res_path):
    """`entries` ([(index, component number)], `_classes_without_partial_factors`) have no A + iB: write name.res as the input
    (the .res of the model that the first calculation would have started with, SHELXL's, no END) and stop with the first 20 named."""
    from .shelx import write_res
    model = refinement.model
    # (EXTI and BASF: the .res has the starting values where a finished .res has them, after WGHT, as shelxl writes them: EXTI first, BASF
    # next; HKLF 5 data and an inversion twin; docs/findings/hklf5-abin-twst.md, `ABIN and HKLF 5`, 2)
    after = {id(r) for r in model.ins.after_hklf}
    has_basf = any(id(r) not in after for r in model.ins.by_keyword("BASF"))
    basf = ([f.value for f in refinement.twin_fractions] if refinement.twin_fractions and has_basf
            else [c.value for c in refinement.twin_components] if refinement.twin_components and has_basf else None)
    extinction = refinement.extinction.value if refinement.extinction is not None else None
    res_path.write_text(write_res.write(model.ins, model.xray_structure, list(model.free_variables) or [1.0], [],
                                        res_name=res_path.name, basf=basf, extinction=extinction), encoding="latin-1")
    raise AbinStop(len(entries), [listing.partial_factors_missing(h, k) for h, k in entries[:listing.PARTIAL_FACTORS_LISTED]],
                   refinement, n_cycles)


def _htab_for_res(refinement, tables):
    """The lines that SHELXL appends to the .res after the WGHT for an HTAB without atom names: the hydrogen
    bonds that the search finds (geometry_listing.find_hydrogen_bonds), which the table of name.lst shows
    too (`tables.htab_bonds`).  None when there is no such HTAB, or no bond is found (SHELXL writes neither the
    table nor the lines then).  A failure is left to the table of name.lst, which reports it."""
    from . import bond_listing
    from .shelx import connectivity
    ins = refinement.model.ins
    try:
        search, _, _ = gl.htab_requests(ins)
        if not search:
            return None
        graph = (tables.bond_graph if tables is not None and getattr(tables, 'bond_graph', None) is not None
                 else connectivity.build(ins, refinement.model.xray_structure))
        graph.sites = refinement.model.xray_structure.sites_frac()
        unverified = []
        bonds, near = gl.find_hydrogen_bonds(graph, None, unverified)
        if tables is not None:
            tables.htab_bonds = bonds
            tables.htab_near = near
            tables.htab_unverified = unverified
        return gl.res_htab_lines(graph, bonds, gl.Names(ins)) if bonds else None
    except Exception:       # noqa: BLE001 - reported where name.lst has the table
        return None


def fourier_map_is_made(refinement):
    """Whether the .ins asks for a difference map takanawa makes: an FMAP 2, the
    only map it calculates (shelxl calculates none without an FMAP)."""
    setting = fourier.settings(refinement.model.ins)
    return setting is not None and setting.code == 2


def _difference_map(refinement, k_res=None):
    """(the FourierResult of the difference map, the error): the highest peak, the
    deepest hole, the Q peaks.  The result is None for an .ins without an FMAP 2 and
    for a grid without an interior node; the error is the message of a calculation that
    failed (the .res is then written without Q peaks, and the failure is reported as the
    other ones after the .res are)."""
    setting = fourier.settings(refinement.model.ins)
    if setting is None or setting.code != 2:
        return None, None
    try:
        return fourier.difference_map(refinement, setting, k_res), None
    except Exception as e:      # noqa: BLE001 - reported where the lines are printed
        return None, "%s: %s" % (type(e).__name__, e)


def _partition_pairs(pairs, order):
    pairs = list(pairs)
    start = 0
    for atom in order:
        if not any(a == atom for a, _ in pairs[start:]):
            continue
        i, right = start, len(pairs) - 1
        while i <= right:
            if pairs[i][0] == atom:
                i += 1
            else:
                pairs[i], pairs[right] = pairs[right], pairs[i]
                right -= 1
        start = i
    return pairs


def _adp_pair_order(order, neighbours):
    """Order unique 1,2 and 1,3 pairs by the observed table partition."""
    rank = {atom: i for i, atom in enumerate(order)}
    pairs = []
    for atom in order:
        for neighbour in neighbours[atom]:
            if rank[neighbour] > rank[atom]:
                pairs.append((atom, neighbour))
            for other in neighbours[neighbour]:
                if rank[other] > rank[atom]:
                    pairs.append((atom, other))
    return list(dict.fromkeys(_partition_pairs(pairs, order)))


def _rigu_near_display_threshold(row):
    return abs(abs(row.value) - 3 * row.sigma) <= .0045 * row.sigma


class _RestraintTables:
    def __init__(self, out):
        self.out = out
        self.ins = None
        self.more = 1     # shelxl's default (MORE m [1])
        self.more_unverified = False
        self.warned = set()
        self.unverified_named = set()     # the warnings of the parameter table, written once (_name_unverified_forms)
        self.floating_origin = False      # the line `Floating origin restraints generated` is written

    def _graph(self, ins, structure):
        """The connectivity graph of the run: the one that `refine_files` made for the tables of the bonds
        (`bond_graph`), or one made here for a caller that has none."""
        graph = getattr(self, "bond_graph", None)
        if graph is None:
            from .shelx import connectivity
            graph = connectivity.build(ins, structure)
        return graph

    def configure(self, ins, structure=None, sadi=None):
        """`sadi`: the groups that `restraints.compile_sadi(ins, structure)` gives, where the caller has them already (the model's
        `sadi_restraints`: the same input and the same structure, so the compiling is not done twice)."""
        self.ins = ins
        from . import restraints as compiled_restraints
        self.fourfold_sites = ({i for i in range(len(ins.atoms))
                                if frozenset(tuple(op.r().as_double()) for op in
                                             structure.site_symmetry_table().get(i).matrices())
                                == compiled_restraints.FOURFOLD_Z_ROTATIONS}
                               if structure is not None else set())
        after = {id(r) for r in ins.after_hklf}
        records = [r for r in ins.records if r.kind == lexer.INSTRUCTION and id(r) not in after]
        self.has_same = any(r.keyword == 'SAME' for r in records)
        self.same_order_warned = False
        same_unverified = self.has_same and (
            structure is None or any(a.part for a in ins.atoms)
            or any(r.keyword == 'EQIV' for r in records))
        if self.has_same and structure is not None:
            from .shelx import restraints as source
            graph = self._graph(ins, structure)
            same_unverified |= any(ref.operation != source.IDENTITY
                                   for i in range(len(ins.atoms)) for ref in graph.neighbours(i))
            resolver = source.Resolver(ins)
            for instruction in source.read_instructions(ins):
                if instruction.keyword == 'SAME':
                    for item in resolver.resolve(instruction):
                        same_unverified |= any(insfile._is_hydrogen(ins.atoms[ref.index])
                                               or ref.operation != source.IDENTITY
                                               for ref in (item.ordered_atoms or item.atoms))
            # SADI distances can join a SAME display group, including explicit H.
            from . import restraints as compiled_restraints
            for group in (compiled_restraints.compile_sadi(ins, structure) if sadi is None else sadi):
                if group.display_group is not None:
                    same_unverified |= any(insfile._is_hydrogen(ins.atoms[ref.index])
                                           for pair in group.display_pairs for ref in pair)
        if same_unverified:
            self.out.early_stars('Warning: SAME restraint table order may differ from SHELXL')
            self.same_order_warned = True
        self.pair_order = {}
        from .shelx import restraints as source
        simu = [i for i in source.read_instructions(ins) if i.keyword == 'SIMU']
        self.simu_verified = (len(simu) == 1 and not simu[0].tokens and not simu[0].suffix
                              and not any(a.part or a.residue_number for a in ins.atoms))
        if self.simu_verified and structure is not None:
            graph = self._graph(ins, structure)
            if any(ref.operation != source.IDENTITY for i in range(len(ins.atoms))
                   for ref in graph.neighbours(i)):
                self.simu_verified = False
        self.simu_order_warned = False
        commands = [r for r in records if r.keyword in ('DELU', 'RIGU')]
        unverified_order = bool(commands and (structure is None or
                                any(sum(r.keyword == k for r in records) > 1
                                    for k in ('DELU', 'RIGU')) or
                                any(a.part or a.residue_number for a in ins.atoms)))
        if commands and structure is not None:
            graph = self._graph(ins, structure)
            resolver = source.Resolver(ins)
            for kind in ('DELU', 'RIGU'):
                instructions = [i for i in source.read_instructions(ins) if i.keyword == kind]
                if len(instructions) != 1:
                    continue
                selections = resolver.resolve(instructions[0])
                if len(selections) != 1:
                    unverified_order = True
                    continue
                if instructions[0].suffix or any(ref.operation != source.IDENTITY
                                                 for ref in selections[0].atoms):
                    unverified_order = True
                if kind == 'DELU' and any(s <= 0 for s in instructions[0].parameters):
                    unverified_order = True
                selected = {r.index for r in selections[0].atoms
                            if not insfile._is_hydrogen(ins.atoms[r.index])
                            and not ins.atoms[r.index].is_isotropic and graph.bmax[r.index]}
                neighbours = {i: [r.index for r in graph.neighbours(i)
                                  if r.operation == source.IDENTITY and r.index in selected
                                  and graph._adp_parts(i, r.index)] for i in selected}
                for i in selected:
                    if any(r.operation != source.IDENTITY for r in graph.neighbours(i)):
                        unverified_order = True
                    distances = [graph.distance(i, r) for r in graph.neighbours(i)
                                 if r.operation == source.IDENTITY and r.index in selected]
                    if any(abs(a - b) < 1e-5 for j, a in enumerate(distances)
                           for b in distances[j+1:]):
                        unverified_order = True
                order = _adp_pair_order(sorted(selected), neighbours)
                if kind == 'RIGU':
                    from .shelx import sfac
                    if any(sfac.rigu_skips_zz(sfac.electrons(ins, ins.atoms[a].sfac - 1),
                                              sfac.electrons(ins, ins.atoms[b].sfac - 1)) for a, b in order):
                        unverified_order = True
                self.pair_order[kind] = {pair: n for n, pair in enumerate(order)}
        if unverified_order:
            self.out.early_stars('Warning: DELU/RIGU restraint table order may differ from SHELXL')
        # the MORE of the tables of the restraints: the one number of the .ins, read as listing_values reads it
        self.more, self.more_unverified = listing_values.restraint_table_level(listing_values.more_level(ins))

    def write_summary(self, model):
        """The first Summary of restraints (restraint_summary.py): with MORE 2 and more (-2 too), after the legend of
        the equivalent atoms; with MORE 3 it is there with no restraint too (the heading alone), with MORE 2 not.  A
        failure is reported as shelxl's errors are."""
        if listing_values.listing_level(self.ins) < 2:
            return
        try:
            order = dict(self.pair_order)
            simu = sorted({tuple(ref.index for ref in r.atoms) for r in model.similar_adp_restraints
                           if r.kind == 'SIMU'})
            if self.simu_verified and len(simu) > 1:
                # the order of the pairs of the table of the restraints (show)
                order['SIMU'] = {pair: n for n, pair in enumerate(
                    _partition_pairs(simu, sorted({i for pair in simu for i in pair})))}
            lines, warnings = restraint_summary.summary(model, self.ins, order)
        except Exception as e:      # noqa: BLE001 - reported as shelxl reports errors
            self.out.early_stars("Summary of restraints: %s: %s" % (type(e).__name__, e))
            return
        if len(lines) == 1 and listing_values.listing_level(self.ins) < 3:
            return          # MORE 2 and no restraint: SHELXL writes no heading (MORE 3 writes the heading alone)
        self.out.gap(2)
        for blank, line in lines:
            if blank:
                self.out.gap(blank)
            self.out.lst_only(line)
        for text in warnings:
            self.out.early_stars(text)

    def write_floating_origin(self, model):
        """` Floating origin restraints generated` (name.lst only): after the first Summary of restraints, in front of
        the reflection data (listing_values.floating_origin: a polar space group, L.S. 1 or more, no CGLS, no atom with
        all three coordinates fixed).  `self.floating_origin` tells the reflection data, where SHELXL leaves one more
        blank line after it.  A failure is reported as shelxl's errors are."""
        try:
            self.floating_origin = listing_values.floating_origin(model)
            named = self.floating_origin_unverified(model)
        except Exception as e:      # noqa: BLE001 - reported as shelxl reports errors
            self.floating_origin = False
            self.out.early_stars("Floating origin restraints: %s: %s" % (type(e).__name__, e))
            return
        if self.floating_origin:
            # the blank lines in front of it: 2 after the connectivity table and the Summary, 3 after the echo of
            # the instructions that MORE 0 ends (the reflection data have them otherwise)
            self.out.gap(3 if listing_values.listing_level(self.ins) == 0 else 2)
            self.out.lst_only(listing.FLOATING_ORIGIN)
        for text in named:
            self.out.early_stars(text)

    def floating_origin_unverified(self, model):
        """The warning (D-116, 4) for CGLS in a polar space group: SHELXL generates no floating origin restraint
        (no line, none in its number of restraints), takanawa does not count it either but keeps the origin-fixing
        rows in its normal equations (`Refinement.origin_restraints_counted`), which are singular along the polar
        axes without them.  With an atom that has all three coordinates fixed (CGLS or not) takanawa adds no rows
        and counts none, as SHELXL does (step L-6o): nothing to name."""
        ins = model.ins
        if self.floating_origin or not (ins.ls_cycles or 0) > 0:
            return []
        if listing_values.origin_directions(model.xray_structure.space_group()) == 0:
            return []
        if listing_values.conjugate_gradient(ins) and not listing_values.fixes_origin(ins):
            return [listing_values.FLOATING_ORIGIN_CGLS_WARNING]
        return []

    def show(self, rows, cycle, final=False):
        """Write the restraint table of a cycle (name.lst); returns the number of blank lines that
        SHELXL leaves after it, for the gap before the next line."""
        import math
        rows = list(rows)
        uncertain = {}

        def note(reason, affected):
            uncertain.setdefault(reason, []).extend(affected)

        if self.more_unverified:
            note('MORE display threshold is unverified', rows)
        if self.has_same:
            indices = [i for i, row in enumerate(rows) if row.kind == 'SADI']
            ordered = sorted((rows[i] for i in indices), key=lambda row: row.display_group)
            for i, row in zip(indices, ordered):
                rows[i] = row
        simu_pairs = sorted({tuple(ref.index for ref in row.atoms)
                             for row in rows if row.kind == 'SIMU'})
        if len(simu_pairs) > 1:
            if self.simu_verified:
                order = sorted({i for pair in simu_pairs for i in pair})
                ranks = {pair: n for n, pair in enumerate(_partition_pairs(simu_pairs, order))}
                indices = [i for i, row in enumerate(rows) if row.kind == 'SIMU']
                ordered = sorted((rows[i] for i in indices),
                                 key=lambda row: ranks[tuple(ref.index for ref in row.atoms)])
                for i, row in zip(indices, ordered):
                    rows[i] = row
            elif not self.simu_order_warned:
                self.out.stars('Warning: SIMU restraint table order may differ from SHELXL')
                self.simu_order_warned = True
        for kind, ranks in self.pair_order.items():
            indices = [i for i, row in enumerate(rows) if row.kind == kind]
            ordered = sorted((rows[i] for i in indices),
                             key=lambda row: (ranks.get(tuple(ref.index for ref in row.atoms), len(ranks)),
                                              row.group if kind == 'RIGU' else 0))
            for i, row in zip(indices, ordered):
                rows[i] = row
        rigu = [row for row in rows if row.kind == 'RIGU']
        delu = [row for row in rows if row.kind == 'DELU']
        if delu:
            numbers = [v for row in delu for v in (row.value, row.sigma)]
            numbers += [math.sqrt(sum(f(row)**2 for row in delu) / len(delu))
                        for f in (lambda r: r.sigma, lambda r: r.value)]
            if any(abs((abs(value) * 10000) % 1 - .5) < .01 for value in numbers):
                note('DELU rounding is unverified', delu)
        if rigu:
            def near_boundary(value, uncertainty):
                return abs((abs(value) * 10000) % 1 - .5) <= uncertainty * 10000
            rms_sigma = math.sqrt(sum(row.sigma**2 for row in rigu) / len(rigu))
            rms_deviation = math.sqrt(sum(row.value**2 for row in rigu) / len(rigu))
            if (any(near_boundary(row.sigma, .0015 * row.sigma) or
                    near_boundary(row.value, 1e-6) for row in rigu)
                    or near_boundary(rms_sigma, .0015 * rms_sigma)
                    or near_boundary(rms_deviation, 1e-6)):
                note('RIGU rounding is unverified', rigu)
            if self.more != 3 and any(_rigu_near_display_threshold(row) for row in rigu):
                note('a RIGU deviation is near the display threshold',
                     [row for row in rigu if _rigu_near_display_threshold(row)])
        flat_values = [v for row in rows if row.kind == 'FLAT' for v in row.flat_values]
        if flat_values:
            if max(map(abs, flat_values)) >= 1000:
                note('large FLAT volume rounding is unverified', [row for row in rows if row.kind == 'FLAT'])
            rms = math.sqrt(sum(v*v for v in flat_values) / len(flat_values))
            if abs((rms * 10000) % 1 - .5) < .01:
                note('the FLAT summary rounding is unverified', [row for row in rows if row.kind == 'FLAT'])
        adp = [row for row in rows if row.kind in ('SIMU', 'ISOR')]
        fourfold_isor = [row for row in adp if row.kind == 'ISOR' and row.atoms
                         and row.atoms[0].index in self.fourfold_sites]
        if fourfold_isor:
            note('fourfold ISOR values and Summary may differ after initial ADP projection',
                 fourfold_isor)
        def near_half(value):
            return abs((abs(value) * 10000) % 1 - .5) < .01
        for kind in ('SIMU', 'ISOR'):
            group = [row for row in adp if row.kind == kind]
            if group:
                numbers = [v for row in group for v in (row.value, row.sigma)]
                numbers += [math.sqrt(sum(f(row)**2 for row in group) / len(group))
                            for f in (lambda r: r.sigma, lambda r: r.value)]
                if any(near_half(value) for value in numbers):
                    note('SIMU or ISOR rounding is unverified', group)
        distance_types = {}
        for row in rows:
            if row.kind in ('DFIX', 'DANG'):
                distance_types.setdefault((row.target, row.sigma), set()).add(row.kind)
        if any(len(kinds) > 1 for kinds in distance_types.values()):
            reason = 'DFIX and DANG share a target and sigma; restraint table labels and order may differ'
            if reason not in self.warned:
                self.out.stars('Warning: ' + reason)
                self.warned.add(reason)
        groups = {}
        sump = [row for row in rows if row.kind == 'SUMP']
        if sump:
            # The two programs can land on opposite sides of a four-decimal
            # rounding boundary, even from the same decimal FVAR input.
            def near_half(value):
                return abs((abs(value) * 10000) % 1 - .5) < .01
            numbers = [v for row in sump for v in
                       (row.value, row.target, row.value - row.target, row.sigma)]
            numbers += [math.sqrt(sum(f(row)**2 for row in sump) / len(sump))
                        for f in (lambda r: r.sigma, lambda r: r.value-r.target)]
            if any(near_half(value) for value in numbers):
                note('SUMP rounding is unverified', sump)
        for row in rows:
            if row.kind == 'CHIV' and any(ref.operation != 'x,y,z' and ref.symmetry is None
                                          for ref in row.atoms):
                note('CHIV symmetry numbering is unverified', [row])
            error = abs(row.value - row.target)
            if row.kind == 'FLAT' and sum(abs(abs(v) - error) < 1e-9
                                          for v in row.flat_values) > 1:
                note('the largest FLAT deviation is tied', [row])
            if (row.kind == 'FLAT' and self.more != 3 and error > 3 * row.sigma
                    and any(abs(abs(v) - 3 * row.sigma) < 5e-5
                            for v in row.flat_values[:row.flat_index])):
                note('a FLAT suffix is near the display threshold', [row])
            if ((self.more != 3 and abs(error - 3 * row.sigma) < 5e-5)
                    or (self.more == 3 and 0 < error < 5e-6)):
                note('a deviation is near the display threshold', [row])
            if row.kind == 'SADI':
                groups.setdefault(row.group, []).append(abs(row.value - row.target))
        for group_id, errors in groups.items():
            largest = max(errors)
            if sum(abs(e - largest) < 1e-9 for e in errors) > 1:
                if self.has_same:
                    if not self.same_order_warned:
                        self.out.stars('Warning: SAME restraint table order may differ from SHELXL')
                        self.same_order_warned = True
                else:
                    note('the largest SADI deviation is tied', [row for row in rows if row.kind == 'SADI' and row.group == group_id])
        lines = listing.restraint_table(rows, self.ins, cycle, self.more)
        summary_at = next((i for i, line in enumerate(lines)
                           if line.startswith(' Summary of restraints applied')), len(lines))
        if self.more == 0 and not final:
            lines = lines[:summary_at]
            summary_at = len(lines)
        # In MORE 0 intermediate cycles there is no Summary delimiter. Put
        # the warning before the table so it cannot be mistaken for a row.

        def warning():
            if not uncertain:
                return
            details = []
            for reason, affected in uncertain.items():
                rows_named, seen = [], set()
                for row in affected:
                    # A row may be nominated more than once for the same reason.
                    # Distinct evaluated rows remain distinct even when their
                    # formatted values and atom names happen to coincide.
                    if id(row) not in seen:
                        seen.add(id(row))
                        rows_named.append(row)
                labels, count = _first_row_labels(rows_named, self.ins)
                shown = ', '.join(labels) or '(no rows)'
                if count > 3:
                    shown += ', +%d more' % (count - 3)
                details.append('%s: %s' % (reason, shown))
            self.out.stars('Warning: takanawa restraint table cycle %d uncertainty: %s'
                           % (cycle, '; '.join(details)))

        if self.more == 0 and not final:
            warning()
        if lines:
            self.out.gap(2)
        for line in lines:
            self.out.lst_only(line)
        if self.more != 0 or final:
            warning()
        # the blank lines SHELXL leaves before the next line: two after a Summary, one after the rows
        # of the table that MORE 0 gives the cycles without one
        return 2 if summary_at < len(lines) else 1


def peak_memory_kb():
    """The peak resident memory of this process in kB (ru_maxrss is in bytes on macOS and in kB on
    Linux); 0 where the resource module is missing (Windows).  The memory figures of name.lst that
    takanawa can measure (listing-basics.md, section 4)."""
    try:
        import resource
    except ImportError:
        return 0
    peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return peak // 1024 if sys.platform == "darwin" else peak


def _vector_length(tables):
    """SHELXL's 'Maximum vector length': the command line's -c (624 unless given) less 1 (623 and 999 with -c624
    and -c1000: docs/findings/listing-atoms.md)."""
    return getattr(tables, "vector_length", 624) - 1


def _memory_figures():
    """The 'Memory required' figures: the measured memory in the second figure, the column that shelxl
    gives the value of its maximum-memory line under L.S. 0; 0 in the others (listing-basics.md, section 4)."""
    return (0, peak_memory_kb(), 0)


def _print_data(out, report, early_warnings=(), ins=None, floating_origin=False):
    """The reading: the standard output's lines (the Data line, the systematic absences and the
    inconsistent equivalents), and the lines of name.lst about the reflections: why reflections were
    rejected, how many were read, their range, the absence violations and the inconsistent
    equivalents, then the number of unique reflections, R(int) and the Friedel line, the memory line (the
    used memory is measured, the maximum is not held: 0) and the reflection statistics.  `ins` gives
    MORE, which decides what is listed; `floating_origin`: the line `Floating origin restraints generated`
    came before (one more blank line after it)."""
    more = listing_values.more_level(ins) if ins is not None else listing_values.MORE_DEFAULT
    out.stdout_only(listing.read_instructions())
    out.flush_early()
    for message in early_warnings:
        out.stdout_only(listing.stars(message))
    # with an ACTA SHELXL says that data without an equivalent cannot make a complete CIF
    merged = ins is not None and ins.acta is not None and listing_values.appears_merged(report)
    if merged:
        out.stdout_only(listing.stars(listing_values.MERGED_WARNING))
    if not report.hklf5:
        # HKLF 5 data are not merged, and SHELXL writes neither of these two lines for them (step T-1a)
        out.stdout_only(listing.data(report.n_merged, 0, report.r_int, report.r_sigma))
        out.stdout_only(listing.absences(report.n_absence_violations, report.n_inconsistent))
    _reflection_warnings(out, report, ins, more, floating_origin)
    _model_section(out, "Reflections read", lambda: _print_reflections_read(out, report, more, floating_origin, merged))
    out.gap(1)
    if report.hklf5:
        out.lst_only(listing.data_suppressed(0, report.r_sigma))
    else:
        # no reflection is suppressed (OMIT h k l counts as rejected, which SHELXL does not list
        # here either; findings/listing-sections-2.md, section 2.2)
        out.lst_only(listing.unique_reflections(report.n_merged, 0))
        out.gap(1)
        out.lst_only(listing.friedel_merging(report.r_int, report.r_sigma,
                                             report.anomalous_flag))
    out.gap(1)
    out.lst_only(listing.data_memory(peak_memory_kb(), 0))
    if report.statistics is not None:
        out.gap(1 if report.hklf5 else 2)
        for line in listing.reflection_statistics(report.statistics, report.statistics_heading):
            out.lst_only(line)
    elif report.twst_stop:
        # only the heading: the run stops after it (TwstStop)
        out.gap(1 if report.hklf5 else 2)
        out.lst_only(listing.statistics_heading(report.statistics_heading))
    elif report.statistics_error:
        out.stars("Reflection statistics: %s" % report.statistics_error)


def _reflection_warnings(out, report, ins, more, floating_origin=False):
    """What the sections about the reflections write that SHELXL's output did not show (D-116, 4: the forms
    that were not verified, or are known to differ, are named).  An unreadable MORE is NaN: the lists are
    written as for MORE 1."""
    level = listing_values.level_of(more)
    if floating_origin and level == 0 and listing_values.rejection_counts(report):
        out.stars(listing_values.FLOATING_ORIGIN_MORE0_WARNING)      # MORE 0 lists no rows: a count line comes first
    if more not in listing_values.MORE_OBSERVED_REFLECTION_LISTINGS:
        out.stars("Warning: the lists of the rejected and the inconsistent reflections are written as for "
                  "%s (SHELXL's lists for MORE %g are not verified)" % (
                      "MORE 3" if level >= 3 else "MORE 0" if level == 0 else "MORE 1", more))
    statistics = report.statistics
    if statistics is None:
        return
    if any(statistics.band_possible):
        out.stars("Warning: reflection statistics: %d (point group) and %d (Laue group) of the unique "
                  "reflections possible for all the data are not in the data and lie within a relative "
                  "%g below its d(min), where SHELXL's limit is not verified; its numbers possible may "
                  "differ" % (*statistics.band_possible, reflections.DATA_LIMIT_SLACK))
    if statistics.n_at_cif_limit and statistics.d_full == reflections.CIF_FULL_D:
        out.stars("Warning: reflection statistics: %d unique reflection(s) have d within a relative %g of "
                  "0.833A (5/6 A); SHELXL counts only some of the reflections at that limit, so the numbers "
                  "for d > 0.833A may differ" % (statistics.n_at_cif_limit, reflections.CIF_LIMIT_WARNING))
    elif statistics.n_at_cif_limit:
        # the limit of an ACTA with a 2 theta (not compared at that limit)
        out.stars("Warning: reflection statistics: %d unique reflection(s) have d within a relative %g of "
                  "%.3fA, the limit of ACTA; SHELXL may count only some of the reflections at that limit, so the "
                  "numbers for d > %.3fA may differ" % (statistics.n_at_cif_limit, reflections.CIF_LIMIT_WARNING,
                                                        statistics.d_full, statistics.d_full))


def _print_reflections_read(out, report, more, floating_origin=False, merged_warning=False):
    for gap, line in listing_values.reflection_lines(report, more, floating_origin, merged_warning):
        out.gap(gap)
        out.lst_only(line)


def _first_names(names, shown=3):
    return ", ".join(names[:shown]) + (", +%d more" % (len(names) - shown) if len(names) > shown else "")


def _print_model(out, model, contents_warning):
    """The sections of name.lst that follow from the model alone, after the reflection data, each
    written on its own: the constraints of the atoms on special positions, the warnings about the
    cell contents, the table of the default X-H distances
    (when AFIX or HFIX makes H atoms, not with MORE 0), the warning about UNIT and the atom list
    (`contents_warning`: it is written whatever the sections before it did, where SHELXL writes it),
    and the contents of the cell (with MORE 2 or more, -2 too, or when UNIT and the atom list differ).  A
    failure in one section is reported as shelxl's errors are, and the others and the refinement go on."""
    ins = model.ins
    more = listing_values.more_level(ins)
    level = listing_values.level_of(more)
    _model_section(out, "cell contents and occupancy sum", lambda: _special_position_warnings(out, model))
    _model_section(out, "Special position constraints", lambda: _special_constraints_section(out, model))
    _model_section(out, "Default effective X-H distances", lambda: _xh_section(out, model, level))
    if contents_warning is not None:
        out.gap(2)
        out.lst_only(listing.stars(contents_warning))
        if ins.acta is not None:
            # with an ACTA shelxl writes this line on the terminal too (docs/findings/acta.md; without one name.lst alone)
            out.stdout_only(listing.stars(contents_warning))
    if contents_warning is not None or level >= 2:
        _model_section(out, "Unit-cell contents",
                       lambda: _unit_cell_section(out, model, more, contents_warning))


def _model_section(out, name, write):
    """Write one section of the model's lines.  A failure is written as ' ** <section>: <error> ** '
    (name.lst and the standard output, as shelxl writes its errors) and does not stop the others."""
    try:
        write()
    except Exception as e:      # noqa: BLE001 - lines of the listing only
        out.stars("%s: %s: %s" % (name, type(e).__name__, e))


def _special_constraints_section(out, model):
    blocks = listing_values.special_position_constraints(model)
    if not blocks:
        return
    out.gap(1)
    for name, items, retained in blocks:
        for line in listing.special_position_constraints(name, items, retained):
            out.lst_only(line)
        out.lst_only()


def _special_position_warnings(out, model):
    near, other, negative = listing_values.special_position_counts(model)
    for names, reason in (
            (near, "an atom near a special position, not on it, is counted as on it (SHELXL "
                   "counted such atoms as general positions)"),
            (other, "the default occupancy of an atom on a special position that is no "
                    "inversion centre is counted as the share of the cell (not verified)"),
            (negative, "an atom of a negative PART with the default occupancy on a special position "
                       "other than a two-fold axis is counted as a general position (not verified)")):
        if names:
            out.stars("Warning: cell contents and occupancy sum: %s: %s" % (reason, _first_names(names)))


def _xh_section(out, model, level):
    ins = model.ins
    if level != 0 and listing_values.makes_hydrogens(model):
        if ins.temperature in (-20.0, -70.0):
            out.stars("Warning: X-H distances at TEMP %g, where they change by 0.01 A, are not verified"
                      % ins.temperature)
        out.gap(2)
        for line in listing.xh_distances(ins.temperature,
                                         listing_values.xh_default_distances(ins.temperature)):
            out.lst_only(line)


def _unit_cell_section(out, model, more, contents_warning):
    # `more` is the MORE in effect (the last one before HKLF; without a number it is 0), so the
    # warning names the value the sections follow from.  SHELXL's form was seen for MORE 2 and more (the contents are
    # written), for 1 and -1 with a UNIT that does not match (written with the warning before them), and for -2 without
    # a mismatch (written); another value, and MORE 0 or -2 with a mismatch, is named
    plain = more == more and more == int(more) and (
        more >= 1 or more == -1 or (more == -2 and contents_warning is None))
    if not plain:
        out.stars("Warning: Unit-cell contents written for MORE %g (SHELXL's form is not verified)" % more)
    out.gap(2)
    out.lst_only(listing.UNIT_CELL_CONTENTS_HEADING)
    out.gap(1)
    for line in listing.unit_cell_contents(listing_values.unit_cell_rows(model)):
        out.lst_only(line)


def _weights(tables):
    """The (a, b) of the WGHT of the run: the one the .ins gives, SHELXL's 0.1 and 0 without one."""
    ins = getattr(tables, "ins", None)
    return (ins.wght[0], ins.wght[1]) if ins is not None else None


def _print_cycle(out, tables=None):
    state = {}     # the positions of the idealized atoms of the cycle before (hydrogen_listing)

    def show(c):
        s = c.stats
        if c.cg_given_up is not None:
            out.stars("Warning: CGLS: the full matrix is solved from cycle %d on (%s)" % (c.number, c.cg_given_up))
        # shelxl writes no cycle header under MORE 0 (docs/findings/listing-basics.md)
        more0 = tables is not None and _level_of(tables) == 0
        if tables is not None and _hydrogens_every_cycle(tables):
            _print_hydrogens(out, tables, c.number, c.sites_at_start, state)
        if not more0:
            out.gap(2)
            out.lst_only(listing.cycle_memory(c.number, _vector_length(tables), memory=_memory_figures()))
        out.gap(1)
        out.line(listing.cycle_wr2(s.wr2, c.number, s.n_all, s.n_parameters if c.n_used is None else c.n_used,
                                   s.n_parameters))
        after = 1
        if tables is not None:
            after = tables.show(c.display_rows, c.number)
        out.gap(after)
        out.line(listing.cycle_goof(s.goof, c.restrained_goof, c.n_restraints))
        weights = _weights(tables)
        if weights is not None:
            out.gap(1)
            out.lst_only(listing.weight_line(*weights))
        _print_parameters(out, c, tables)
        if _conjugate_gradient(tables):
            # SHELXL's conjugate gradients write no 'Mean shift/esd' line (name.lst or terminal)
            _print_conjugate_gradient(out, c, tables)
        elif c.mean_shift_over_su is not None:
            # the clock of the cycle is on the terminal, not in name.lst
            out.stdout_only(listing.shift_mean_max(
                c.mean_shift_over_su, c.max_shift_signed, *c.max_shift_parameter,
                clock=time.strftime("%H:%M:%S")))
            out.gap(1)
            out.lst_only(listing.shift_mean_max(
                c.mean_shift_over_su, c.max_shift_signed, *c.max_shift_parameter))
        shift = (c.max_displacement if c.shift_sites else None, c.max_displacement_atom,
                 c.max_du if c.shift_u else None, c.max_du_atom)
        if shift[0] is not None or shift[2] is not None:       # (none in a cycle of BLOC that refines no atom)
            out.stdout_only(listing.shift_max(*shift, clock=True))
            out.gap(1)
            out.lst_only(listing.shift_max(*shift))
        out.gap(1)      # one blank line follows the last line of a cycle whatever comes next
        _print_correlation(out, c, tables)
    show.state = state
    return show


def _print_conjugate_gradient(out, c, tables=None):
    """The lines of a cycle that CGLS solves (name.lst only): the heading, the iterations of the conjugate
    gradients, the ratio of residuals and the memory, and the shifts of OSF, the free variables, BASF, EXTI and SWAT with
    their values after the cycle.  The iterations, the ratio and the bytes are takanawa's (cg.py: not SHELXL's); where
    the full matrix was solved instead they are 1, 0 and 0 (the warning of the CGLS instruction names both)."""
    out.gap(1)
    out.lst_only(listing.CONJUGATE_GRADIENT_HEADING)
    figures = ((c.cg_iterations, c.cg_ratio, c.cg_memory) if c.cg_iterations is not None
               else (listing_values.CG_ITERATIONS, listing_values.CG_RATIO_OF_RESIDUALS, listing_values.CG_MEMORY))
    out.lst_only(listing.conjugate_gradient_iterations(*figures))
    rows = [p for p in c.parameters if p.label in ("OSF", "FVAR", "BASF", "EXTI", "SWAT")]
    if not rows:
        if tables is not None and not getattr(tables, "tables_warned", False):
            tables.tables_warned = True
            out.stars("Warning: the shifts of the parameters could not be made: %s" % c.tables_error)
        return
    for line in listing.parameter_shift_lines(
            [listing.parameter_shift(p.label, p.atom, p.change, p.value) for p in rows]):
        out.lst_only(line)


def _hydrogens_every_cycle(tables):
    """Whether the idealized hydrogen atoms are listed before every cycle (MORE 2 and more, and -2; MORE 1 and -1 list
    them once, before the final structure-factor calculation; MORE 0 not at all)."""
    return _level_of(tables) >= 2


def _print_hydrogens(out, tables, number, sites, state):
    """The table of the idealized hydrogen atoms before cycle `number` (hydrogen_listing.py): `sites` are the
    positions of the atoms, `state['sites']` those of the cycle before (none for the first table, which measures
    the shifts from the positions of the .ins).  Nothing when no hydrogen atom is generated; a failure is
    reported as shelxl's errors are."""
    ins = getattr(tables, "ins", None)
    graph = getattr(tables, "bond_graph", None)
    model = getattr(tables, "model", None)
    if ins is None or graph is None or model is None or not sites:
        return
    try:
        # the first table has no previous one: hydrogen_listing.rows measures its shifts from the positions of the
        # .ins (a hydrogen atom without coordinates: initial_site)
        lines, notes = hydrogen_listing.rows(model, graph, sites, state.get("sites"))
        state["sites"] = sites
    except Exception as e:      # noqa: BLE001 - reported as shelxl reports errors
        out.stars("Idealized hydrogen atom generation: %s: %s" % (type(e).__name__, e))
        return
    if not lines:
        return
    out.gap(3)
    out.lst_only(hydrogen_listing.HEADING % number)
    out.gap(1)
    out.lst_only(hydrogen_listing.COLUMNS)
    for line in lines:
        out.lst_only(line)
    for text in hydrogen_listing.unverified_notes(notes):
        if text not in tables.unverified_named:
            tables.unverified_named.add(text)
            out.stars(text)


def _conjugate_gradient(tables):
    ins = getattr(tables, "ins", None)
    return ins is not None and listing_values.conjugate_gradient(ins)


def _more_of(tables):
    ins = getattr(tables, "ins", None)
    return listing_values.more_level(ins) if ins is not None else listing_values.MORE_DEFAULT


def _level_of(tables):
    """The level of MORE (listing_values.level_of) of the run that `tables` belong to."""
    return listing_values.level_of(_more_of(tables))


def _print_parameters(out, c, tables):
    """The table `N value esd shift/esd parameter` of a cycle (docs/findings/listing-atoms.md): which rows
    SHELXL writes follows MORE (cycle_tables.shown_parameters); none with CGLS (conjugate gradients).  When
    the table could not be made (an error in it), the rows that the cycle keeps apart (BASF, EXTI, SWAT) are
    written as before and the error is named once."""
    if _conjugate_gradient(tables):
        return
    if not c.parameters:
        if c.extinction_row is not None or c.basf_row is not None or c.swat_rows is not None:
            out.gap(2)
            out.lst_only(listing.PARAMETER_HEADING)
            out.gap(1)
            if c.basf_row is not None:
                for i, row in enumerate(c.basf_rows or (c.basf_row,), 1):
                    out.lst_only(listing.basf_parameter(*row, component=i))
            if c.extinction_row is not None:
                out.lst_only(listing.extinction_parameter(*c.extinction_row))
            for row in c.swat_rows or ():
                out.lst_only(listing.swat_parameter(*row))
        if tables is not None and not getattr(tables, "tables_warned", False):
            tables.tables_warned = True
            out.stars("Warning: the table of the parameters and the correlation matrix elements could not be "
                      "made: %s" % c.tables_error)
        return
    more = _more_of(tables)
    rows = cycle_tables.shown_parameters(c.parameters, more, c.is_last)
    if not rows:
        return
    _name_unverified_forms(out, tables, c, rows, more)
    out.gap(2)
    out.lst_only(listing.PARAMETER_HEADING)
    out.gap(1)
    for row in rows:
        out.lst_only(_parameter_line(row))


def _name_unverified_forms(out, tables, c, rows, more):
    """The warnings, once a run, for the forms of the table that takanawa has not checked against SHELXL (the dist
    row of an AFIX n = 4 group, and a MORE that is not an integer from -2 up, nor 2.5): docs/findings/listing-atoms.md,
    section 6."""
    if tables is None:
        return
    named = tables.unverified_named
    if "dist" not in named and any(row.label == "dist" and row.atom in c.unverified_dist_atoms for row in rows):
        named.add("dist")
        out.stars(cycle_tables.UNVERIFIED_DIST_WARNING)
    if "more" not in named and not cycle_tables.more_verified(more):
        named.add("more")
        out.stars(cycle_tables.UNVERIFIED_MORE_WARNING % ("%g" % more))


def _parameter_line(row):
    values = (row.number, row.value, row.su, row.shift)
    if row.label == "OSF":
        return listing.osf_parameter(*values)
    if row.label == "FVAR":
        return listing.free_variable_parameter(*values, int(row.atom))
    if row.label == "BASF":
        return listing.basf_parameter(*values, component=int(row.atom))
    if row.label == "EXTI":
        return listing.extinction_parameter(*values)
    if row.label == "SWAT":
        return listing.swat_parameter(*values, int(row.atom))
    return listing.atom_parameter(*values, row.label, row.atom)


def _correlation_block(out, correlation, cap=None):
    """The lines of the largest correlation matrix elements of a cycle: the heading after two blank lines
    and the rows after one, or the one line that says there are none (after one blank line).  `cap` is the
    most elements the table of MORE 3 holds (the command line's -c less 2)."""
    if correlation is None:
        return
    elements = correlation.elements[:cap] if cap is not None else correlation.elements
    if elements:
        out.gap(2)
        out.lst_only(listing.CORRELATION_HEADING)
        out.gap(1)
        for line in listing.correlation_lines(elements):
            out.lst_only(line)
    else:
        out.gap(1)
        out.lst_only(listing.no_correlation(correlation.limit))


def _print_correlation(out, c, tables):
    """The correlation table of a cycle: every cycle with MORE 2 or more (-2 too), the last cycle only
    below that (it waits for `run`, which writes it after the last cycle), none with MORE 0."""
    if c.correlation is None or _conjugate_gradient(tables):
        return
    level = _level_of(tables)
    if level >= 2:
        _correlation_block(out, c.correlation, _correlation_cap(tables, level))
    elif tables is not None:
        tables.last_correlation = c.correlation


def _correlation_cap(tables, more):
    """The most elements of the correlation table with MORE 3 or more: the command line's -c (624 unless given)
    less 2 (the length of SHELXL's vector, 623, less one; found with -c624 and -c1000: docs/findings/
    listing-atoms.md).  The tables of MORE 1 and 2 are cut at 24 where the elements are selected."""
    if more < 3:
        return None
    return _vector_length(tables) - 1


def _set_threads(threads):
    """Set smtbx's Fc-only pass threads. The data normal matrix uses numpy's
    BLAS, configured by OMP/OPENBLAS_NUM_THREADS before import in cli.py.
    -t is also the number W of the forked workers of the reflection blocks of
    the normal equations (`run` passes it to fork_blocks.configure)."""
    import smtbx_refinement_least_squares_ext as ext
    ext.build_normal_equations.available_threads = threads


def _threads_in_use():
    import smtbx_refinement_least_squares_ext as ext
    return ext.build_normal_equations.available_threads


def _print_missing_partial_factors(out, stop, tables):
    """What SHELXL has written when its first structure-factor calculation finds no A + iB for a class of the data (ABIN,
    AbinStop): with L.S. 0 the table of the atoms and the heading of the final calculation, with the cycles the heading of
    the first cycle, and the lines that name the classes (the terminal has them too)."""
    refinement = stop.refinement
    ins = refinement.model.ins
    more0 = listing_values.listing_level(ins) == 0
    if stop.n_cycles > 0:
        if not more0:
            out.gap(2)
            out.lst_only(listing.cycle_memory(1, _vector_length(tables), memory=_memory_figures()))
    else:
        result = SimpleNamespace(refinement=refinement, cycles=[])
        _final_hydrogens(out, result, tables)
        _print_atoms(out, result, tables, more0)
        out.gap(2 if more0 or not _su_written(result) else 3)
        out.lst_only(listing.final_structure_heading(ins.title))
        out.gap(1)
        out.lst_only(listing.final_parameters(refinement.n_parameters, _vector_length(tables), memory=_memory_figures()))
    for line in stop.lines:
        out.line(line)


def _absolute_structure(out, absolute, statistics):
    """The two values of the Flack parameter and what shelxl says about them.  `statistics` (`Reflection statistics`) has the
    Friedel pairs that are possible; without it the remarks cannot be made and are named."""
    from . import absolute_structure
    out.gap(1)
    out.line(listing.classical_flack(*absolute.classical))
    stdout_line, lst_line = listing.parsons_flack(*absolute.parsons, absolute.pairs)
    out.stdout_only(stdout_line)
    out.lst_only(lst_line)
    if statistics is None or statistics.friedel_possible is None:
        out.stars('Warning: absolute structure reliability, Friedel pair sufficiency and method selection warnings are not verified')
        return
    remarks = absolute_structure.remarks(absolute.classical, absolute.parsons, absolute.pairs, statistics.friedel_possible[0])
    if remarks.classical_preferred:
        out.line(listing.CLASSICAL_PREFERRED)
    if remarks.too_few_pairs:
        out.line(listing.TOO_FEW_FRIEDEL_PAIRS)
    if remarks.verdict is not None:
        out.gap(1)
        out.line(listing.ABSOLUTE_STRUCTURE[remarks.verdict])


def _final(out, result, tables=None):
    """The statistics of the final structure-factor calculation, and the
    table of the most disagreeable reflections (name.lst only)."""
    s = result.final
    refinement = result.refinement
    ins = refinement.model.ins
    restrained = refinement.listed_restrained_goof(s)
    more0 = listing_values.listing_level(ins) == 0
    _final_hydrogens(out, result, tables)
    _print_atoms(out, result, tables, more0)
    # shelxl gives the TITL of the .ins here; three blank lines before it, two without the
    # table of the atoms (MORE 0, L.S. 0) in front
    out.gap(2 if more0 or not _su_written(result) else 3)
    out.lst_only(listing.final_structure_heading(ins.title))
    out.gap(1)
    out.lst_only(listing.final_parameters(s.n_parameters, _vector_length(tables), memory=_memory_figures()))
    out.gap(1)
    out.line(listing.cycle_wr2(s.wr2, len(result.cycles) + 1, s.n_all, 0, s.n_parameters))
    after = 1
    if tables is not None:
        after = tables.show(refinement.display_rows(), len(result.cycles) + 1, final=True)
    out.gap(after)
    out.line(listing.cycle_goof(s.goof, restrained, refinement.n_restraints))
    weights = _weights(tables)
    if weights is not None:
        out.gap(1)
        out.lst_only(listing.weight_line(*weights))
    out.gap(1)
    out.line(listing.final_wr2(s.wr2, s.goof, restrained))
    if s.free is not None and s.free.n_all and refinement.abin is not None:
        out.stars(rfree.ABIN_WARNING)
    if s.free is not None:
        # R_free: the sums of the free reflections (name.lst only), then R1(Free) before R1
        out.gap(1)
        for text in rfree.nfree_lines(s.free):
            out.lst_only(text)
        out.gap(1)
        out.line(" " + rfree.r1_free_line(s.free))
    out.line(listing.final_r1(s.r1_gt, s.n_gt, s.r1_all, s.n_all))
    from . import absolute_structure
    absolute = result.absolute = absolute_structure.ordinary(refinement)
    if absolute is not None:
        _absolute_structure(out, absolute, getattr(result.reflection_report, "statistics", None))
    elif absolute_structure.may_report(refinement):
        out.stars('Warning: classical absolute-structure x and su are not verified for this model')
        out.stars('Warning: Parsons x, su and quotient selection are not verified for this model')
        out.stars('Warning: absolute structure reliability, Friedel pair sufficiency and method selection warnings are not verified '
                  'for this model')
    rms_lines = _rms_lines(refinement)
    if rms_lines:
        # a blank line before the rms lines, except that SHELXL leaves none before the angle line
        # when it stands alone right under R1 (the DANG-only input of the survey)
        out.gap(0 if absolute is None and rms_lines[0].startswith(" R.m.s. bond angle") else 1)
        for line in rms_lines:
            out.line(line)
    variables = refinement.free_variables()
    if variables:
        # the su of the free variables follow the solver (not CGLS), as the su of the tables of the atoms and of the
        # geometry do (listing_values.su_written)
        with_su = listing_values.esds_solved(ins)
        kept = getattr(result, "free_variable_su", None)        # (made before the final calculation: an L.S. 0 of `--gpu`)
        uncertainties = (kept if kept is not None else refinement.free_variable_su()) if with_su else {}
        _name_last_cycle_covariance(out, refinement)
        # SHELXL has no such line: takanawa's own, so a warning (D-89, D119); the su follow the solver as above
        out.stars(listing.free_variables_warning(sorted(variables.items()),
                                                 uncertainties if with_su else None))
    heavy, light = listing_values.occupancy_sums(refinement.model, result.fvar)
    out.gap(1)
    out.lst_only(listing.occupancy_sum(heavy, light))
    if refinement.swat is not None:
        out.gap(1)
        out.lst_only(listing.final_swat(*refinement.swat.values))
    _principal_displacements(out, refinement, more0)
    if s.free is not None and s.free.n_gt:
        # SHELXL's line `Sigma-A = ... for reference set and ... for working set, ratio = ...` follows the table of the principal
        # displacements, when a free reflection has I > 2 sigma; its shells are not known, so the values can differ
        # from its own in the third or fourth decimal (docs/findings/rfree.md, section 1.8)
        out.gap(1)
        out.line(" " + rfree.sigma_a_line(*refinement.sigma_a()))
    if refinement.extinction is None and refinement.swat is None:
        # SHELXL may write ` ** Extinction (EXTI) or solvent water (SWAT) correction may be required **` here, under a
        # condition that was not found (not the K of the analysis of variance, which has its own warning with EXTI)
        out.stars('Warning: Extinction (EXTI) or solvent water (SWAT) correction advice condition not verified')
    _analysis_of_variance(out, refinement, s)
    _name_two_scales(out, refinement)
    if result.wght is not None:
        out.gap(2)
        out.lst_only(listing.recommended_weights(*result.wght))
    # Only a search result strictly above 0.2 is limited; rounding or a fallback
    # to the input WGHT can also yield 0.2000 without the limit being applied.
    if result.wght_limited:
        out.stars('Warning: excessive weight parameters warning condition and values not verified')
    if not more0:
        # the paragraph that follows the heading in shelxl is not written (spec §9.3), so the
        # heading is followed by the column header at once, as it is by the paragraph in shelxl
        out.gap(2)
        out.lst_only(listing.WORST_HEADING)
        out.lst_only(listing.WORST_HEADER)
        out.gap(1)
        sg = refinement.model.xray_structure.crystal_symmetry().space_group()
        friedel = not refinement.ls.observations.fo_sq.anomalous_flag()
        for hkl, fo_sq, fc_sq, error_esd, fc_rel, d, is_free in refinement.most_disagreeable(
                listing_values.most_disagreeable_rows(listing_values.listing_level(ins)), with_free_flag=True):
            # the index is that of the .fcf: the largest (l, k, h) of the class; of HKLF 5 data the index of
            # the measurement as it is written (nothing is merged; step T-1a)
            if refinement.hklf5 is None and getattr(refinement, "twin_law_rows", None) is None:
                hkl = fcf.representative(hkl, sg, friedel=friedel)
            out.lst_only(listing.worst_row(hkl, fo_sq, abs(fc_sq), error_esd, fc_rel, d, starred=fc_sq < 0 or is_free))
    # shelxl writes the BOND tables before the FMAP and GRID lines, and a failure of the tables
    # must not stop the lines after them (R1 after merging, the peaks)
    try:
        _bond_tables(out, result, tables)
    except Exception as e:      # noqa: BLE001 - reported as shelxl reports errors
        out.stars("%s: %s" % (type(e).__name__, e))
    try:
        _geometry_tables(out, result, tables)
    except Exception as e:      # noqa: BLE001 - reported as shelxl reports errors
        out.stars("%s: %s" % (type(e).__name__, e))
    difference = result.difference if result.difference_error is None else None
    setting = fourier.settings(refinement.model.ins)
    if difference is not None and setting is not None and setting.axis == 0:
        # the grid lines are written only where shelxl sets the grid itself: an FMAP with no
        # axis (an explicit GRID, or an FMAP axis without GRID, prints none); before the merged R1
        out.gap(2)
        out.lst_only(listing.FMAP_HEADER)
        out.gap(1)
        grid = difference.grid
        code = -setting.code if setting.signed else setting.code
        out.lst_only(listing.fmap_line(code, grid.axis + 1, grids.listed_layers(grid)))
        out.lst_only(listing.grid_line(tuple(round(100 * v, 3) for v in grid.start),
                                       tuple(round(100 * v, 3) for v in grid.step)))
    r1, n = refinement.r1_after_friedel_merging()
    out.gap(1)
    out.line(listing.r1_merged(r1, n))
    _print_difference_map(out, result)


def _analysis_of_variance(out, refinement, stats):
    """The analysis of variance of the final structure-factor calculation (variance.py; written whatever MORE is
    and also at L.S. 0).  A failure is reported as shelxl's errors are and does not stop the lines after it."""
    try:
        analysis = variance.analyse(refinement.variance_arrays(), stats.n_parameters + stats.n_extra)
    except Exception as e:      # noqa: BLE001 - reported as shelxl reports errors
        out.stars("Analysis of variance: %s: %s" % (type(e).__name__, e))
        return
    out.gap(3)
    out.lst_only(listing.ANALYSIS_OF_VARIANCE_HEADING)
    for blank, line in listing.analysis_of_variance_lines(analysis):
        out.gap(blank)
        out.lst_only(line)
    out.stars(variance.BOUNDARY_WARNING)
    if refinement.extinction is not None:
        out.stars(variance.EXTI_WARNING)


def _name_two_scales(out, refinement):
    """At L.S. 0 with the osf of the input kept (`refinement.k_res`), R1, wR2 and GooF are on the scale of that osf
    and the table of the most disagreeable reflections and the analysis of variance on the scale of the least squares
    (listing_values.OSF_SCALES_DIFFER): when the two differ a table can differ from SHELXL's by more than its digits
    (docs/findings/ls0-and-sigma0.md), so the warning names it (step L-6r)."""
    k_res = getattr(refinement, "k_res", None)
    if k_res is None:
        return
    k_ls = refinement.ls.scale_factor()
    if listing_values.scales_differ(k_res, k_ls):
        out.stars(listing_values.TWO_SCALES_WARNING % (k_res ** 0.5, 100.0 * (k_res / k_ls - 1.0)))


def _final_hydrogens(out, result, tables):
    """The idealized hydrogen atoms before the final structure-factor calculation (the cycle after the last): the
    only table of MORE 1 and -1, the last of MORE 2 and more (and -2) and the only one with L.S. 0; none with MORE 0
    (step L-6r: MORE -1 and -2 write them as MORE 1 and 2 do, as SHELXL does)."""
    if tables is None or _level_of(tables) < 1 or not hasattr(tables, "model"):
        return
    refinement = result.refinement
    sites = tuple(tuple(s.site) for s in refinement.model.xray_structure.scatterers())
    cycles = result.cycles
    state = {"sites": cycles[-1].sites_at_start if cycles else None}
    _print_hydrogens(out, tables, len(cycles) + 1, sites, state)



def _su_written(result):
    """Whether the table of the atoms has the rows of esds and the tables of the geometry have su: the one decision
    of listing_values.su_written (after at least one cycle that solved the full matrix; not with CGLS, whose
    conjugate gradients give no esds)."""
    return listing_values.su_written(result.refinement.model.ins, result.cycles)


def _print_atoms(out, result, tables, more0):
    """The table of the atoms with their esds, before the final structure-factor calculation
    (docs/findings/listing-atoms.md; none with MORE 0).  A failure in the table is reported as shelxl's
    errors are and does not stop the lines after it."""
    if more0:
        return
    refinement = result.refinement
    with_su = _su_written(result)
    try:
        lines = atom_listing.atom_rows(refinement, with_su)
    except Exception as e:      # noqa: BLE001 - reported as shelxl reports errors
        out.stars("%s: %s" % (type(e).__name__, e))
        return
    if with_su or _last_cycle_covariance_due(refinement):
        out.apart_from_lines_above()    # a blank line before a warning only; SHELXL writes none without one
    _name_last_cycle_covariance(out, refinement)
    if with_su:
        out.stars(atom_listing.FIRST_COLUMN_WARNING)
        if atom_listing.fixed_group_atoms(refinement.model):
            out.stars(atom_listing.FIXED_GROUPS_WARNING)
    out.gap(3)
    out.lst_only(listing.atom_title(refinement.model.ins.title))
    out.gap(1)
    out.lst_only(listing.ATOM_HEADER)
    out.gap(1)
    for line in lines:
        out.lst_only(line)


LAST_CYCLE_COVARIANCE_WARNING = ("Warning: the esds of the atoms, of the BOND tables and of the free variables are those "
                                 "of the last cycle: the normal matrix of the final structure is singular")


def _last_cycle_covariance_due(refinement):
    """Whether the warning that the esds come from the last cycle's matrix is still to be written (not with CGLS,
    which writes no esd)."""
    return (refinement.covariance_of_last_cycle and not getattr(refinement, "covariance_warned", False)
            and listing_values.esds_solved(refinement.model.ins))


def _name_last_cycle_covariance(out, refinement):
    """The warning, once, that the esds come from the matrix of the last cycle (`Refinement.full_covariance`)."""
    if _last_cycle_covariance_due(refinement):
        refinement.covariance_warned = True
        out.stars(LAST_CYCLE_COVARIANCE_WARNING)


def _bond_tables(out, result, tables):
    """The BOND tables of the .lst (the lengths and angles with their su), where the .ins has a BOND.
    SHELXL writes them for a BOND without atom names (also BOND $H, BOND 1, BOND 2, BOND 1 2); with
    only BOND lines that name atoms it writes no table (one name) or one block (two names, which
    takanawa does not write), and takanawa writes none, with a warning (decision of 2026-11-12)."""
    refinement = result.refinement
    ins = refinement.model.ins
    bonds = [r for r in ins.records if r.keyword == 'BOND' and id(r) not in
             {id(item) for item in ins.after_hklf}]
    if not bonds and ins.acta is None:
        return

    def atom_names(record):
        return [word for word in record.words if word.upper() != '$H' and not insfile.is_number(word)]
    named = [r for r in bonds if atom_names(r)]
    named_ids = {id(r) for r in named}
    writing = [r for r in bonds if id(r) not in named_ids or any(
        word.upper() == '$H' for word in r.words)]
    if ins.acta is not None:
        # ACTA gives a BOND without names, whatever BOND lines the input has: the table of every bond (docs/findings/acta.md)
        writing.append(None)
    if named:
        explained = []
        if not writing:
            explained.append('no table is written')
            if any(len(atom_names(r)) == 1 for r in named):
                explained.append('shelxl writes none for one atom name')
        if any(len(atom_names(r)) >= 2 for r in named):
            explained.append('shelxl writes one block for two atom names, which takanawa does not')
        out.stars('Warning: BOND selection not verified%s: %s' % (
            ' (%s)' % '; '.join(explained) if explained else '',
            ', '.join(r.text for r in named)))
    if not writing:
        return
    from . import bond_listing
    from .shelx import connectivity
    graph = (tables.bond_graph if tables is not None else
             connectivity.build(ins, refinement.model.xray_structure))
    graph.sites = refinement.model.xray_structure.sites_frac()
    operators = (tables.bond_operators if tables is not None else
                 bond_listing.Operators(ins))
    include_h = any(word.upper() == '$H' for record in writing if record is not None for word in record.words)
    lines, notes = bond_listing.bond_lines(
        graph, operators, refinement, _su_written(result), include_h,
        tables.bond_hydrogens if tables is not None else None,
        getattr(tables, 'bond_hydrogen_images', None))
    if lines:
        out.gap(3)
    for line in lines:
        out.lst_only(line)
    for text in bond_listing.note_lines(notes):
        out.stars(text)
    _name_last_cycle_covariance(out, refinement)


def _geometry_tables(out, result, tables):
    """The tables of the geometry after the BOND tables, in SHELXL's order (docs/findings/listing-geometry.md):
    the torsion angles of CONF, the tables of RTAB (a table per code), the specified hydrogen bonds of
    `HTAB D A`, the least-squares planes of MPLA and the hydrogen bonds that the search of HTAB finds."""
    from . import bond_listing
    from .shelx import connectivity
    refinement = result.refinement
    ins = refinement.model.ins
    if not gl.has_geometry_tables(ins):
        return
    graph = (tables.bond_graph if tables is not None and getattr(tables, 'bond_graph', None) is not None else
             connectivity.build(ins, refinement.model.xray_structure))
    graph.sites = refinement.model.xray_structure.sites_frac()
    operators = (tables.bond_operators if tables is not None and getattr(tables, 'bond_operators', None) is not None
                 else bond_listing.Operators(ins))
    names = gl.Names(ins)
    measure = gl.Measure(graph, operators, refinement, _su_written(result))
    notes = {}

    def table(gap, lines, blank_after_heading=False):
        out.gap(gap)
        for k, line in enumerate(lines):
            out.lst_only(line)
            if blank_after_heading and k == 0:
                out.extra_blank()

    def warn(prefix):
        for text in bond_listing.note_lines(notes, prefix):
            out.stars(text)
        notes.clear()
        for text in bond_listing.note_lines(measure.notes, prefix):
            out.stars(text)
        measure.notes.clear()
    # CONF
    max_bond, explicit, listed = gl.read_conf(ins, names, notes)
    if listed or explicit:
        rows = (gl.conf_torsions(graph, max_bond) if listed else []) + explicit
        if rows:
            # SHELXL writes no heading for a CONF that finds no torsion angle (step L-6r)
            lines = gl.conf_lines(measure, rows)
            table(3, lines[:1] + lines[2:], blank_after_heading=True)
        warn('CONF')
    # RTAB
    for code, rows in gl.read_rtab(ins, names, notes).items():
        table(2, gl.rtab_lines(measure, code, rows))
    warn('RTAB')
    # HTAB with atom names, then MPLA, then the search
    search, named, odd = gl.htab_requests(ins)
    for text in odd:
        bond_listing.add_note(notes, 'form not verified, not written', text)
    donors = gl.hydrogen_donors(graph, notes) if (named or search) else None
    if named:
        entries = []        # (row, message) of the HTAB lines in the order they stand: SHELXL writes a row or its warning
        for record in named:
            row, message = gl.specified_row(measure, graph, ins, record, names, notes, donors)
            if row or message:
                entries.append((row, message))
        if entries:         # (SHELXL writes no heading where no line has a row or a warning)
            table(2, [gl.SPECIFIED_HEADING, gl.SPECIFIED_COLUMNS])
        for row, message in entries:
            if message:
                # the warning of a donor without a suitable hydrogen atom is on the terminal too
                out.stdout_only(message)
                out.lst_warning(message)
            else:
                out.lst_only(row)
        warn('HTAB')
    mpla_notes = {}     # the notes of the planes, printed even when no plane is written (a residue suffix)
    planes = gl.read_mpla(ins, names, mpla_notes)
    if planes:
        lines = gl.mpla_lines(measure, planes)
        table(3, lines)
        out.extra_blank()
        if any('with approximate esd' in line for line in lines):
            bond_listing.add_note(mpla_notes, 'esd of the angle to the previous plane not verified (SHELXL\'s '
                                  'approximate formula was not found: this one agrees for the angles of 54 degrees '
                                  'and more)', '%d planes' % len(planes))
    for text in bond_listing.note_lines(mpla_notes, 'MPLA'):
        out.stars(text)
    if planes:
        warn('MPLA')
    if search:
        if tables is not None and getattr(tables, 'htab_bonds', None) is not None:
            bonds, near, unverified = tables.htab_bonds, tables.htab_near, tables.htab_unverified
        else:
            unverified = []
            bonds, near = gl.find_hydrogen_bonds(graph, donors, unverified)
        if bonds:
            table(1, gl.htab_table_lines(operators, bonds))
            bond_listing.add_note(notes, 'search rows not verified (SHELXL leaves out some contacts that meet the '
                                  'conditions, by a rule not found)', '%d rows written' % len(bonds))
        for reason, rows in gl.htab_notes(operators, near, unverified, graph, bonds).items():
            for row in rows:
                bond_listing.add_note(notes, reason, row)
        warn('HTAB')


def _rms_lines(refinement):
    """The rms lines of the DFIX and of the DANG rows (listing-basics.md, section 3), and after both
    of them one warning for each reason that names the rows which may count differently from
    shelxl's value (rms.py)."""
    rows = refinement.display_rows()
    ins = refinement.model.ins
    lines, named = [], []
    dfix = rms.dfix_rms(rows, ins)
    if dfix.value is not None:
        lines.append(listing.rms_bond_length(dfix.value))
    named += dfix.named
    dang = rms.dang_rms(rows, ins, refinement.model.xray_structure)
    if dang.value is not None:
        lines.append(listing.rms_bond_angle(dang.value))
    named += dang.named
    lines += [listing.stars(message) for message in _named_rows(named, ins)]
    return lines


def _named_rows(named, ins):
    """One warning per rms and reason: the first three rows named and the count of the rest, as the
    restraint table names its uncertain rows (D-93).  A DANG row is named with its central atom."""
    groups = {}
    for item in named:
        groups.setdefault((item.row.kind, item.reason), []).append(item)
    messages = []
    for (kind, reason), items in groups.items():
        labels = _distinct_labels([_row_label(item.row, ins, centre=item.centre) for item in items])
        shown = ', '.join(labels[:3])
        if len(labels) > 3:
            shown += ', +%d more' % (len(labels) - 3)
        rms_name = 'DFIX values' if kind == 'DFIX' else 'DANG angles'
        messages.append('Warning: the rms of the %s: %s: %s' % (rms_name, reason, shown))
    return messages


def _row_label(row, ins, centre=None):
    """A restraint row as the warnings name it: the kind (with the RIGU zz, xz or yz group, the SIMU or
    ISOR component, the SUMP FVAR numbers), the atoms with their residue, PART and symmetry numbers, the
    central atom when there is one, and value, target and sigma (D-93).  The restraint table and the rms
    warnings share it."""
    refs = (ref for item in row.atoms for ref in (item if isinstance(item, tuple) else (item,)))
    names = ' '.join(listing.restraint_atom(ref, ins) for ref in refs)
    if centre is not None:
        names += ' centre ' + _centre_name(centre, ins)
    kind = row.kind
    if kind == 'RIGU' and row.group in (1, 2, 3):
        kind += ' ' + ('zz', 'xz', 'yz')[row.group - 1]
    elif kind in ('SIMU', 'ISOR'):
        kind += ' ' + ADP_COMPONENTS[row.group]
    if row.kind == 'SUMP' and row.variables:
        kind += ' [FVAR ' + ','.join(str(number) for _, number in row.variables) + ']'
    return (kind + (' ' + names if names else '')
            + ' (value=%.8g target=%.8g sigma=%.8g)' % (row.value, row.target, row.sigma))


def _centre_name(ref, ins):
    """The central atom of a DANG row: its name, and its symmetry operation when it is not the identity."""
    name = listing.restraint_atom(ref, ins)
    return name if ref.operation == IDENTITY else '%s (op %s)' % (name, ref.operation)


def _first_row_labels(rows, ins, shown=3):
    """([the first `shown` labels of _distinct_labels([_row_label(row, ins) for row in rows])], the number of rows), made
    without the label of every row (a table of RIGU and SIMU has more than a hundred thousand, and the warning names three):
    the labels are made for the first rows and for the rows that can have the same label as one of them, the rows of the same
    kind whose value, target and sigma agree to the eight digits of the label."""
    n = len(rows)
    if n <= 50 * shown:
        return _distinct_labels([_row_label(row, ins) for row in rows])[:shown], n
    import numpy as np
    kinds = np.array([row.kind for row in rows])
    numbers = [np.fromiter((getattr(row, name) for row in rows), dtype=float, count=n) for name in ("value", "target", "sigma")]
    near = np.zeros(n, dtype=bool)
    for head in rows[:shown]:
        same = kinds == head.kind
        for column, name in zip(numbers, ("value", "target", "sigma")):
            x = getattr(head, name)
            with np.errstate(invalid="ignore"):
                same &= ((column == x) | (np.abs(column - x) <= 2e-7 * np.maximum(np.abs(column), abs(x)))
                         | (np.isnan(column) & bool(np.isnan(x))))
        near |= same
    near[:shown] = True
    labels = {int(i): _row_label(rows[int(i)], ins) for i in np.flatnonzero(near)}
    from collections import Counter
    counts = Counter(labels.values())
    first, occurrences = [], Counter()
    for i in range(shown):
        label = labels[i]
        if counts[label] > 1:
            occurrences[label] += 1
            label = '%s [row %d]' % (label, occurrences[label])
        first.append(label)
    return first, n


def _distinct_labels(labels):
    """The labels, with '[row n]' after each one that several rows share (the restraint table's rule)."""
    from collections import Counter
    counts, occurrences, out = Counter(labels), Counter(), list(labels)
    for i, label in enumerate(labels):
        if counts[label] > 1:
            occurrences[label] += 1
            out[i] = '%s [row %d]' % (label, occurrences[label])
    return out


def _print_difference_map(out, result):
    """The highest peak and the deepest hole of the difference map, for an .ins
    with FMAP 2 (shelxl calculates no map without FMAP); the Q peaks went to the
    .res, and their table with the nearest atoms and the shortest distances between
    the peaks follows in the .lst (`_print_peaks`; none with a negative PLAN)."""
    if (result.refinement.twin_components and result.refinement.twin_law_rows is None
            and fourier_map_is_made(result.refinement)):
        # (the map of a general twin is shelxl's: the Q peaks, the highest peak and the deepest hole and the R1 after merging
        # agree on five twins of two to four components, docs/findings/twin.md, 0.4.0)
        out.stars("Twin difference Fourier map, R1 and Q peaks may differ from SHELXL")
    if result.difference_error is not None:
        out.stars(result.difference_error)
        return
    if result.difference is None and not fourier_map_is_made(result.refinement):
        return
    out.gap(2)
    out.lst_only(listing.ELECTRON_DENSITY)
    out.gap(1)
    if result.difference is None:
        # a grid without an interior node (nl of 1 or 2): shelxl gives this line and no peaks
        return
    for kind, e in (("Highest peak", result.difference.highest),
                    ("Deepest hole", result.difference.deepest)):
        out.line(listing.peak(kind, e.height, e.frac, e.distance or 0.0, e.atom or ""))
    _print_peaks(out, result)


def _print_peaks(out, result):
    """The tables of the Q peaks after the highest peak and the deepest hole (peaks_listing.py): the peaks with their
    four nearest atoms and the shortest distances between them.  A negative PLAN has the drawing of the molecule in
    their place in SHELXL, which takanawa does not make (the warning of the policy): no table then.  A failure is
    reported as shelxl's errors are."""
    refinement = result.refinement
    setting = fourier.settings(refinement.model.ins)
    if setting is None or setting.plan_negative:
        return
    try:
        xs = fourier.output_structure(refinement.model)
        atoms = refinement.model.ins.atoms
        labels = [s.label.upper() + peaks_listing.mark(atoms[i].part) for i, s in enumerate(xs.scatterers())]
        peaks = result.difference.peaks
        rows = [listing.q_peak_row(k, p.frac, p.occupancy, p.height,
                                   peaks_listing.nearest_atoms(xs, p.frac, labels))
                for k, p in enumerate(peaks, 1)]
        pairs, border = peaks_listing.peak_pairs(xs, [p.frac for p in peaks]) if len(peaks) > 0 else ([], [])
    except Exception as e:      # noqa: BLE001 - reported as shelxl reports errors
        out.stars("Fourier peaks: %s: %s" % (type(e).__name__, e))
        return
    out.gap(2)
    out.lst_only(listing.Q_PEAKS_HEADING)
    out.gap(1)
    out.lst_only(listing.Q_PEAKS_COLUMNS)
    out.gap(1 if rows else 2)       # a table of no peak has the two blank lines before the line about the pairs
    for row in rows:
        out.lst_only(row)
    out.gap(1 if rows else 2)
    if pairs:
        out.lst_only(listing.PEAK_DISTANCES_HEADING)
        out.gap(1)
        for line in listing.peak_distance_lines(pairs):
            out.lst_only(line)
    else:
        out.lst_only(peaks_listing.NO_PAIRS)
    for text in peaks_listing.warnings(xs, [p.frac for p in peaks], [p.occupancy for p in peaks], border,
                                      any(atom.part for atom in atoms)):
        out.stars(text)


def _principal_displacements(out, refinement, more0=False):
    """The table of principal values of U (name.lst) with the NPD marks,
    and the count of the atoms that may be split and of the NPD ones: in name.lst
    after the table, on the terminal right after the R1 line (docs/findings/npd.md).  SHELXL writes
    no table (nor its heading) with MORE 0 or when no atom has a U tensor to diagonalise."""
    rows = refinement.principal_displacements()
    n_npd = sum(adp.is_npd(values) for _, values, _ in rows)
    n_split = sum(split for _, _, split in rows)
    split_labels = [label for label, _, split in rows if split]
    if split_labels:
        out.stars('Warning: may be split into position order may differ from SHELXL: '
                  + ', '.join(split_labels))
    if rows and not more0:
        out.gap(3)
        out.lst_only(listing.principal_header())
        out.gap(1)
        structure = refinement.stored_structure()
        scatterers = (sc for sc in structure.scatterers()
                      if sc.flags.use_u_aniso() or sc.u_iso < 0.0)
        for (label, values, split), scatterer in zip(rows, scatterers):
            positions = adp.split_positions(scatterer, structure.unit_cell()) if split else None
            out.lst_only(listing.principal_row(label, values, npd=adp.is_npd(values),
                                               split_positions=positions))
    summary = listing.split_npd_summary(n_split, n_npd)
    out.gap(1)
    out.lst_only(summary)
    out.stdout_only(summary)


def list_code(ins):
    """The LIST the .fcf is written for: the last one before HKLF, LIST 6 when there is none (LIST 4 when there is an
    ACTA before HKLF: docs/findings/acta.md), as shelxl writes it.  shelxl reads no LIST between HKLF and END
    (findings O02), so one there is not used."""
    after_hklf = {id(r) for r in ins.after_hklf}
    lists = [r for r in ins.records
             if r.keyword == "LIST" and r.words and id(r) not in after_hklf]
    return int(float(lists[-1].words[0])) if lists else 4 if ins.acta is not None else 6


def note_message(note):
    """The text of the warning (` ** <text> **`) of a note of the input: `Warning: ` and the note; a note that is a
    ' ** ... **' line already (the CHIV centres) or begins with `Warning:` (the CONN selectors) as it is."""
    text = note.strip()
    if text.startswith("**") and text.endswith("**"):
        return text[2:-2].strip()
    return text if text.startswith("Warning:") else "Warning: %s" % text


def _fcf_document(result, label, vector_length=fcf.VECTOR_LENGTH):
    """The Document of the .fcf for the LIST the .ins asks for (see list_code); `vector_length`: SHELXL's maximum vector length (the -c of
    the command line less 1), which the blocks of the LIST 4 of a general twin are (fcf.listed_order)."""
    ins = result.refinement.model.ins
    return fcf.document(result.refinement, ins, label, list_code(ins), vector_length)


def _fcf_text(result, label, vector_length=fcf.VECTOR_LENGTH):
    """The .fcf for the LIST the .ins asks for (see list_code)."""
    return fcf.write(_fcf_document(result, label, vector_length))


def _write_cif(out, name, result, tables, ins_path, hkl_path, res_path):
    """name.cif, which ACTA asks for, from the objects of the run and the files it read and wrote (cif_writer).  SHELXL
    writes none without an ACTA, or when the run stops, and then leaves a name.cif that is there.  takanawa writes it to
    another file first and puts that in its place, so that a run that cannot write it does not leave half of one; it says
    then that the name.cif there is not of this run."""
    target = Path(name + ".cif")
    temporary = target.with_name("%s.%d.tmp" % (target.name, os.getpid()))
    try:
        from . import cif_writer
        if getattr(tables, "cif_hydrogens_error", None):
            raise ValueError("the H atoms of the bonds were not found: %s" % tables.cif_hydrogens_error)
        fab_text = None
        if result.refinement.abin is not None:
            fab_text = ins_path.with_suffix(".fab").read_bytes().decode("latin-1")
        document = cif_writer.write(result, tables, Path(name).name, res_path.read_text(encoding="latin-1"),
                                    hkl_path.read_bytes().decode("latin-1"), fab_text)
        temporary.write_bytes(document.text.encode("latin-1", "replace"))
        os.replace(temporary, target)
    except Exception as error:      # noqa: BLE001 - the refinement is done: its other files stay
        out.stars("Warning: %s was NOT written (%s: %s); a %s that is there is from an earlier run" % (
            target.name, type(error).__name__, error, target.name))
        return
    finally:
        try:
            temporary.unlink()
        except OSError:
            pass
    if document.unknown:
        # one line for all of them: the items that SHELXL fills and takanawa writes '?'
        out.stars("Warning: %s has '?' for items that takanawa does not make: %s" % (
            target.name, ", ".join(tag for tag, _ in document.unknown)))
    if document.refused:
        out.stars("Warning: lines of %s after the data are not in %s as written: %s" % (
            hkl_path.name, target.name, "; ".join("%s (%s)" % item for item in document.refused)))


def run(name, threads=None, stream=None, flags=None):
    """The takanawa command for `name`; returns the exit code (0, as shelxl,
    also when the run stops with an error).  `flags` are the flags of the command line by letter
    (cli.parse), which the `Command line parameters` line shows."""
    name = str(name)
    label = Path(name).name         # the name as the listing shows it
    ins_path, hkl_path, res_path, lst_path = (
        Path(name + suffix) for suffix in (".ins", ".hkl", ".res", ".lst"))
    started = time.perf_counter()
    out = Listing(lst_path, stream)
    # the workers of the normal equations (fork_blocks): -t of them, one for each core without -t
    fork_blocks.configure(threads or os.cpu_count() or 1, flush=(out.flush,))
    # `--gpu` (or TAKANAWA_GPU=always, for the tests): once the structure is known (`gpu.plan` in refine_files) the card is left alone
    # (a small structure) or opened in a thread of its own; what the run says of it is one line of name.lst (the GPU's name, or that a
    # small structure is left to the CPU) or one warning on the screen and in name.lst (a card that cannot be used, or that failed):
    # above the first cycle, where it is decided
    wanted = bool((flags or {}).get("gpu")) or gpu.environment_always()
    gpu.configure(wanted, gpu.environment_always(), inform=lambda text: out.lst_note(" " + text),
                  warn=lambda text: out.stars("Warning: " + text))
    if wanted:
        gpu.begin(gpu.EARLY_STAGE)
    # shelxl closes the run with its 'finished' box, except when it cannot open
    # the .ins or the .hkl
    closing = True
    finished = False
    try:
        # the terminal starts with a blank line as shelxl's does, name.lst as well
        out.stdout_only()
        out.gap(1)
        for line in listing.start_frame(label, time.strftime("%H:%M:%S on %d-%b-%Y"), __version__):
            out.line(line)
        if threads:
            _set_threads(threads)
        out.stdout_only()
        out.gap(1)
        out.line(listing.command_line(name, flags, _threads_in_use()))
        out.stdout_only()
        out.gap(1)
        out.line(listing.running(_threads_in_use(), os.cpu_count() or 1))
        out.stdout_only()
        out.gap(1)
        if not ins_path.exists():
            out.stdout_only(listing.stars("CANNOT OPEN FILE %s" % ins_path.name))
            closing = False
            return 0
        res_path.write_text("")
        for line in _input_listing(ins_path.read_text(encoding="latin-1")):
            out.lst_only(line)
        try:
            tables = _RestraintTables(out)
            tables.vector_length = (flags or {}).get("c", 624)
            early_warnings = []

            def exti_warning(message):
                out.lst_stars(message)
                early_warnings.append(message)

            def swat_warning(message):
                # SHELXL leaves a blank line between the echo of the .ins and this warning
                out.lst_warning("")
                exti_warning(message)

            def hklf_warning(message):
                # SHELXL leaves a blank line between the echo of the .ins and its warning about the matrix of HKLF
                out.lst_warning("")
                out.early_stars(message)

            def merg_warning(message):
                # SHELXL leaves a blank line after the table of the operators for the equivalent atoms, and two after
                # the line `Floating origin restraints generated` (the blank line that follows that line otherwise, in
                # front of `Reflections read`, is in front of the message then: listing_values.reflection_lines)
                out.lst_warning("")
                if getattr(tables, "floating_origin", False):
                    out.lst_warning("")
                exti_warning(message)
            result = refine_files(
                ins_path, hkl_path, res_path, strict=True,
                log=_print_cycle(out, tables), warn=lambda w: out.early_stars(w), note=out.early_note,
                # OMIT h k l counts as rejected, not suppressed (shelxl)
                on_data=lambda rep: _print_data(out, rep, early_warnings, getattr(tables, 'ins', None),
                                                getattr(tables, 'floating_origin', False)),
                on_model=lambda model, contents: _print_model(out, model, contents),
                on_exti_warning=exti_warning, on_merg_warning=merg_warning, on_hklf_warning=hklf_warning,
                on_swat_warning=swat_warning,
                stop_file=Path(name + ".fin"),
                fcf_file=Path(name + ".fcf"), restraint_tables=tables)
        except policy.Refused as e:
            out.flush_early()
            for message in e.errors:
                out.stars(message)
            return 0
        except AbinStop as e:
            # SHELXL's first structure-factor calculation names the classes, and the error follows as TwstStop's does
            # (a blank line, the error, and the time profile, all zero); name.res is the input as a .res, name.fcf is empty
            _print_missing_partial_factors(out, e, tables)
            out.stdout_only()
            out.lst_warning("")
            out.stars(str(e))
            out.gap(3)
            for line in listing.time_profile():
                out.lst_only(line)
            finished = True
            return 0
        except FabOpenStop as e:
            out.flush_early()
            out.stdout_only()
            out.stdout_only(listing.stars(str(e)))
            out.stdout_only()
            closing = False
            return 0
        except TwstStop as e:
            # SHELXL has written the heading of `Reflection statistics`: a blank line, the error, and its time profile
            # (all zero) follow; name.res is empty and name.fcf is as it was (TwstStop)
            out.stdout_only()
            out.lst_warning("")
            out.stars(str(e))
            out.gap(3)
            for line in listing.time_profile():
                out.lst_only(line)
            finished = True
            return 0
        except (_hklf5().FormatError, ReadStop) as e:
            # an error of the reading, after `Read instructions and data` and the messages of the reading; the line
            # SHELXL stops at stands between the ruler of the columns and the error (the stars), as it writes it
            out.stdout_only(listing.read_instructions())
            out.flush_early()
            for message in early_warnings:
                out.stdout_only(listing.stars(message))
            ruler = list(e.lines) if isinstance(e, _hklf5().FormatError) else []
            for text in ("", *ruler, *([""] if ruler else []), listing.stars(str(e)), ""):
                out.stdout_only(text)
                out.lst_warning(text)
            return 0
        except (Stop, NegativeOccupancyError, insfile.InsError, lexer.LexError, reflections.NoData) as e:
            out.flush_early()
            if str(e).startswith("CANNOT OPEN FILE"):
                # shelxl writes this to the terminal only, and does not close the run
                out.stdout_only(listing.stars(str(e)))
                closing = False
            else:
                for message in getattr(e, "messages", None) or [str(e)]:
                    if isinstance(message, insfile.OpenStars):
                        out.line(" ** %s" % message)
                    else:
                        out.stars(message)
            return 0
        except Exception as e:      # noqa: BLE001 - any other failure, as shelxl
            # would report it: a ' ** ... ** ' line, exit code 0
            out.flush_early()
            out.stars("%s: %s" % (type(e).__name__, e))
            return 0
        last_correlation = getattr(tables, "last_correlation", None)
        if last_correlation is not None:
            # the correlation table of the last cycle (MORE 1 and the default) follows its Max. shift line
            _correlation_block(out, last_correlation, None)
        for note in result.notes:
            # the notes of the input (the f' and f'' taken for an element without DISP, ...) are takanawa's own lines:
            # warnings, as every line SHELXL does not write (D-89, D119)
            out.stars(note_message(note))
        for message in result.end_warnings:
            out.stars(message)
        try:
            document = _fcf_document(result, label, _vector_length(tables))
            Path(name + ".fcf").write_text(fcf.write(document), encoding="latin-1")
            if document.tied_rows:
                out.stars("Warning: LIST 4 of a general twin has %d rows written under the same index as another row of their block; "
                          "their order may differ from SHELXL's" % document.tied_rows)
        except Exception as e:      # noqa: BLE001 - reported as shelxl reports errors
            out.stars("%s: %s" % (type(e).__name__, e))
        try:
            _final(out, result, tables)
        except Exception as e:      # noqa: BLE001 - as above
            out.stars("%s: %s" % (type(e).__name__, e))
        if result.refinement.model.ins.acta is not None:
            _write_cif(out, name, result, tables, ins_path, hkl_path, res_path)
        times = dict(result.timing or {})
        fitted_seconds = getattr(getattr(result.refinement, 'model', None),
                                 'fitted_shape_seconds', None)
        if fitted_seconds is not None:
            times["Fit rigid groups"] = fitted_seconds
        out.gap(2)
        for line in listing.time_profile(times):
            out.lst_only(line)
        finished = True
        return 0
    finally:
        fork_blocks.configure()
        gpu.finish()
        out.flush_early()
        out.end_borrowing()
        if closing:
            # no 'Please cite' paragraph between the profile and the frame (spec §9.3)
            out.stdout_only()
            out.gap(2 if finished else 1)
            for line in listing.end_frame(label, time.strftime("%H:%M:%S"),
                                          time.perf_counter() - started):
                out.line(line)
        out.close()
