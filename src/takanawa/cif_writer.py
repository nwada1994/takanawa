"""name.cif, which an ACTA asks for (spec §9.5; docs/findings/cif-output.md).

The order of the items, the columns of the loops, the places of the values and the blank lines are those of SHELXL 2025/1.
The sentences that SHELXL writes are not copied: they are said in takanawa's own words.  Each item is made in one
function, and every value is taken from the objects that name.lst, name.res and name.fcf are made from: nothing is
calculated a second time and name.lst is never read back.  An item whose value takanawa cannot make is '?', and the
writer keeps its name for the one warning that the command writes (`Document.unknown`).

The input of the writer is the result of the run (job.JobResult), the tables made for name.lst (job._RestraintTables) and
the texts of name.res, name.hkl and name.fab.
"""

from __future__ import annotations

import math
import re
from typing import NamedTuple

import numpy as np
import textwrap
from cctbx import sgtbx

from . import __version__, atom_listing, bond_listing, cellsummary, fcf, listing, listing_values, reflections
from . import geometry_listing as gl
from .shelx import connectivity, insfile, policy
from .shelx.model import disp_fallback
from .shelx.restraints import AtomRef

PROGRAM = "takanawa-%s" % __version__
IDENTITY = "x,y,z"
VALUE_COLUMN = 34               # the column of a value, counted from 0 (SHELXL)
UNKNOWN = "?"
INAPPLICABLE = "."
# the su below which a parameter is one that no cycle refined (or that symmetry fixes)
NO_SU = 1e-9
# SHELXL writes no larger su of the Flack x (name.lst and name.cif)
MOST_FLACK_SU = 0.999
# the anodes SHELXL 2025/1 names, within 0.001 A of the wavelength
RADIATION = ((0.71073, "MoK\\a"), (1.54178, "CuK\\a"), (0.56086, "AgK\\a"), (1.34139, "GaK\\a"))


class Document(NamedTuple):
    text: str
    unknown: tuple              # ((item name, why), ...) of the items written '?' that SHELXL would have filled
    refused: tuple = ()         # ((tag, why), ...) of lines of name.hkl after the data that were not put into the CIF


def checksum(text):
    """The checksum of SHELXL for the files it embeds: over the bytes of `text` above the space."""
    data = np.frombuffer(text.encode("latin-1"), dtype=np.uint8)
    total = int(data[data > 32].sum(dtype=np.int64))
    return ((total % 714025) * 1366 + 150889) % 714025 % 100000


def embedded_text(text):
    """A file as SHELXL puts it in a text field: every line without its trailing blanks, and a line that begins with ';'
    (which would end the field) begins with ')' instead."""
    lines = text.split("\n")
    if lines and lines[-1] == "":
        lines.pop()
    return "".join((")" + line[1:] if line.startswith(";") else line).rstrip(" ") + "\n" for line in lines)


def embedded_lines(tag, checksum_tag, text):
    body = embedded_text(text)
    return [tag, ";", *body.split("\n")[:-1], ";", "%-22s%5d" % (checksum_tag, checksum(body))]


def data_end(hkl_text):
    """The lines of name.hkl after the line that ends the data (`reflections.ends_data`), or () without one."""
    lines = hkl_text.split("\n")
    for i, line in enumerate(lines):
        if reflections.ends_data(line.rstrip("\r")):
            return tuple(rest.rstrip("\r \t") for rest in lines[i + 1:])
    return ()


_RESERVED = ("data_", "loop_", "save_", "stop_", "global_")


def _cif_word(text):
    """(value, what follows it, None) of the text after a tag, read as CIF reads one value, or (None, None, why) where the text
    is no value that can be written into a CIF.  A comment behind the value is no part of what follows it."""
    if text[0] in "'\"":
        quote, position = text[0], 1
        while True:
            end = text.find(quote, position)
            if end < 0:
                return None, None, "a quote that is not closed"
            if end + 1 == len(text) or text[end + 1] in " \t":
                break
            position = end + 1
        value, rest = text[:end + 1], text[end + 1:]
    else:
        value = re.match(r"[^ \t]+", text).group()
        rest = text[len(value):]
        if value.startswith("#"):
            return None, None, "a comment where the value should be"
        if value[0] in "_$[]" or value.lower().startswith(_RESERVED):
            return None, None, "a value that begins with a word or a sign that CIF keeps for itself"
    rest = rest.strip(" \t")
    return value, "" if rest.startswith("#") else rest, None


def _quoted(text):
    """`text` in quotes, or None where neither kind of quote can hold it."""
    for quote in "'\"":
        if quote not in text:
            return quote + text + quote
    return None


class HklItems(NamedTuple):
    items: dict             # {tag: the lines that replace its '?'}
    refused: tuple          # ((tag, why), ...) of the lines that give an item which is not taken


def hkl_items(hkl_text):
    """The items that the lines of name.hkl after the data give, as SHELXL takes them.  A line `_tag value` is taken as it is
    written (without the blanks around it).  A tag alone counts only when its line begins with a blank: a text between two
    lines that begin with ';' (or ')', as a hkl file extracted from a CIF has them) is then its value, or a quoted value on the
    next line.  Of two lines with one tag the last counts.

    Where SHELXL would write what is not a CIF (a quote or a text that is not closed, a value that begins with `data_`,
    `loop_` or `#`, more than one value) takanawa does not write it: several plain words are put in quotes, the rest is
    refused and named in `refused`."""
    items, refused = {}, {}
    lines = data_end(hkl_text)

    def take(tag, value):
        items[tag] = value
        refused.pop(tag, None)

    def refuse(tag, why):
        refused[tag] = why
        items.pop(tag, None)

    def pass_over(tag, why):
        # a line that SHELXL does not take: a value of an earlier line stays
        refused[tag] = why

    i = 0
    while i < len(lines):
        stripped = lines[i].lstrip(" \t")
        indented = stripped != lines[i]
        i += 1
        if lines[i - 1][:1] in (";", ")"):
            # a text that no tag line takes: what is inside it is no item
            end = next((j for j in range(i, len(lines)) if lines[j][:1] in (";", ")")), None)
            if end is not None:
                i = end + 1
            continue
        if not stripped.startswith("_"):
            continue
        words = stripped.split(" ", 1)
        tag = words[0]
        if "\t" in tag:
            pass_over(tag.split("\t")[0], "a tab after the name, which SHELXL does not take")
            continue
        after = words[1].strip(" \t") if len(words) > 1 else ""
        if after:
            value, rest, why = _cif_word(after)
            if why is not None:
                refuse(tag, why)
            elif not rest:
                take(tag, [stripped])
            else:
                text = re.split(r"[ \t]#", after)[0].rstrip(" \t")
                quoted = None
                if after[0] not in "'\"" and not any(word.startswith("_") for word in text.split()[1:]):
                    quoted = _quoted(text)
                if quoted is None:
                    refuse(tag, "more than one value on the line")
                else:
                    take(tag, ["%s %s" % (tag, quoted)])
            continue
        following = lines[i] if i < len(lines) else ""
        if following[:1] in (";", ")"):
            end = next((j for j in range(i + 1, len(lines)) if lines[j][:1] in (";", ")")), None)
            body = [";" + following[1:], *lines[i + 1:end]]
            i = len(lines) if end is None else end + 1
            if not indented:
                pass_over(tag, "the line of the name does not begin with a blank, so SHELXL does not take it")
            elif end is None:
                refuse(tag, "a text that no line with ';' closes")
            elif body == [";"]:
                refuse(tag, "an empty text")
            else:
                take(tag, [tag, *body, ";"])
                closing = lines[end][1:].strip(" \t")
                if closing and not closing.startswith("#"):
                    refused[tag] = "what stands behind the closing ';' of the text is not used"
            continue
        value = following.strip(" \t")
        if not indented:
            pass_over(tag, "the line of the name does not begin with a blank, so SHELXL does not take it")
        elif value[:1] in ("'", '"'):
            _, rest, why = _cif_word(value)
            i += 1
            if why is not None or rest:
                refuse(tag, why or "more than one value on the line")
            else:
                take(tag, [tag, " " + value])
        else:
            refuse(tag, "no value")
    return HklItems(items, tuple(refused.items()))


def number(value, su, digits, most=5):
    """A value with its su in brackets in the units of its last digit, as SHELXL's CIF has it: as many decimals as give an su
    of 2 to 19, but no more than `most` (an su smaller than that is written 0 or 1); with `su` None, `digits` decimals."""
    if su is None:
        if abs(value) < 0.5 * 10 ** -digits:
            value = 0.0                     # no "-0.000"
        return "%.*f" % (digits, value)
    decimals = most
    while decimals > 0 and round(su * 10 ** decimals) > 19:
        decimals -= 1
    return "%.*f(%d)" % (decimals, value, round(su * 10 ** decimals))


def refined(su):
    """`su`, or None for a value that no cycle refined (or that symmetry fixes)."""
    return su if su is not None and su > NO_SU else None


def plain(value, digits=4):
    """A number with up to `digits` decimals, without the zeros that follow them."""
    text = "%.*f" % (digits, value)
    return text.rstrip("0").rstrip(".") if "." in text else text


def item(tag, value, column=VALUE_COLUMN):
    """One item on a line, the value at the column that SHELXL writes it."""
    return "%-*s%s" % (column, tag, value) if len(tag) < column else "%s %s" % (tag, value)


def short_lines(lines):
    """`lines` with the paragraphs of the text fields (between two lines that begin with ';') filled again where a line has more
    than 80 characters: the checks of a CIF (PLATON's alert 802) name longer lines."""
    out, paragraph, inside = [], [], False

    def close():
        if any(len(line) > 80 for line in paragraph):
            words = " ".join(line.strip() for line in paragraph)
            out.extend(textwrap.wrap(words, 79, initial_indent=" ", subsequent_indent=" ", break_long_words=False,
                                     break_on_hyphens=False))
        else:
            out.extend(paragraph)
        paragraph.clear()

    for line in lines:
        if line.startswith(";"):
            close()
            inside = not inside
            out.append(line)
        elif inside and line.strip():
            paragraph.append(line)
        else:
            close()
            out.append(line)
    close()
    return out


class Twin(NamedTuple):
    components: int
    inverts: bool               # a twin law has the determinant -1 (SHELXL: an inversion twin)
    perfect: bool               # no BASF: the fractions are equal and fixed


class Writer:
    def __init__(self, result, tables, name, res_text, hkl_text, fab_text=None):
        self.result = result
        self.tables = tables
        self.name = name
        self.res_text, self.hkl_text, self.fab_text = res_text, hkl_text, fab_text
        self.refinement = result.refinement
        self.model = self.refinement.model
        self.ins = self.model.ins
        self.report = result.reflection_report
        self.final = result.final
        self.structure = self.refinement.stored_structure()
        self.xs = self.model.xray_structure
        self.su_written = listing_values.su_written(self.ins, result.cycles)
        self.tail = hkl_items(hkl_text)          # (HklItems)
        self.unknown = []
        self.graph = tables.bond_graph if getattr(tables, "bond_graph", None) is not None else connectivity.build(
            self.ins, self.xs)
        self.graph.sites = self.xs.sites_frac()
        # the bonds are those of the model as it starts, as in name.lst and as SHELXL has them
        self.hydrogens = getattr(tables, "cif_hydrogens", None)
        if self.hydrogens is None:
            self.hydrogens = bond_listing.hydrogen_neighbours(self.graph)
        self.operators = cif_operators(self.ins.symm, self.ins.latt)

    # ---- the pieces ----------------------------------------------------------------------------------------------------

    def cannot(self, tag, why):
        """'?' for an item whose value takanawa does not make; the command names it."""
        self.unknown.append((tag, why))
        return UNKNOWN

    def document(self):
        lines = [" ", "data_%s" % "_".join(self.name.split()) if self.name.split() else "data_", " "]
        for section in (self.identity, self.atom_types, self.space_group, self.cell, self.crystal, self.diffraction,
                        self.reflections, self.computing, self.refine, self.atoms, self.geometry, self.difference):
            lines += section()
        lines, refused = self.apply_tail(short_lines(lines))
        lines += self.embedded()
        return Document("\n".join(lines) + "\n", tuple(dict(self.unknown).items()), refused)

    def apply_tail(self, lines):
        """The items of the lines after the data of name.hkl stand where takanawa has '?' as SHELXL has it.  An item that
        takanawa marks as unknown (`self.unknown`) is one that SHELXL makes itself, and the lines of the file do not replace it.
        Returns the lines and the refused lines of the file that are about an item that is left '?' otherwise."""
        unknown = {tag for tag, _ in self.unknown}
        out, open_items = [], {}
        for line in lines:
            words = line.split()
            if len(words) == 2 and words[1] == UNKNOWN and words[0].startswith("_") and words[0] not in unknown:
                open_items[words[0].lower()] = words[0]
                if words[0] in self.tail.items:
                    out += self.tail.items[words[0]]
                    continue
            out.append(line)
        refused = [(tag, why) for tag, why in self.tail.refused if tag.lower() in open_items]
        refused += [(tag, "SHELXL takes a name only as %s writes it" % open_items[tag.lower()]) for tag in self.tail.items
                    if tag.lower() in open_items and tag != open_items[tag.lower()]]
        return out, tuple(refused)

    # ---- the chemistry and the symmetry --------------------------------------------------------------------------------

    def identity(self):
        lines = [item("_audit_creation_method", "'%s'" % PROGRAM),
                 item("_chemical_name_systematic", UNKNOWN), item("_chemical_name_common", UNKNOWN),
                 item("_chemical_melting_point", UNKNOWN), item("_chemical_formula_moiety", UNKNOWN),
                 "_chemical_formula_sum"]
        formula = self.formula_sum()
        lines.append(" '%s' " % formula if formula is not None else " " + self.cannot(
            "_chemical_formula_sum", "no UNIT with a number for each SFAC"))
        summary = cellsummary.summary(self.ins)
        z = self.ins.z
        lines.append(item("_chemical_formula_weight", "%.2f" % (summary.cell_wt / z) if summary and z else self.cannot(
            "_chemical_formula_weight", "the cell weight or Z is not known")))
        lines.append("")
        return lines

    def formula_sum(self):
        ins = self.ins
        if not ins.unit or len(ins.unit) != len(ins.sfac) or not ins.z:
            return None
        counts = {}
        for label, n in zip(ins.sfac, ins.unit):
            symbol = label[:1].upper() + label[1:].lower()
            counts[symbol] = counts.get(symbol, 0.0) + n / ins.z
        if "C" in counts:
            order = ["C"] + (["H"] if "H" in counts else []) + sorted(k for k in counts if k not in ("C", "H"))
        else:
            order = sorted(counts)
        words = []
        for symbol in order:
            text = "%.2f" % counts[symbol]
            text = text[:-3] if text.endswith(".00") else text         # SHELXL: C20.50, but I2
            if text != "0":
                words.append(symbol if text == "1" else symbol + text)
        return " ".join(words)

    def atom_types(self):
        lines = ["loop_", " _atom_type_symbol", " _atom_type_description", " _atom_type_scat_dispersion_real",
                 " _atom_type_scat_dispersion_imag", " _atom_type_scat_source"]
        written = {label.upper() for label in self.ins.disp}
        for index, label in enumerate(self.ins.sfac):
            symbol = label[:1].upper() + label[1:].lower()
            values = None
            for scatterer in self.xs.scatterers():
                if scatterer.scattering_type.upper() == label.upper():
                    values = (scatterer.fp, scatterer.fdp)
                    break
            if values is None:
                for key, pair in self.model.disp.items():
                    if key.upper() == label.upper():
                        values = pair[:2]
                        break
            if values is None:          # no atom of the element and no DISP: what an atom would take, as SHELXL writes
                values = disp_fallback(symbol, self.model.wavelength)[:2]
            texts = ["%9.4f" % value for value in values]
            lines.append(" '%s'  '%s'%s%s" % (symbol, symbol, *texts))
            lines.append(" '%s'" % self.scattering_source(index in self.ins.sfac_long, label.upper() in written,
                                                          self.dispersion_source(symbol)))
        lines.append(" ")
        return lines

    def dispersion_source(self, symbol):
        """What gives f', f'' of an element without DISP: "iucr" (International Tables Vol C Table 4.2.6.8),
        "sasaki" or "mo" (model.disp_fallback; for an element without atoms what it would give)."""
        for key, source in self.model.disp_sources.items():
            if key.upper() == symbol.upper():
                return source
        return disp_fallback(symbol, self.model.wavelength)[2]

    def scattering_source(self, coefficients, from_disp, dispersion):
        """Where the scattering factor and f', f'' of an element came from (no ' or " in it: it stands between quotes).  With
        `coefficients` (a long SFAC line) SHELXL names the International Tables all the same; takanawa names the input.
        `dispersion` is dispersion_source's."""
        if coefficients:
            return "SFAC (f) and DISP (f-prime, f-double-prime) of the input" if from_disp else (
                "SFAC of the input (f, f-prime, f-double-prime)")
        if from_disp:
            return "International Tables Vol C 6.1.1.4 (f), DISP (f-prime, f-double-prime)"
        if dispersion == "iucr":
            return "International Tables Vol C Tables 4.2.6.8 and 6.1.1.4"
        if dispersion == "mo":
            return "International Tables Vol C Tables 4.2.6.8 (values of Mo K-alpha) and 6.1.1.4"
        return "International Tables Vol C 6.1.1.4 (f), Sasaki (f-prime, f-double-prime)"

    def space_group(self):
        symbols = space_group_items(self.xs.space_group())
        if symbols is None:
            symbols = (UNKNOWN,) * 4
        system, table_number, hermann, hall = symbols
        quoted = [UNKNOWN if text == UNKNOWN else "'%s'" % text for text in (hermann, hall)]
        lines = [item("_space_group_crystal_system", system),
                 item("_space_group_IT_number", table_number, VALUE_COLUMN + (table_number == UNKNOWN)),
                 item("_space_group_name_H-M_alt", quoted[0]), item("_space_group_name_Hall", quoted[1]), " ",
                 "_shelx_space_group_comment", ";",
                 "The names of the space group above are comments only: the symmetry of this refinement is the list of",
                 "operations below, which alone defines it.", ";", " ", "loop_", " _space_group_symop_operation_xyz"]
        lines += [" '%s'" % fcf.format_operator(op) for op in self.operators]
        lines.append(" ")
        return lines

    # ---- the cell and the crystal ----------------------------------------------------------------------------------------

    def cell(self):
        cell = self.ins.cell
        su = tuple(self.ins.cell_su or (0.0,) * 6)
        names = ("_cell_length_a", "_cell_length_b", "_cell_length_c", "_cell_angle_alpha", "_cell_angle_beta",
                 "_cell_angle_gamma")
        lines = []
        for k, tag in enumerate(names):
            text = number(cell[k], su[k], 4) if su[k] > 0 else plain(cell[k], 6)
            lines.append(item(tag, text))
        volume = self.xs.unit_cell().volume()
        volume_su = volume_esd(cell, su, self.xs.space_group())
        lines.append(item("_cell_volume", number(volume, refined(volume_su), 3, 3)))
        temperature = self.temperature()
        lines += [item("_cell_formula_units_Z", plain(self.ins.z, 3) if self.ins.z else self.cannot(
            "_cell_formula_units_Z", "no ZERR")),
            item("_cell_measurement_temperature", temperature),
            item("_cell_measurement_reflns_used", UNKNOWN), item("_cell_measurement_theta_min", UNKNOWN),
            item("_cell_measurement_theta_max", UNKNOWN), " "]
        return lines

    def temperature(self):
        return "%.0f(2)" % (self.ins.temperature + 273)

    def crystal(self):
        summary = cellsummary.summary(self.ins)
        lines = [item("_exptl_crystal_description", UNKNOWN), item("_exptl_crystal_colour", UNKNOWN),
                 item("_exptl_crystal_density_meas", UNKNOWN), item("_exptl_crystal_density_method", UNKNOWN)]
        rho = "%.3f          " % summary.rho if summary else self.cannot(
            "_exptl_crystal_density_diffrn", "no UNIT with a number for each SFAC")
        lines.append(item("_exptl_crystal_density_diffrn", rho))
        f000 = fcf.f000_from_unit(self.ins)
        lines.append(item("_exptl_crystal_F_000", "%.0f" % f000 if f000 is not None else self.cannot(
            "_exptl_crystal_F_000", "no UNIT with a number for each SFAC")))
        lines += [item("_exptl_transmission_factor_min", UNKNOWN), item("_exptl_transmission_factor_max", UNKNOWN)]
        size = self.crystal_size()
        for tag, value in zip(("max", "mid", "min"), size or (None,) * 3):
            lines.append(item("_exptl_crystal_size_" + tag, "%.3f" % value if value is not None else UNKNOWN))
        lines.append(item("_exptl_absorpt_coefficient_mu", "%.3f" % summary.mu if summary else self.cannot(
            "_exptl_absorpt_coefficient_mu", "no UNIT with a number for each SFAC")))
        for tag in ("_shelx_estimated_absorpt_T_min", "_shelx_estimated_absorpt_T_max"):
            lines.append(item(tag, self.cannot(tag, "the rule of the estimate from SIZE is not known") if size
                              else UNKNOWN))
        lines += [item(tag, UNKNOWN) for tag in (
            "_exptl_absorpt_correction_type", "_exptl_absorpt_correction_T_min", "_exptl_absorpt_correction_T_max",
            "_exptl_absorpt_process_details", "_exptl_absorpt_special_details")]
        return lines

    def crystal_size(self):
        """The three dimensions of SIZE, largest first, or None."""
        after = {id(record) for record in self.ins.after_hklf}
        sizes = [record for record in self.ins.by_keyword("SIZE") if id(record) not in after]
        if not sizes:
            return None
        values = [float(w) for w in sizes[-1].words if insfile.is_number(w)]
        if len(values) != 3:
            return None
        return tuple(sorted(values, reverse=True))

    # ---- the data ------------------------------------------------------------------------------------------------------

    def diffraction(self):
        wavelength = self.ins.wavelength
        radiation = next((text for value, text in RADIATION
                          if wavelength is not None and abs(wavelength - value) < 0.001), UNKNOWN)
        lines = [item("_diffrn_ambient_temperature", self.temperature()),
                 item("_diffrn_radiation_wavelength", "%.3f" % wavelength if abs(wavelength - round(wavelength, 3)) < 5e-7
                      else ("%.5f" % wavelength).rstrip("0")),
                 item("_diffrn_radiation_type", radiation)]
        lines += [item(tag, UNKNOWN) for tag in (
            "_diffrn_source", "_diffrn_measurement_device_type", "_diffrn_measurement_method",
            "_diffrn_detector_area_resol_mean")]
        report = self.report
        # ('?' where SHELXL has it too: R(int) of data that appear to be merged and of HKLF 5, and the limits of merged ones)
        merged = listing_values.appears_merged(report)
        lines.append(item("_diffrn_reflns_number", report.n_read - report.n_rejected))
        lines.append(item("_diffrn_reflns_av_unetI/netI", "%.4f" % report.r_sigma if report.r_sigma is not None
                          else self.cannot("_diffrn_reflns_av_unetI/netI", "the sum of the intensities is zero")))
        if merged or report.r_int is None and report.hklf5:
            r_int = UNKNOWN
        else:
            r_int = "%.4f" % report.r_int if report.r_int is not None else self.cannot(
                "_diffrn_reflns_av_R_equivalents", "there is no R(int)")
        lines.append(item("_diffrn_reflns_av_R_equivalents", r_int))
        for k, tag in enumerate(("h_min", "h_max", "k_min", "k_max", "l_min", "l_max")):
            tag = "_diffrn_reflns_limit_" + tag
            if merged:
                lines.append(item(tag, UNKNOWN))
            else:
                lines.append(item(tag, report.index_range[k] if report.index_range else self.cannot(tag, "not found")))
        statistics = report.statistics
        for tag, two_theta in (("min", report.min_two_theta), ("max", report.max_two_theta)):
            lines.append(item("_diffrn_reflns_theta_" + tag, "%.3f" % (two_theta / 2) if two_theta is not None
                              else self.cannot("_diffrn_reflns_theta_" + tag, "no reflections")))
        full = None
        if statistics is not None and statistics.d_full > 0:
            full = math.degrees(math.asin(min(1.0, wavelength / (2 * statistics.d_full))))
        lines.append(item("_diffrn_reflns_theta_full", "%.3f" % full if full is not None else self.cannot(
            "_diffrn_reflns_theta_full", "the reflection statistics were not made")))
        lines += self.fractions(statistics)
        return lines

    def fractions(self, statistics):
        def fraction(tag, found, possible, k):
            if statistics is None or possible is None:
                return self.cannot(tag, "the reflection statistics were not made")
            return "%.3f" % (found[k] / possible[k] if possible[k] else 0.0)    # SHELXL: 0.000 of nothing (ACTA 1)

        rows = (("_diffrn_measured_fraction_theta_max", "found_laue", "possible_laue", 0, 38),
                ("_diffrn_measured_fraction_theta_full", "found_laue", "possible_laue", 1, 38),
                ("_diffrn_reflns_Laue_measured_fraction_max", "found_laue", "possible_laue", 0, 45),
                ("_diffrn_reflns_Laue_measured_fraction_full", "found_laue", "possible_laue", 1, 45),
                ("_diffrn_reflns_point_group_measured_fraction_max", "found_point", "possible_point", 0, 51),
                ("_diffrn_reflns_point_group_measured_fraction_full", "found_point", "possible_point", 1, 51))
        return [item(tag, fraction(tag, getattr(statistics, found, None), getattr(statistics, possible, None), k), column)
                for tag, found, possible, k, column in rows]

    def reflections(self):
        statistics = self.report.statistics
        lines = [item("_reflns_number_total", self.final.n_all), item("_reflns_number_gt", self.final.n_gt),
                 item("_reflns_threshold_expression", "'I > 2\\s(I)'")]
        friedel = ("0.000", INAPPLICABLE, INAPPLICABLE)
        if not self.xs.space_group().is_centric():
            if statistics is None or statistics.friedel_found is None:
                friedel = tuple(self.cannot(tag, "the reflection statistics were not made") for tag in (
                    "_reflns_Friedel_coverage", "_reflns_Friedel_fraction_max", "_reflns_Friedel_fraction_full"))
            else:
                found, possible = statistics.friedel_found, statistics.friedel_possible
                ratios = (found[0] / statistics.found_laue[0] if statistics.found_laue[0] else 0.0,
                          found[0] / possible[0] if possible[0] else None,
                          found[1] / possible[1] if possible[1] else None)
                friedel = tuple("%.3f" % r if r is not None else INAPPLICABLE for r in ratios)
        lines += [item("_reflns_Friedel_coverage", friedel[0]), item("_reflns_Friedel_fraction_max", friedel[1]),
                  item("_reflns_Friedel_fraction_full", friedel[2]), " "]
        lines += self.reflection_details()
        return lines

    def reflection_details(self):
        lines = ["_reflns_special_details", ";"]
        paragraphs = []
        if self.report.hklf5:
            paragraphs.append([" The reflections were not merged: each measurement of the file (HKLF 5) was used."])
        else:
            friedel = ", the two of a Friedel pair too," if self.ins.merg >= 3 else ""
            paragraphs.append([" takanawa averaged equivalent reflections in the crystal class%s before it used them" % friedel,
                               " for the statistics and for the refinement."])
        if self.refinement.abin is not None:
            paragraphs.append([" The calculated structure factors have added to them the values of the .fab file."])
        paragraphs.append([" _reflns_Friedel_fraction: the Friedel pairs measured, as a share of those that",
                           " could be measured; centric reflections and absences are not among them."])
        component = self.counted_component()
        if component is not None:
            paragraphs.append([" Completeness counts the single reflections and the composite ones that have",
                               " a reflection of twin component %d." % component])
        for k, paragraph in enumerate(paragraphs):
            if k:
                lines.append(" ")
            lines += paragraph
        lines += [";", " "]
        return lines

    def computing(self):
        return [item("_computing_data_collection", UNKNOWN), item("_computing_cell_refinement", UNKNOWN),
                item("_computing_data_reduction", UNKNOWN), item("_computing_structure_solution", UNKNOWN),
                item("_computing_structure_refinement", "'%s'" % PROGRAM, 32),
                item("_computing_molecular_graphics", UNKNOWN), item("_computing_publication_material", UNKNOWN)]

    # ---- the refinement ------------------------------------------------------------------------------------------------

    def refine(self):
        refinement, s = self.refinement, self.final
        lines = self.special_details()
        matrix = "full" if refinement.bloc is None else "fullcycle"     # as SHELXL names a refinement with BLOC
        lines += [item("_refine_ls_structure_factor_coef", "Fsqd"), item("_refine_ls_matrix_type", matrix),
                  item("_refine_ls_weighting_scheme", "calc"), "_refine_ls_weighting_details",
                  "'%s'" % weighting_formula(self.model.weighting),
                  item("_atom_sites_solution_primary", UNKNOWN), item("_atom_sites_solution_secondary", UNKNOWN)]
        solution, treatment = self.hydrogen_items()
        lines += [item("_atom_sites_solution_hydrogens", solution), item("_refine_ls_hydrogen_treatment", treatment)]
        lines += self.extinction_items()
        lines += self.absolute_structure_items()
        cycle = self.result.cycles[-1] if self.result.cycles else None
        lines += [item("_refine_ls_number_reflns", s.n_all), item("_refine_ls_number_parameters", s.n_parameters),
                  item("_refine_ls_number_restraints", refinement.n_restraints),
                  item("_refine_ls_R_factor_all", "%.4f" % s.r1_all), item("_refine_ls_R_factor_gt", "%.4f" % s.r1_gt),
                  item("_refine_ls_wR_factor_ref", "%.4f" % s.wr2), item("_refine_ls_wR_factor_gt", "%.4f" % s.wr2_gt),
                  item("_refine_ls_goodness_of_fit_ref", "%.3f" % s.goof),
                  item("_refine_ls_restrained_S_all", "%.3f" % refinement.listed_restrained_goof(s)),
                  item("_refine_ls_shift/su_max", "%.3f" % cycle.max_shift_over_su if cycle else self.cannot(
                      "_refine_ls_shift/su_max", "no cycle")),
                  item("_refine_ls_shift/su_mean", "%.3f" % cycle.mean_shift_over_su if cycle else self.cannot(
                      "_refine_ls_shift/su_mean", "no cycle")), " "]
        return lines

    def before_hklf(self, keyword):
        after = {id(record) for record in self.ins.after_hklf}
        return [record for record in self.ins.by_keyword(keyword) if id(record) not in after]

    def twin(self):
        """The twin of the refinement (`Twin`), or None."""
        refinement = self.refinement
        perfect = not self.before_hklf("BASF")
        if refinement.hklf5 is not None:
            # (one domain is no twin: SHELXL calls it a perfect twin of 2 components)
            domains = refinement.hklf5.n_domains
            return Twin(domains, False, perfect) if domains > 1 else None
        if not refinement.twin_components:
            return None
        laws = reflections.twin_laws(self.ins)
        # (with a centre of symmetry there are no two hands: SHELXL writes "inversion twin" there too)
        inverts = (laws is not None and any(np.linalg.det(law) < 0 for law in laws[0])
                   and not self.xs.space_group().is_centric())
        # the components after the first one
        return Twin(len(refinement.twin_components) + 1, inverts, perfect)

    def counted_component(self):
        """The twin component whose reflections `Reflection statistics` count alone (TWST; the first one without it), or
        None where they count all the components, as without a BASF."""
        if self.twin() is None:
            return None
        if self.refinement.hklf5 is not None:
            return listing_values.hklf5_twst(self.refinement.hklf5, self.ins, bool(self.before_hklf("BASF")))[0]
        return reflections.hklf4_twst(self.ins)[0]

    def special_details(self):
        twin = self.twin()
        if twin is None:
            return [item("_refine_special_details", UNKNOWN)]
        text = [" The structure was refined as a twin of %d components%s." % (
            twin.components, ", an inversion twin" if twin.inverts else "")]
        if twin.perfect:
            text.append(" No BASF was given: their fractions were fixed as equal (a perfect twin).")
        return ["_refine_special_details", ";", *text, ";"]

    def hydrogen_items(self):
        """_atom_sites_solution_hydrogens and _refine_ls_hydrogen_treatment from the way each H atom was placed and
        refined (docs/findings/cif-output.md, the hydrogen atoms)."""
        group_of = {i: group for group in self.model.afix_groups for i in group.atoms}
        kinds, places = set(), set()
        for i, atom in enumerate(self.ins.atoms):
            if not insfile._is_hydrogen(atom):
                continue
            group = group_of.get(i)
            u = atom.u[0]
            u_refined = not (u.is_riding_u or u.kind in ("fixed", "zero"))
            if group is not None and not group.placed:
                places.add("geom" if group.kind == "riding_h" else "difmap")
                if group.n == 8:
                    kinds.add("mixed")
                else:
                    kinds.add("refU" if u_refined else "constr")
            else:
                places.add("difmap")
                if all(c.kind == "fixed" for c in atom.site):
                    kinds.add("refU" if u_refined else "constr" if u.is_riding_u else "noref")
                else:
                    kinds.add("refall" if u_refined else "refxyz")
        if not kinds:
            return INAPPLICABLE, "undef"
        solution = places.pop() if len(places) == 1 else "mixed"
        if len(kinds) == 1:
            return solution, kinds.pop()
        return solution, "refxyz" if kinds == {"refall", "refxyz"} else "mixed"

    def extinction_items(self):
        refinement = self.refinement
        if refinement.extinction is None:
            return [item("_refine_ls_extinction_method", "none"), item("_refine_ls_extinction_coef", INAPPLICABLE)]
        row = self.result.cycles[-1].extinction_row if self.result.cycles else None
        su = row[2] if row is not None else None
        return [item("_refine_ls_extinction_method", "'%s'" % PROGRAM),
                item("_refine_ls_extinction_coef", number(refinement.extinction.value, refined(su), 4, 6)),
                "_refine_ls_extinction_expression",
                " 'Fc^*^=kFc[1+0.001xFc^2^\\l^3^/sin(2\\q)]^-1/4^'"]

    def absolute_structure_items(self):
        """The three items of the absolute structure; every structure without a centre of symmetry has them."""
        if self.xs.space_group().is_centric():
            return []
        tag = "_refine_ls_abs_structure_Flack"
        configuration = item("_chemical_absolute_configuration", UNKNOWN)

        def items(text, value):
            return ["_refine_ls_abs_structure_details", ";", *text, ";", item(tag, value), configuration]

        def unknown(why):
            return ["_refine_ls_abs_structure_details", " " + UNKNOWN, item(tag, self.cannot(tag, why)), configuration]

        if not any(scatterer.fdp != 0 for scatterer in self.xs.scatterers()):
            return items([" f'' is zero for every element: the absolute structure cannot be determined."], UNKNOWN)
        # (SHELXL fits a Flack x for a general twin and for HKLF 5 data too, which takanawa does not)
        if self.refinement.hklf5 is not None:
            return unknown("not made for HKLF 5 data")
        twin = self.twin()
        if twin is not None:
            if policy.is_inversion_twin(self.before_hklf("TWIN")[-1].words):
                if twin.perfect:
                    value = self.refinement.twin_components[0].value
                    return items([" The structure was refined as a perfect inversion twin: the fraction of each",
                                  " component was fixed at one half."], number(value, None, 1))
                row = self.result.cycles[-1].basf_row if self.result.cycles else None
                if row is None:
                    return unknown("the su of the fraction of the inversion twin was not made")
                return items([" The structure was refined as an inversion twin: the Flack x is its BASF."],
                             number(row[1], refined(row[2]), 3, 4))
            if twin.inverts:
                return items([" The twinning includes an inversion, so no Flack parameter can be determined."], UNKNOWN)
            return unknown("not made for twinned data")
        absolute = self.result.absolute
        if absolute is None:
            return unknown("no value could be made")
        from . import absolute_structure
        statistics = self.report.statistics
        remarks = absolute_structure.remarks(absolute.classical, absolute.parsons, absolute.pairs,
                                             statistics.friedel_possible[0]
                                             if statistics is not None and statistics.friedel_possible else 0)
        parsons_x, parsons_su, quotients = absolute.parsons
        if parsons_x is None:
            x, su = absolute.classical
            text = [" There are no quotients of Friedel pairs: the Flack x is from the classical fit to all the",
                    " intensities."]
        elif not remarks.classical_preferred:
            x, su = parsons_x, parsons_su
            text = [" The Flack x was found from %d quotients [(I+)-(I-)]/[(I+)+(I-)] by the method of" % quotients,
                    " Parsons, Flack and Wagner (Acta Cryst. B69 (2013) 249-259)."]
        else:
            x, su = absolute.classical
            text = [" The classical fit of the Flack x to all the intensities is given: its su is lower",
                    " than that of Parsons' quotients."]
        su = min(su, MOST_FLACK_SU) if su is not None else None
        return items(text, number(x, refined(su), 3, 4) if x is not None else self.cannot(tag, "no value could be made"))

    # ---- the atoms -----------------------------------------------------------------------------------------------------

    def label(self, index, part=False):
        """The label of an atom; with `part` it carries the mark of its PART (^a), as the table of the hydrogen bonds does."""
        atom = self.ins.atoms[index]
        return listing.display_name(atom.name, atom.element, atom.residue_number or 0, atom.part if part else 0)

    def atoms(self):
        refinement = self.refinement
        values = list(atom_listing.atom_values(refinement, self.su_written))
        flags = AtomFlags(self)
        lines = ["loop_", " _atom_site_label", " _atom_site_type_symbol", " _atom_site_fract_x", " _atom_site_fract_y",
                 " _atom_site_fract_z", " _atom_site_U_iso_or_equiv", " _atom_site_adp_type", " _atom_site_occupancy",
                 " _atom_site_site_symmetry_order  ", " _atom_site_calc_flag", " _atom_site_refinement_flags_posn",
                 " _atom_site_refinement_flags_adp", " _atom_site_refinement_flags_occupancy",
                 " _atom_site_disorder_assembly", " _atom_site_disorder_group"]
        riding = atom_listing.riding_atoms(self.model)
        aniso_lines = []
        operations = self.xs.space_group().order_z()
        for i, (atom, v) in enumerate(zip(self.ins.atoms, values)):
            label = self.label(i)
            symbol = atom.element[:1].upper() + atom.element[1:].lower()
            site = []
            for k in range(3):
                su = None if i in riding or atom.site[k].kind == "fixed" else refined(v.site_su[k])
                site.append(number(v.site[k], su, 6))
            aniso = v.ueq is not None
            u_value = v.ueq if aniso else v.u[0]
            if aniso:
                u_text = number(u_value, refined(v.ueq_su), 3)
            else:
                u = atom.u[0]
                u_text = number(u_value, None if u.is_riding_u or u.kind in ("fixed", "zero") else refined(v.u_su[0]), 3)
            share, share_su, weight = v.occupancy, v.occupancy_su, v.weight
            if i in self.model.placed_hydrogens:
                # a hydrogen atom that was placed is on a general position in the model: SHELXL counts one that lies on a special
                # position (within the 0.2 A of SPEC of its image) as such, with the occupancy of that position
                special = self.xs.site_symmetry(site=v.site)
                if not special.is_point_group_1():
                    at_site = special.multiplicity() / operations
                    share, share_su, weight = share * weight / at_site, share_su * weight / at_site, at_site
            occupancy = (number(share, share_su, 4, 3) if share_su > NO_SU else plain(share, 4))
            order = max(1, int(round(1.0 / weight))) if weight else operations
            assembly, group = flags.disorder(i)
            lines.append(" ".join([label, symbol, *site, u_text, "Uani" if aniso else "Uiso", occupancy, str(order),
                                   flags.calc(i), flags.position(i, v), flags.adp(i, v), flags.occupancy(v), assembly,
                                   group]))
            if aniso:
                aniso_lines.append(" ".join([label, *(number(u, refined(su), 3) for u, su in zip(v.u, v.u_su))]))
        lines.append(" ")
        if aniso_lines:
            lines += ["loop_", " _atom_site_aniso_label", " _atom_site_aniso_U_11", " _atom_site_aniso_U_22",
                      " _atom_site_aniso_U_33", " _atom_site_aniso_U_23", " _atom_site_aniso_U_13",
                      " _atom_site_aniso_U_12", *aniso_lines, " "]
        return lines

    # ---- the geometry --------------------------------------------------------------------------------------------------

    def code(self, ref, tag):
        """The SHELXL code of the symmetry operation of an AtomRef relative to the list of operations of the CIF; `tag` is
        the item it stands under."""
        operation = sgtbx.rt_mx(ref.operation)
        if operation.is_unit_mx():
            return INAPPLICABLE
        rotation = tuple(int(round(x)) for x in operation.r().as_double())
        translation = operation.t().as_double()
        for n, candidate in enumerate(self.operators, 1):
            if tuple(x for row in candidate.rotation for x in row) != rotation:
                continue
            difference = [t - c for t, c in zip(translation, candidate.translation)]
            if all(abs(d - round(d)) < 1e-4 for d in difference):
                klm = [5 + int(round(d)) for d in difference]
                if klm == [5, 5, 5]:
                    return str(n) if n > 1 else INAPPLICABLE
                if any(not 0 <= k <= 9 for k in klm):
                    break
                return "%d_%d%d%d" % (n, *klm)
        return self.cannot(tag, "an operation that the code of SHELXL cannot name")

    def geometry(self):
        measure = gl.Measure(self.graph, bond_listing.Operators(self.ins), self.refinement, self.su_written)
        lines = ["_geom_special_details", ";",
                 " The su come from the full covariance matrix, after the constraints of the refinement.  The su of the",
                 " cell parameters are included one by one; correlations between cell parameters are not included.",
                 " The su of the angles between least-squares planes use an approximate treatment.", ";", " "]
        lines += self.bonds_and_angles(measure)
        lines += self.torsions(measure)
        lines += self.hydrogen_bonds(measure)
        return lines

    def bonds_and_angles(self, measure):
        include_h = self.bond_h()
        bonds, angles = [], []
        seen = []
        uc = self.xs.unit_cell()
        sites = self.graph.sites
        for atom in self.ins.atoms:
            i = atom.index
            if insfile._is_hydrogen(atom):
                continue
            # (only atoms that EXYZ holds on one site stand for each other: without one nothing is searched)
            if self.ins.shared_sites and any(
                    uc.distance(sites[i], point) < 1e-7 and bond_listing.same_shared_group(self.ins, i, j)
                    for j, point in seen):
                continue
            seen.append((i, sites[i]))
            refs = bond_listing.display_neighbours(self.graph, i)
            if include_h:
                refs += tuple(self.hydrogens[i])
            centre = AtomRef(i)
            for ref in refs:
                if ref.index < i and not insfile._is_hydrogen(self.ins.atoms[ref.index]):
                    continue
                value, su = measure.value((centre, ref), "distance")
                su = None if su is None else min(su, 9.999)        # (SHELXL caps it, as in name.lst)
                bonds.append(" ".join([self.label(i), self.label(ref.index), number(value, refined(su), 4),
                                       self.code(ref, "_geom_bond_site_symmetry_2"), "?"]))
            for j in range(1, len(refs)):
                for k in range(j):
                    # name.lst has them all; the CIF of SHELXL has none between two atoms of different PARTs
                    first, third = self.ins.atoms[refs[k].index].part, self.ins.atoms[refs[j].index].part
                    if first and third and abs(first) != abs(third):
                        continue
                    value, su = measure.value((refs[k], centre, refs[j]), "angle")
                    if value < 1e-7 or abs(value - 180) < 1e-7:
                        su = None
                    su = None if su is None else min(su, 9.99)      # (SHELXL caps it, as in name.lst)
                    angles.append(" ".join([self.label(refs[k].index), self.label(i), self.label(refs[j].index),
                                            number(value, refined(su), 1, 3),
                                            self.code(refs[k], "_geom_angle_site_symmetry_1"),
                                            self.code(refs[j], "_geom_angle_site_symmetry_3"), "?"]))
        lines = []
        if bonds:
            lines += ["loop_", " _geom_bond_atom_site_label_1", " _geom_bond_atom_site_label_2",
                      " _geom_bond_distance", " _geom_bond_site_symmetry_2", " _geom_bond_publ_flag", *bonds, " "]
        if angles:
            lines += ["loop_", " _geom_angle_atom_site_label_1", " _geom_angle_atom_site_label_2",
                      " _geom_angle_atom_site_label_3", " _geom_angle", " _geom_angle_site_symmetry_1",
                      " _geom_angle_site_symmetry_3", " _geom_angle_publ_flag", *angles, " "]
        return lines

    def bond_h(self):
        after = {id(record) for record in self.ins.after_hklf}
        return any(record.keyword == "BOND" and id(record) not in after
                   and any(word.upper() == "$H" for word in record.words) for record in self.ins.records)

    def torsions(self, measure):
        if not gl.has_geometry_tables(self.ins):
            return []
        names = gl.Names(self.ins)
        max_bond, explicit, listed = gl.read_conf(self.ins, names, {})
        if not (listed or explicit):
            return []
        rows = (gl.conf_torsions(self.graph, max_bond) if listed else []) + explicit
        lines = []
        for refs in rows:
            value, su = measure.value(refs, "torsion")
            codes = [self.code(r, "_geom_torsion_site_symmetry_%d" % k) for k, r in enumerate(refs, 1)]
            lines.append(" ".join([*(self.label(r.index) for r in refs), number(value, su, 1, 3), *codes, "?"]))
        if not lines:
            return [" "]                # SHELXL: a blank line where CONF finds no torsion angle
        return ["loop_", *(" _geom_torsion_atom_site_label_%d" % k for k in range(1, 5)), " _geom_torsion",
                *(" _geom_torsion_site_symmetry_%d" % k for k in range(1, 5)), " _geom_torsion_publ_flag", *lines, " "]

    def hydrogen_bonds(self, measure):
        if not gl.has_geometry_tables(self.ins):
            return []
        _, named, _ = gl.htab_requests(self.ins)
        if not named:
            return []
        names = gl.Names(self.ins)
        donors = gl.hydrogen_donors(self.graph, {})
        rows = []
        for record in named:
            collected = []
            gl.specified_row(measure, self.graph, self.ins, record, names, {}, donors, collected)
            for r in collected:
                rows.append("%s %s %s  %s %s %s %s %s yes" % (
                    self.label(r["donor"].index, True), self.label(r["hydrogen"].index, True),
                    self.label(r["acceptor"].index, True),
                    number(r["dh"][0], refined(r["dh"][1]), 2), number(r["ha"][0], refined(r["ha"][1]), 2),
                    number(r["da"][0], refined(r["da"][1]), 3), number(r["angle"][0], refined(r["angle"][1]), 1, 3),
                    self.code(r["acceptor"], "_geom_hbond_site_symmetry_A")))
        if not rows:
            return [" "]        # SHELXL writes the header of a loop with no row, which is not a CIF
        return ["loop_", *(" _geom_hbond_%s " % tag for tag in (
            "atom_site_label_D", "atom_site_label_H", "atom_site_label_A", "distance_DH", "distance_HA",
            "distance_DA", "angle_DHA", "site_symmetry_A")), " _geom_hbond_publ_flag", *rows, " "]

    # ---- the end -------------------------------------------------------------------------------------------------------

    def difference(self):
        d = self.result.difference if self.result.difference_error is None else None
        if d is None:
            values = tuple(self.cannot(tag, "no difference map") for tag in (
                "_refine_diff_density_max", "_refine_diff_density_min", "_refine_diff_density_rms"))
        else:
            values = ("%.3f" % d.highest.height, "%.3f" % d.deepest.height, "%.3f" % d.sigma)
        lines = ["%s%*s" % (tag, 33 - len(tag), value) for tag, value in zip(
            ("_refine_diff_density_max", "_refine_diff_density_min", "_refine_diff_density_rms"), values)]
        lines.append("")
        return lines

    def embedded(self):
        lines = embedded_lines("_shelx_res_file", "_shelx_res_checksum", self.res_text) + [""]
        lines += embedded_lines("_shelx_hkl_file", "_shelx_hkl_checksum", self.hkl_text) + [""]
        if self.fab_text is not None:
            lines += embedded_lines("_shelx_fab_file", "_shelx_fab_checksum", self.fab_text) + [""]
        return lines


class AtomFlags:
    """The letters of the refinement flags and the disorder of each atom."""

    def __init__(self, writer):
        model, ins = writer.model, writer.ins
        self.writer, self.ins = writer, ins
        self.distance = set()
        for restraint in model.distance_restraints:
            self.distance.update(r.index for r in restraint.atoms if _identity(r))
        for group in model.sadi_restraints:
            for pair in group.pairs:
                self.distance.update(r.index for r in pair if _identity(r))
        self.u_restrained = set()
        for restraint in tuple(model.similar_adp_restraints) + tuple(model.delu_restraints):
            self.u_restrained.update(r.index for r in restraint.atoms if _identity(r))
        self.riding, self.rigid, self.geometric = set(), set(), set()
        for group in model.afix_groups:
            if group.placed:
                continue
            if group.kind in ("riding_h", "riding", "rotating"):
                self.riding.update(group.atoms)
            if group.kind == "riding_h":
                self.geometric.update(group.atoms)
            if group.kind == "rigid":
                self.rigid.update(group.atoms)
        sites = writer.xs.site_symmetry_table()
        self.special, self.constrained = set(), set()
        for i in range(len(ins.atoms)):
            if sites.is_special_position(i):
                self.special.add(i)
                # SHELXL's T is that of the site where the atom is written: none for an atom that EXYZ moved
                # there from a general position (docs/findings/eadp-special.md)
                written = ins.atoms[i].written_at
                site = sites.get(i) if written is None else writer.xs.site_symmetry(written)
                if site.adp_constraints().n_independent_params() < 6:
                    self.constrained.add(i)
        self.assembly = disorder_assemblies(ins, writer.graph, writer.hydrogens)

    def calc(self, i):
        return "calc" if i in self.geometric else "d"

    def position(self, i, values):
        text = ("D" if i in self.distance else "") + ("R" if i in self.riding else "") + ("G" if i in self.rigid else "")
        if i in self.special and i not in self.riding:
            text += "S"
        return text or INAPPLICABLE

    def adp(self, i, values):
        atom = self.ins.atoms[i]
        u = atom.u[0]
        aniso = values.ueq is not None
        text = "T" if aniso and i in self.constrained else ""
        fixed_u = u.kind in ("fixed", "zero") or (not aniso and (u.is_riding_u or u.kind.startswith("fv")))
        if fixed_u or i in self.u_restrained:
            text += "U"
        return text or INAPPLICABLE

    def occupancy(self, values):
        return "P" if abs(values.sof - 1) > 1e-6 else INAPPLICABLE

    def disorder(self, i):
        atom = self.ins.atoms[i]
        if not atom.part:
            return INAPPLICABLE, INAPPLICABLE
        assembly = self.assembly.get(i, INAPPLICABLE)
        if assembly == UNKNOWN:
            self.writer.cannot("_atom_site_disorder_assembly", "more than 26 assemblies")
        return assembly, str(atom.part)


def _identity(ref):
    return sgtbx.rt_mx(ref.operation).is_unit_mx()


def disorder_assemblies(ins, graph, hydrogens):
    """{atom index: letter} of the atoms of a PART.  They fall into groups: atoms bonded to each other; atoms bonded to one
    atom of PART 0, the H atoms among themselves and the others among themselves; atoms whose occupancy follows one free
    variable (all bonds without a symmetry operation).  The letters go in the order of the first atom of a group (SHELXL
    2025/1, docs/findings/cif-output.md)."""
    count = len(ins.atoms)
    neighbours = [set() for _ in range(count)]
    for i in range(count):
        for ref in tuple(graph.neighbours(i)) + tuple(hydrogens[i]):
            if _identity(ref):
                neighbours[i].add(ref.index)
                neighbours[ref.index].add(i)
    parent = list(range(count))

    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    def join(atoms):
        for j in atoms[1:]:
            parent[find(j)] = find(atoms[0])

    disordered = [i for i, atom in enumerate(ins.atoms) if atom.part]
    for i in disordered:
        for j in neighbours[i]:
            if ins.atoms[j].part:
                join([i, j])
    for k, atom in enumerate(ins.atoms):
        if not atom.part:
            attached = sorted(j for j in neighbours[k] if ins.atoms[j].part)
            for hydrogen in (True, False):
                join([j for j in attached if insfile._is_hydrogen(ins.atoms[j]) == hydrogen])
    by_variable = {}
    for i in disordered:
        sof = ins.atoms[i].sof
        if sof.kind.startswith("fv"):
            by_variable.setdefault(abs(sof.m), []).append(i)
    for atoms in by_variable.values():
        join(atoms)
    letters, assigned = {}, {}
    for i in disordered:
        root = find(i)
        if root not in letters:
            letters[root] = chr(ord("A") + len(letters)) if len(letters) < 26 else UNKNOWN
        assigned[i] = letters[root]
    return assigned


def volume_esd(cell, su, space_group):
    """The su of the cell volume from the su of the cell, with the parameters that symmetry ties taken together."""
    from cctbx import uctbx
    system = space_group.crystal_system()
    rhombohedral = system == "Trigonal" and abs(cell[3] - cell[5]) < 1e-6 and abs(cell[0] - cell[2]) < 1e-6
    if system == "Cubic" or rhombohedral:
        ties = [(0, 1, 2), (3, 4, 5)]
    elif system in ("Tetragonal", "Trigonal", "Hexagonal"):
        ties = [(0, 1)]
    else:
        ties = []
    groups, taken = [], set()
    for tie in ties:
        groups.append(tie)
        taken.update(tie)
    groups += [(k,) for k in range(6) if k not in taken]
    variance = 0.0
    for group in groups:
        sigma = max(su[k] for k in group)
        if not sigma:
            continue
        h = 1e-6 * max(1.0, cell[group[0]])
        volumes = []
        for sign in (1, -1):
            changed = [c + (sign * h if k in group else 0.0) for k, c in enumerate(cell)]
            volumes.append(uctbx.unit_cell(tuple(changed)).volume())
        variance += ((volumes[0] - volumes[1]) / (2 * h) * sigma) ** 2
    return math.sqrt(variance)


def weighting_formula(weighting):
    """The weights of WGHT as SHELXL writes them."""
    a, b, c, d, e, f = (weighting.get(k, default) for k, default in zip("abcdef", (0.1, 0.0, 0.0, 0.0, 0.0, 1 / 3.0)))
    terms = ["\\s^2^(Fo^2^)"]
    if a:
        terms.append("(%.4fP)^2^" % a)
    if b:
        terms.append("%.4fP" % b)
    if d:
        terms.append("%.4f" % d)
    if e:
        terms.append("%.4fsin(\\q)/\\l" % e)
    weight = "w=1/[%s]" % "+".join(terms)
    if abs(f - 1 / 3.0) < 1e-4:
        partition = "(Fo^2^+2Fc^2^)/3"
    else:
        partition = "%.4fFo^2^+%.4fFc^2^" % (f, 1 - f)
    return "%s where P=%s" % (weight, partition)


def cif_operators(symm, latt):
    """The operators of the list of name.cif, in the order of name.fcf's; unlike there (and in the SYMM of the .ins) SHELXL
    does not bring the translations back below 1 where it adds a centring vector."""
    ops = [fcf.Operator(((1, 0, 0), (0, 1, 0), (0, 0, 1)), (0.0, 0.0, 0.0))]
    ops += [fcf.parse_operator(text) for text in symm]
    centring = fcf.CENTRING.get(abs(latt), fcf.CENTRING[1])

    def block(operators):
        return [fcf.Operator(op.rotation, tuple(a + b for a, b in zip(op.translation, c)))
                for c in centring for op in operators]

    return block(ops) + (block([op.negated() for op in ops]) if latt > 0 else [])


# The settings that SHELXL 2025/1 names beside the standard setting of each number (International Tables), by cctbx's symbol;
# every other setting, and a group whose origin is elsewhere, is '?' (all 230 standard settings and the ones below were put
# to SHELXL, docs/findings/cif-output.md)
OTHER_SETTINGS = frozenset((
    "P 1 n 1", "P 1 2/n 1", "P 1 21/n 1", "I 1 2 1", "I 1 m 1", "I 1 a 1", "I 1 2/m 1", "I 1 2/a 1",
    "P 2 21 2", "P 21 2 2", "P 2 21 21", "P 21 2 21", "R 3 :R", "R -3 :R", "R 3 2 :R", "R 3 m :R", "R 3 c :R",
    "R -3 m :R", "R -3 c :R"))
# where SHELXL's Hall symbol of a setting is not cctbx's (both name the same group)
HALL = {"A b m 2": "A 2 -2c", "A b a 2": "A 2 -2ac", "C m c a": "-C 2bc 2", "C m m a": "-C 2b 2",
        "C c c a :2": "-C 2b 2bc", "P 31 1 2": "P 31 2c (0 0 1)", "P 32 1 2": "P 32 2c (0 0 -1)",
        "P 61 2 2": "P 61 2 (0 0 -1)", "P 62 2 2": "P 62 2c (0 0 1)", "P 64 2 2": "P 64 2c (0 0 -1)",
        "F -4 3 c": "F -4c 2 3", "F m -3 c": "-F 4c 2 3", "F d -3 c :2": "-F 4cvw 2vw 3"}
_STANDARD = {}


def _standard_symbol(number_):
    if number_ not in _STANDARD:
        _STANDARD[number_] = sgtbx.space_group_info(number=number_).type().lookup_symbol()
    return _STANDARD[number_]


def space_group_items(group):
    """(crystal system, number, H-M symbol, Hall symbol) of a space group, or None where SHELXL writes '?'."""
    try:
        info = group.type()
        symbol = info.lookup_symbol()
    except RuntimeError:
        return None
    if "(" in symbol or symbol != _standard_symbol(info.number()) and symbol not in OTHER_SETTINGS:
        return None
    system = info.group().crystal_system().lower()
    # SHELXL writes the short symbol of a monoclinic group with the unique axis b, and no origin choice
    words = symbol.split()
    hermann = symbol
    if system == "monoclinic":
        hermann = " ".join(w for w in words if w != "1")
    elif hermann.endswith(" :2"):
        hermann = hermann[:-3]
    hall = HALL.get(symbol) or sgtbx.space_group_symbols(symbol).hall().strip()
    return system, str(info.number()), hermann, hall


def write(result, tables, name, res_text, hkl_text, fab_text=None):
    return Writer(result, tables, name, res_text, hkl_text, fab_text).document()
