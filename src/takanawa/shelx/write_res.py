"""Write a .res file: the input instructions with refined values put back.

Every record of the input is copied unchanged except
- when the name of the .res is given, as SHELXL does (spec §9.1, D-27,
  D-12, D-33): two lines under TITL, the name of the .res and who created it;
  every comment line that starts with a blank and has something on it is
  dropped (the lines a SHELXL .res has under TITL among them); the blank lines
  and AFIX 0 follow SHELXL: omit one that ends no group, normalise a closing
  one, and close a nonempty group at HKLF (docs/findings/small-res.md).
  Continuation lines belong to their instruction or atom and are kept
- atoms: refined values replace free parameters; parameters that were fixed
  (10 + p), tied to a free variable (21, -21, ...) or riding (U = -T) keep
  their code, since their value follows from it
- FVAR: the new scale factor and free variables, written once: at the first FVAR,
  or before the first RESI, PART or AFIX before the first atom, or before the
  first atom, whichever comes first (7 per line as SHELXL writes them;
  docs/findings/res-layout.md §4)
- WGHT: the weights of the run, written once, just before FVAR, as SHELXL
  moves it there (docs/findings/wght-suggestion.md)
- after HKLF: REM lines with the statistics, END and the WGHT to use next
Q lines before HKLF are atoms; peaks after HKLF are dropped with the old tail.
The number formats are SHELXL's.
"""

from __future__ import annotations

import datetime

import numpy as np
from cctbx import adptbx

from .. import __version__
from . import lexer
from .insfile import _WGHT_DEFAULTS

_MONTHS = ("Jan", "Feb", "Mar", "Apr", "May", "Jun",
           "Jul", "Aug", "Sep", "Oct", "Nov", "Dec")
# shelxl leaves f out within about 1e-4 of 1/3 (0.3333, 0.3334 left out;
# 0.3332, 0.3335 written) and b..e only if 0 (b = 0.00005 is written)
WGHT_F_TOLERANCE = 1e-4


def _atom_lines(atom, scatterer, unit_cell):
    def coded_or(coded, value):
        return value if coded.kind == "free" else coded.written

    site = [coded_or(c, x) for c, x in zip(atom.site, scatterer.site)]
    weight = scatterer.weight_without_occupancy()
    if atom.sof_from == "default":
        sof = 10 + weight
    else:
        sof = coded_or(atom.sof, scatterer.occupancy * weight)
    head = "%-4s%3d%12.6f%12.6f%12.6f%12.5f" % (      # SHELXL writes the names in capitals
        atom.name.upper(), atom.sfac, site[0], site[1], site[2], sof)
    if atom.is_isotropic:
        u = atom.u[0]
        value = u.written if (u.kind != "free" or u.is_riding_u) \
            else scatterer.u_iso
        return [head + "%11.5f" % value]
    u11, u22, u33, u12, u13, u23 = adptbx.u_star_as_u_cif(unit_cell, scatterer.u_star)
    # a Uij that is zero by the geometry (ANIS in a monoclinic cell) comes back from the
    # conversion as +-1e-18, which would print as -0.00000
    values = [coded_or(c, v if abs(v) > 1e-12 else 0.0)
              for c, v in zip(atom.u, (u11, u22, u33, u23, u13, u12))]
    return [head + "%11.5f%11.5f =" % tuple(values[:2]),
            "     " + "%11.5f%11.5f%11.5f%11.5f" % tuple(values[2:])]


def _afix_number(record):
    """The mn of an AFIX instruction as insfile reads it (0 without a number)."""
    return int(float(record.words[0])) if record.words else 0


def afix_line(record):
    """The AFIX line as SHELXL writes it: AFIX %3d, then d with 4 decimals if it is not
    0; the sof and U on the line go to the atoms, not to the line
    (docs/findings/hfix.md §3)."""
    mn = _afix_number(record)
    words = record.words
    d = float(words[1].replace("D", "E").replace("d", "e")) if len(words) > 1 else 0.0
    if mn in (59, 69, 109, 119):
        mn = 9
    return "AFIX %3d" % mn + ("  %6.4f" % d if d else "")


def _starts_residue_or_part(record):
    """RESI and PART, and AFIX that opens a group (AFIX 0 is dropped before the first
    atom)."""
    return record.keyword in ("RESI", "PART") or (
        record.keyword == "AFIX" and _afix_number(record) != 0)


def fvar_lines(fvar):
    return ["FVAR    " + "".join("%10.5f" % v for v in fvar[i:i + 7])
            for i in range(0, len(fvar), 7)] or ["FVAR    %10.5f" % 1.0]


def basf_lines(values):
    """Write up to seven fractions per BASF line, as in SHELXL's .res."""
    return ["BASF" + "".join("%10.5f" % v for v in values[i:i + 7])
            for i in range(0, len(values), 7)]


def wght_line(a, b):
    """The suggested WGHT as SHELXL writes it after END."""
    return "WGHT" + "%12.4f%12.4f" % (a, b) + " "


def input_wght_line(wght):
    """The WGHT of the run as SHELXL writes it before FVAR: a always, then the
    others up to the last that differs from its default (b = 0 is left out),
    each %12.6f of the single-precision value.  An f of 0 counts as a trailing
    zero too (SHELXL leaves it out, although it is not the default)."""
    values = list(wght) + list(_WGHT_DEFAULTS[len(wght):])
    n = 1
    for i in range(1, len(_WGHT_DEFAULTS)):
        tolerance = WGHT_F_TOLERANCE if i == 5 else 0.0
        if abs(values[i] - _WGHT_DEFAULTS[i]) > tolerance and not (i == 5 and values[i] == 0):
            n = i + 1
    return "WGHT" + "".join("%12.6f" % np.float32(v) for v in values[:n])


def title_lines(res_name, now=None):
    """The two lines under TITL, in SHELXL's form, naming takanawa."""
    now = now or datetime.datetime.now()
    return ["    %s" % res_name,
            "    created by takanawa %s at %02d:%02d:%02d on %02d-%s-%04d"
            % (__version__, now.hour, now.minute, now.second,
               now.day, _MONTHS[now.month - 1], now.year)]


def tail_lines(title, stats=None, n_restraints=None, restrained_goof=None,
               wght=None, program=None, peaks=None, htab=None):
    """What follows HKLF, in the order and form of SHELXL's .res: four empty
    lines, the title and the statistics as REM lines, an empty line, END, a
    line of blanks and the next WGHT (a, b).  Anything that SHELXL puts after
    the WGHT (the HTAB lines for later runs: `htab`, from geometry_listing.res_htab_lines(), which begin
    with an empty line; then the Q peaks: `peaks`, the lines of peak_lines()) goes below the
    last of these lines, after an empty one.  `program` adds a "REM written
    by" line, which SHELXL does not write."""
    lines = ["", "", "", "", "REM  %s" % title]
    if program is not None:
        lines.append("REM written by %s" % program)
    if stats is not None:
        goof = "REM wR2 = %.4f, GooF = S = %.3f" % (stats.wr2, stats.goof)
        if restrained_goof is not None:
            goof += ", Restrained GooF = %.3f" % restrained_goof
        lines += [goof + " for all data"]
        if getattr(stats, "free", None) is not None:
            # R_free: the line is in front of R1 (rfree.r1_free_line)
            from .. import rfree
            lines.append("REM " + rfree.r1_free_line(stats.free))
        lines += ["REM R1 = %.4f for %d Fo > 4sig(Fo) and %.4f for all %d data"
                  % (stats.r1_gt, stats.n_gt, stats.r1_all, stats.n_all),
                  "REM %d parameters refined using %d restraints"
                  % (stats.n_parameters, n_restraints or 0)]
    lines += ["", "END  "]
    if wght is not None:
        lines += [" " * 5, wght_line(*wght)]
    if htab:
        lines += list(htab)
    if peaks:
        lines += [""] + list(peaks)
    return lines


# the summary line and the Q peaks that follow the WGHT of a .res with a difference
# map (docs/findings/qpeaks.md)
Q_SFAC = 1          # shelxl gives a peak the first SFAC entry
Q_U = 0.05          # and a U of 0.05


def _f73(value):
    """Fortran's F7.3: the value in 7 columns, 7 stars when it does not fit."""
    text = "%7.3f" % value
    return text if len(text) == 7 else "*" * 7


def rem_peak_line(highest, deepest, sigma):
    """The line REM Highest difference peak ..., deepest hole ..., 1-sigma level ...;
    `highest` and `deepest` None (a grid without a node that has a neighbour on every
    side) are stars, as the 1-sigma level 0.000 that goes with them."""
    if highest is None or deepest is None:
        return "REM Highest difference peak%s,  deepest hole%s,  1-sigma level%s" % (
            "*" * 7, "*" * 7, _f73(0.0))
    return "REM Highest difference peak%s,  deepest hole%s,  1-sigma level%s" % (
        _f73(highest), _f73(deepest), _f73(sigma))


def q_peak_line(number, frac, occupancy, height):
    """A Q peak as shelxl writes it: Q<number>, the first SFAC entry, the position, the
    occupancy as a fixed 10 + p, U 0.05 and the height in e/A^3."""
    return "%-4s%3d%9.4f%8.4f%8.4f%10.5f%6.2f%8.2f" % (
        "Q%d" % number, Q_SFAC, frac[0], frac[1], frac[2], 10.0 + occupancy, Q_U, height)


def peak_lines(result):
    """The lines that follow the WGHT after a difference map: the REM line and one line
    per Q peak.  `result` is a fourier.FourierResult, or None for a map without an
    interior node (stars, no peaks)."""
    if result is None:
        return [rem_peak_line(None, None, 0.0)]
    return [rem_peak_line(result.highest.height, result.deepest.height, result.sigma)] + [
        q_peak_line(k, p.frac, p.occupancy, p.height) for k, p in enumerate(result.peaks, 1)]


def write(ins, xray_structure, fvar, tail=None, res_name=None, now=None, extinction=None,
          basf=None, swat=None):
    """Text of the new .res.  `ins`: the InsFile read from the input,
    `xray_structure`: the refined structure (same atoms, same order),
    `fvar`: the new FVAR values, `tail`: lines to put after HKLF,
    `res_name`: the file name of the .res for the lines under TITL (not
    rewritten if None), `now`: the time for them (default: the clock)."""
    scatterers = xray_structure.scatterers()
    if scatterers.size() != len(ins.atoms):
        raise ValueError("structure has %d atoms, file has %d"
                         % (scatterers.size(), len(ins.atoms)))
    unit_cell = xray_structure.unit_cell()
    atom_of_record = {id(atom.record): atom for atom in ins.atoms}
    out = []
    fvar_written = False
    title_done = res_name is None     # only the first TITL gets the lines
    # SHELXL's blank lines and AFIX 0, as docs/findings/res-layout.md has them:
    # blank_written is True once a run of blank lines has been written since the
    # last instruction (WGHT and FVAR, which SHELXL moves to the first atom, do not
    # count); afix_on is True while the last AFIX is not AFIX 0
    blank_written = False
    afix_on = False
    # An empty nonzero AFIX (including n=5) leaves the previous nonempty
    # group waiting for its closing line.  AFIX 0 or n=0 ends that group.
    afix_has_atoms = False

    def put_fvar():
        out.append(input_wght_line(ins.wght))
        if extinction is not None:
            out.append("EXTI%12.6f" % extinction)
        if swat is not None:
            out.append("SWAT%12.6f%10.4f" % swat)
        if basf is not None:
            values = [basf] if np.isscalar(basf) else basf
            out.extend(basf_lines(values))
        out.extend(fvar_lines(fvar))

    for record in ins.records:
        if not fvar_written and record.kind == lexer.INSTRUCTION \
                and _starts_residue_or_part(record):
            # SHELXL writes WGHT and FVAR before the first RESI, PART or AFIX that comes
            # before the first atom (docs/findings/res-layout.md §4)
            put_fvar()
            fvar_written = True
        if res_name is not None and record.kind == lexer.COMMENT:
            line = record.lines[0]
            if not line.strip(lexer.SPACES):
                # a line of blanks or an empty line: a run of them is one empty line
                if not blank_written:
                    out.append("")
                    blank_written = True
                continue
            if line[:1] in lexer.SPACES:
                continue                # an indented comment: dropped, ends no run
            blank_written = False       # a REM line ends the run, as an instruction does
        elif res_name is not None and record.kind == lexer.INSTRUCTION:
            if record.keyword == "AFIX":
                mn = _afix_number(record)
                if mn == 0 and not afix_on:
                    blank_written = False   # an AFIX 0 that ends no group is dropped
                    continue
                if mn != 0 and mn % 10 == 0:
                    # SHELXL leaves out the AFIX line of a group with n = 0 (and so the
                    # AFIX 0 that ends it): its atoms are plain atoms afterwards
                    # (docs/findings/hfix.md §3). Close the previous output group
                    # before these ordinary atoms so it cannot capture them on reread.
                    if afix_on and afix_has_atoms:
                        out.append("AFIX   0")
                    afix_on = False
                    afix_has_atoms = False
                    blank_written = False
                    continue
                afix_on = mn != 0
                if mn % 10 == 0:
                    afix_has_atoms = False
                if mn == 0:
                    out.append("AFIX   0")
                    blank_written = False
                    continue
            if record.keyword not in ("WGHT", "FVAR"):
                blank_written = False
        if record.kind in (lexer.ATOM, lexer.Q_PEAK) and id(record) not in atom_of_record:
            out.extend(record.lines)    # a FRAG ... FEND fragment, not an atom
        elif record.kind in (lexer.ATOM, lexer.Q_PEAK):
            atom = atom_of_record[id(record)]
            # n=0 only idealises geometry; SHELXL writes no AFIX group for it.
            if afix_on and atom.afix % 10 != 0:
                afix_has_atoms = True
            if not fvar_written:
                put_fvar()
                fvar_written = True
            out.extend(_atom_lines(atom, scatterers[atom.index], unit_cell))
        elif record.kind == lexer.INSTRUCTION and record.keyword == "FVAR":
            # not written here: SHELXL writes WGHT and FVAR just before the first RESI, PART
            # or AFIX group, or the first atom, whatever stands between the input's FVAR and
            # that place (REM, SIZE, DFIX, EADP; docs/findings/eadp-exyz.md)
            continue
        elif record.kind == lexer.INSTRUCTION and record.keyword == "WGHT":
            continue
        elif record.kind == lexer.INSTRUCTION and record.keyword == "EXTI" and extinction is not None:
            continue
        elif record.kind == lexer.INSTRUCTION and record.keyword == "BASF" and basf is not None:
            continue
        elif record.kind == lexer.INSTRUCTION and record.keyword == "SWAT" and swat is not None:
            continue
        elif record.kind == lexer.INSTRUCTION and record.keyword in ("HFIX", "ANIS"):
            continue            # done: SHELXL writes the atoms they made, not the instructions
        elif record.kind == lexer.INSTRUCTION and record.keyword == "AFIX" \
                and res_name is not None:
            out.append(afix_line(record))
        elif record.kind == lexer.INSTRUCTION and record.keyword == "TITL" \
                and not title_done:
            out.extend(record.lines)
            out.extend(title_lines(res_name, now))
            title_done = True
        elif record.kind == lexer.INSTRUCTION and record.keyword == "HKLF":
            if res_name is not None and afix_on and afix_has_atoms:
                out.append("AFIX   0")
            out.extend(record.lines)
            break
        else:
            out.extend(record.lines)
    out.extend(tail if tail is not None else ["", "END"])
    return "\n".join(out) + "\n"
