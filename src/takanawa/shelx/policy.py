"""What takanawa does with each instruction it reads (spec §5).

- an instruction that would change the result but is not supported yet stops
  the run, so that takanawa never quietly differs from SHELXL;
- an instruction that only asks for output not produced yet is warned about
  and kept in the .res;
- ACTA is read as SHELXL reads it and does not stop the run: takanawa writes no CIF, says so in a warning and leaves
  the CIF to shelxl (the instructions that ACTA implies, and what it cannot go with, are acta_conflict and the
  places that read `ins.acta`);
- SIZE, which only matters for a CIF, is accepted silently.

Nothing here depends on cctbx.
"""

from __future__ import annotations

from dataclasses import dataclass, field
import math
import re

import numpy as np

from .. import swat as swat_module
from . import hfix, insfile, lexer
from .insfile import _WGHT_DEFAULTS
from .write_res import WGHT_F_TOLERANCE

# not supported yet and changing the result: keyword -> stage of spec §1.2
NOT_YET = {
    "BUMP": 2,
    "SPEC": 3, "MOVE": 3,
}
OUT_OF_SCOPE = {"BLOC", "NEUT", "NCSY", "ANSC", "ANSR", "WIGL", "PRIG", "STIR",
                "LAUE", "BEDE", "LONE"}
# output only, not produced; TIME, HOPE and MOLE are obsolete.  FMAP, PLAN and GRID
# are read for the highest peak, the deepest hole and the Q peaks (_check_fourier); CONF, HTAB, MPLA
# and RTAB write their tables of the geometry (geometry_listing.py, step L-6d)
WARN = {"WPDB", "TIME", "HOPE", "MOLE"}

# AFIX m of groups whose shape SHELXL fits (n = 6, 9); takanawa keeps the
# coordinates as they are (spec §6.4, stage 3)
FITTED_SHAPES = {5, 6, 7, 10, 11}

# AFIX m of the CH3 groups (three hydrogen atoms) whose hydrogen atoms with coordinates SHELXL
# moves to the ideal positions when n = 0, 1 or 2: AFIX 30 to 32 as well as 130 to 132
# (findings R04, D58); takanawa keeps the given positions, so these are refused
IDEALISED_M = frozenset({3, 13})
# radiations for which SHELXL has f', f'' tables: it warns when there is no
# DISP and the wavelength is more than about 0.01 A from all of them
# (docs/findings/dispersion.md)
STANDARD_WAVELENGTHS = {"Cu": 1.54184, "Mo": 0.71073, "Ag": 0.56086,
                        "Ga": 1.3414, "In": 0.5136}
DISP_WARNING = "Warning: DISP instructions may be required for this wavelength"



@dataclass
class Verdict:
    errors: list[str] = field(default_factory=list)
    warnings: list[str] = field(default_factory=list)


class Refused(Exception):
    """The input asks for something takanawa does not do (yet)."""

    def __init__(self, errors):
        super().__init__("; ".join(errors))
        self.errors = errors


def _at(record):
    return "line %d" % record.first_line


# the one line that says what ACTA does here (takanawa writes no CIF), at the first ACTA before HKLF
ACTA_WARNING = "Warning: ACTA is read but takanawa writes no CIF: make the CIF with shelxl (%s)"


def acta_conflict(ins):
    """The text of the error SHELXL gives when the ACTA before HKLF does not go with the rest of the instructions, or None.
    It gives it after it has read every instruction and before it reads the reflections (docs/findings/acta.md): CGLS,
    L.S. 0 (also no L.S. at all) and an FMAP of another code than 2 are incompatible with ACTA, in this order."""
    from .. import listing_values
    if ins.acta is None:
        return None
    if listing_values.conjugate_gradient(ins):
        return "CGLS incompatible with ACTA"
    if not ins.ls_cycles:
        return "L.S. 0 incompatible with ACTA"
    after = {id(r) for r in ins.after_hklf}
    fmap = [r for r in ins.records if r.kind == lexer.INSTRUCTION and r.keyword == "FMAP" and id(r) not in after]
    if fmap:
        numbers = [float(w) for w in fmap[-1].words if insfile.is_number(w)]
        code = int(abs(numbers[0])) if numbers else 2
        if code != 2:
            return "FMAP %2d incompatible with ACTA" % code
    return None


def check(ins):
    """Errors and warnings for a resolved .ins (insfile.InsFile)."""
    v = Verdict()
    seen_warn = set()
    after_hklf = {id(r) for r in ins.after_hklf}
    fragment = _fragment_body(ins, after_hklf)
    # CGLS solves when the last of the L.S. and CGLS before HKLF is a CGLS (listing_values.conjugate_gradient); its
    # warnings name the first CGLS before HKLF
    from .. import listing_values
    cgls_solves = listing_values.conjugate_gradient(ins)
    first_cgls = next((r for r in ins.records if r.keyword == "CGLS" and id(r) not in after_hklf), None)
    stop = next((r for r in ins.records if id(r) in fragment
                 and r.kind == lexer.INSTRUCTION), None)
    if stop is not None:
        # SHELXL stops at any instruction inside a FRAG ... FEND ("NOT ALLOWED IN FRAG...FEND
        # SECTION", probe_frag_lines.py); the atoms there are not read, and the checks skip them
        v.errors.append("takanawa does not read instructions inside a FRAG ... FEND block; "
                        "shelxl stops there (%s: %s)" % (_at(stop), stop.keyword))
    conflict = acta_conflict(ins)
    if conflict is not None and stop is None:
        # shelxl stops here, with this message alone
        v.errors.append(conflict)
        return v
    for r in ins.records:
        if id(r) in after_hklf:
            continue
        if r.kind == lexer.INCLUDE:
            # refused inside a FRAG block too, as outside it (unchecked how shelxl reads it there)
            v.errors.append("takanawa does not read include files yet (%s: %s)"
                            % (_at(r), r.text.strip()))
            continue
        if id(r) in fragment:
            continue
        if r.kind != lexer.INSTRUCTION:
            continue
        kw = r.keyword
        if kw in ("L.S.", "CGLS"):
            _check_cycles(r, v)
        if kw == "DEFS" and len(r.words) >= 5 and _number(r.words[4]) != 1:
            v.errors.append("DEFS maxsof other than 1 is not supported yet (%s)" % _at(r))
        if kw == "ACTA":
            if kw not in seen_warn:
                v.warnings.append(ACTA_WARNING % _at(r))
                seen_warn.add(kw)
        elif kw in NOT_YET:
            v.errors.append("takanawa does not support %s yet (%s)" % (kw, _at(r)))
        elif kw in OUT_OF_SCOPE:
            v.errors.append("takanawa does not support %s (%s)" % (kw, _at(r)))
        elif kw == "LIST":
            # LIST 4 and 6 write the .fcf (spec §9.4); the other lists are not supported
            n = r.words[0] if r.words else "0"
            if not (insfile.is_number(n) and float(n) in (4.0, 6.0)):
                v.errors.append("takanawa does not support LIST %s (%s)" % (n, _at(r)))
            elif len(r.words) > 1 and insfile.is_number(r.words[1]):
                # a number after the code is the multiplier of the .fcf, which takanawa does not
                # apply (findings O01)
                v.warnings.append("Warning: takanawa ignores the multiplier of LIST %s (%s)"
                                  % (n, _at(r)))
        elif kw in WARN and kw not in seen_warn:
            v.warnings.append("Warning: takanawa ignores %s (first at %s)" % (kw, _at(r)))
            seen_warn.add(kw)
        elif kw == "CGLS" and cgls_solves and r is first_cgls:
            v.warnings.append("Warning: CGLS is solved by full-matrix least squares (%s): the lines of "
                              "each cycle that SHELXL's conjugate gradients write give 1 iteration, a ratio of "
                              "residuals of 0.00000 and a maximum memory of 0, which are not SHELXL's figures"
                              % _at(r))
        elif kw == "OMIT" and r.words and not all(insfile.is_number(w) for w in r.words):
            v.errors.append("takanawa does not support OMIT of atoms yet (%s)" % _at(r))
        elif kw == "OMIT" and len(r.words) == 3 and not all(float(w).is_integer() for w in r.words):
            # insfile reads h k l as integers by truncation, which shelxl does not do
            # (silent-input-audit-3.md, R32)
            v.errors.append("takanawa does not support OMIT with h k l that are not integers yet (%s)"
                            % _at(r))
    # the MORE in effect is the last one before HKLF; without a number it is taken as MORE 0
    # (listing_values.more_level), which leaves sections out of name.lst: not verified
    mores = [r for r in ins.by_keyword("MORE") if id(r) not in after_hklf]
    more = listing_values.more_level(ins)
    if mores and mores[-1].words and more == more:      # a MORE that is no number is not named here
        # the sections that MORE changes, named for each value they were not compared at (step L-6r): the parameter
        # table and the correlation matrix (with the H table, the first Summary and the cell) for the integers -2 to 3
        # and 2.5, the restraint tables for RESTRAINT_TABLE_CHECKED, the rejected reflections for
        # MORE_OBSERVED_REFLECTION_LISTINGS, and the sections of MORE 0 for a level 0 that is no integer
        from .. import cycle_tables
        named = []
        if not cycle_tables.more_verified(more):
            named.append("the table of the parameters and the correlation matrix, the idealized hydrogen atoms, the "
                         "first Summary of restraints and the contents of the cell")
        if more not in listing_values.RESTRAINT_TABLE_CHECKED:
            named.append("the restraint tables")
        if more not in listing_values.MORE_OBSERVED_REFLECTION_LISTINGS:
            named.append("the lists of the rejected reflections")
        if listing_values.level_of(more) == 0 and more != 0:
            named.append("the sections of MORE 0 (the echo of the .ins, the cycle headings, the connectivity table, the "
                         "default X-H distances, the principal mean square displacements and the Most Disagreeable table)")
        if named:
            v.warnings.append("Warning: MORE %g changes %s, which SHELXL's sections were not compared at for this value "
                              "(compared: the parameter table and the correlation matrix at the integers -2 to 3 and "
                              "2.5, the restraint tables at -2, -1, 0, 1, 1.5, 2, 2.5, 3, 3.5, 4 and 5, the rejected "
                              "reflections at the integers -2 to 4) (first at %s)"
                              % (more, "; ".join(named), _at(mores[0])))
    if cgls_solves and first_cgls is not None:
        level = listing_values.level_of(listing_values.more_level(ins))
        if level != 1:
            # the conjugate gradient lines of the 35 listings of SHELXL with CGLS that were seen are all MORE 1
            v.warnings.append("Warning: CGLS with MORE %g: the lines of the conjugate gradients of SHELXL's cycles "
                              "were seen with MORE 1 only, and are written as for MORE 1 (%s)"
                              % (listing_values.more_level(ins), _at(first_cgls)))
    if mores and not mores[-1].words:
        v.warnings.append("Warning: MORE without a number is taken as MORE 0 (not verified) (%s)"
                          % _at(mores[-1]))
    v.errors.extend(ins.unsupported)
    v.warnings.extend(ins.warnings)
    # Guard restraint types whose handling after DEFS has not been verified.
    from . import restraints
    for instruction in restraints.read_instructions(ins):
        if instruction.keyword == 'XNPD':
            if instruction.suffix:
                v.errors.append('XNPD with a residue suffix is not supported yet (%s)' % _at(instruction.record))
            if instruction.tokens:
                v.errors.append('ATOM NAMES NOT ALLOWED (%s)' % _at(instruction.record))
            if len(instruction.numbers) > 1:
                v.errors.append('WRONG NUMBER OF NUMERICAL PARAMETERS (%s)' % _at(instruction.record))
        if instruction.keyword not in ('DFIX', 'DANG', 'SADI', 'SAME', 'CHIV', 'FLAT', 'DELU', 'SIMU', 'RIGU', 'ISOR', 'XNPD', 'SUMP') and any(
                r.keyword == 'DEFS' and id(r) not in fragment
                for r in ins.records[:instruction.position]):
            v.errors.append('DEFS with %s is not supported yet (%s)' %
                            (instruction.keyword, _at(instruction.record)))
    _check_extinction(ins, v, after_hklf)
    _check_swat(ins, v, after_hklf)
    _check_abin(ins, v, after_hklf)
    if is_hklf5(ins):
        _check_hklf5(ins, v, after_hklf)
    else:
        _check_twin(ins, v, after_hklf)
    _check_settings(ins, v)
    _check_fourier(ins, v, after_hklf)
    _check_atoms(ins, v)
    _check_shared(ins, v)
    _check_afix_zero(ins, v, after_hklf)
    _check_occupancies(ins, v)
    _check_afix(ins, v)
    if not ins.disp and ins.wavelength is not None and all(
            abs(ins.wavelength - w) > 0.01 for w in STANDARD_WAVELENGTHS.values()):
        v.warnings.append(DISP_WARNING)
    return v


INVERSION_MATRIX = (-1, 0, 0, 0, -1, 0, 0, 0, -1)


def is_inversion_twin(words):
    """Whether the words of a TWIN instruction are the inversion twin with two components: none
    (the default), or the matrix -1 0 0 0 -1 0 0 0 -1 and the number 2 or no number."""
    return (not words or (len(words) in (9, 10) and
            all(insfile.is_number(w) for w in words) and
            tuple(_number(w) for w in words[:9]) == INVERSION_MATRIX and
            (len(words) == 9 or _number(words[9]) == 2)))


def is_verified_general_twin(ins):
    """The adjustment-tested lattice, symmetry, integer law and component counts."""
    twins = [r for r in ins.by_keyword('TWIN') if r not in ins.after_hklf]
    if len(twins) != 1:
        return False
    words = twins[0].words
    if len(words) not in (9, 10) or not all(insfile.is_number(w) for w in words):
        return False
    matrix = tuple(_number(w) for w in words[:9])
    number = _number(words[9]) if len(words) == 10 else 2
    if not ins.cell or len(ins.cell) != 6:
        return False
    a, b, _, alpha, beta, gamma = ins.cell
    if abs(a-b) > 1e-5 * max(abs(a), abs(b)) or abs(alpha-90) > 1e-4 or abs(beta-90) > 1e-4:
        return False
    symm = {s.upper().replace(' ', '') for s in ins.symm}
    if (matrix == (0, 1, 0, 1, 0, 0, 0, 0, -1) and number in (2, -4)
            and abs(gamma-90) < 1e-4 and ins.latt == -1):
        return symm == {'X+1/2,-Y+1/2,-Z', '-X,Y+1/2,-Z+1/2', '-X+1/2,-Y,Z+1/2'}
    return (matrix == (0, -1, 0, 1, -1, 0, 0, 0, 1) and number == 3
            and abs(gamma-60) < 1e-4 and ins.latt == 1 and not symm)


# What a general TWIN (is_verified_general_twin) was not compared with, so that the input is refused with it.  FMAP is one: a written
# FMAP is refused, and the FMAP 2 that an ACTA implies is left out (general_twin_refuses_fmap).  When the general twins take an
# FMAP, take "FMAP" out of this set and both stop at once.
GENERAL_TWIN_UNVERIFIED = frozenset({"DFIX", "DANG", "SADI", "FLAT", "DELU", "SIMU", "RIGU", "ISOR", "AFIX", "HFIX", "EADP",
                                     "FMAP", "PART"})


def general_twin_refuses_fmap(ins):
    """Whether the input has a general twin, with which an FMAP is not verified (the one place of this rule: `_check_twin` refuses
    a written FMAP by it, and an ACTA gives no FMAP 2, so no difference map and no Q peaks, with it: `fourier.settings`,
    `_check_fourier`, docs/findings/acta.md)."""
    return "FMAP" in GENERAL_TWIN_UNVERIFIED and is_verified_general_twin(ins)


def is_hklf5(ins):
    """Whether the .ins reads its reflections as HKLF 5 (batch numbers, nothing merged; step T-1a)."""
    return ins.hklf is not None and ins.hklf_format == 5


# What HKLF 5 data are combined with (D-130: the forms that were compared with shelxl at L.S. 15, docs/findings/
# hklf5-abin-twst.md, `T-1a, second part` and `T-1a, second fix`).  The instructions that are not in the lists are refused in
# takanawa's words, as HKLF 4's TWIN refuses what it was not compared with (`_check_twin`).
#   - the restraints that were compared: with synthetic data (anisotropic atoms for DELU, RIGU, SIMU and ISOR; a target that
#     is a free variable or negative for DFIX and DANG) and with COD structures (DFIX 2023092 2023091, SADI 2023094, SIMU
#     and ISOR 2023091; 2023490 and 2023362 are stopped by takanawa's checks that have nothing to do with HKLF 5)
HKLF5_RESTRAINTS = ("DFIX", "DANG", "SADI", "SIMU", "ISOR", "DELU", "RIGU", "FLAT")
#   - the riding groups of the COD structures (AFIX 13 23 33 43 137 138 147; HFIX writes its groups as these in the .res, but
#     the instruction itself was not compared)
HKLF5_AFIX = ("0", "13", "23", "33", "43", "137", "138", "147")
#   - the instructions about the data, the cycles, the output and the atoms that every compared input has
HKLF5_ACCEPTED = frozenset({
    "TITL", "CELL", "ZERR", "LATT", "SYMM", "SFAC", "UNIT", "DISP", "FVAR", "WGHT", "L.S.", "SHEL", "OMIT", "MERG",
    "BASF", "HKLF", "END", "REM", "TEMP", "SIZE", "LIST", "FMAP", "PLAN", "GRID", "MORE", "BOND", "CONF", "HTAB", "MPLA", "RTAB",
    "TIME", "HOPE", "MOLE", "WPDB", "ACTA", "PART", "AFIX", "ANIS", "TWIN", "EQIV", "DAMP", "EXTI", "TWST", "ABIN",
    *HKLF5_RESTRAINTS})
#   - the starting values of BASF with L.S. cycles (each value in the range, and their sum too)
HKLF5_BASF_RANGE = (-0.2, 1.1)
# (the rest was not compared with HKLF 5; EXTI is accepted from step T-1c, with `_check_extinction`'s rules for it, and ABIN, which is in
# the list, with `_check_abin`'s: an ABIN with HKLF 5 is read as with HKLF 4 and a TWIN stops at the reading, as without ABIN)
HKLF5_NOT_YET = ("SWAT", "SUMP", "EADP", "SAME")


def _check_hklf5(ins, verdict, after_hklf):
    """The rules of HKLF 5 that depend on the instructions alone (D-130, docs/findings/hklf5-abin-twst.md); what
    depends on the data (batch numbers, the number of BASF) is checked when the reflections are read."""
    before = [r for r in ins.records if r.kind == lexer.INSTRUCTION and id(r) not in after_hklf]
    # (a TWIN with HKLF 5 is `** ILLEGAL TWIN/HKLF COMBINATION **` whatever the TWIN is: job.refine_files stops with
    # it after the connectivity table, where SHELXL does)
    for r in before:
        if r.keyword == "CGLS":
            verdict.errors.append("takanawa does not support CGLS with HKLF 5 (%s)" % _at(r))
        elif r.keyword in HKLF5_NOT_YET or (r.keyword not in HKLF5_ACCEPTED and r.keyword not in NOT_YET
                                            and r.keyword not in OUT_OF_SCOPE):
            verdict.errors.append("takanawa does not support %s with HKLF 5 yet (%s)" % (r.keyword, _at(r)))
        elif r.keyword == "AFIX" and (len(r.words) != 1 or r.words[0] not in HKLF5_AFIX):
            verdict.errors.append("takanawa does not support AFIX %s with HKLF 5 yet (%s)" % (" ".join(r.words), _at(r)))
    for r in before:
        if r.keyword in HKLF5_RESTRAINTS and any("$" in w for w in r.words):
            # (EQIV is in the COD inputs for HTAB and CONF only; a restraint over an equivalent atom was not compared)
            verdict.errors.append("takanawa does not support %s with equivalent atoms or elements ($) with HKLF 5 yet (%s)"
                                  % (r.keyword, _at(r)))
        elif (r.keyword == "DFIX" and r.words and insfile.is_number(r.words[0]) and _number(r.words[0]) <= -15):
            # an anti-bump target (negative) that is a free variable: the free variable is refined by the target alone,
            # on the border of the restraint, and shelxl prints its esd as 9.99999 where takanawa stops with `its su is
            # undefined` (the same in HKLF 4); not compared.  A positive free-variable target and a negative number were
            # compared at L.S. 0 and 15 (T-1a, third round)
            verdict.errors.append("takanawa does not support DFIX with a negative target that is a free variable with "
                                  "HKLF 5 yet (%s)" % _at(r))
    for r in before:
        if r.keyword == "BASF" and not r.words:
            # SHELXL stops at a BASF with no value while it reads the instructions (T-1a, second round, section 1)
            verdict.errors.append("WRONG NUMBER OF NUMERICAL PARAMETERS (%s)" % _at(r))
    fractions = [w for r in before if r.keyword == "BASF" for w in r.words]
    if any(not insfile.is_number(w) for w in fractions):
        verdict.errors.append("BASF: the values must be numbers")
    elif (ins.ls_cycles or 0) > 0:
        # the starting values that were compared at L.S. 15 (shelxl and takanawa gave the same BASF and su for -0.2, 0,
        # 0.3, 0.8, 1.0, 1.1, and for two values summing to 1.1); beyond them shelxl's own refinement leaves the range of
        # the data (R1 in the tens, FVAR NaN) from -0.5 and from 1.2, and which starting values it keeps is not known.
        # The sum is held to the same range as each value (the owner's decision, D-132: a sum below -0.2 was not
        # compared).  At L.S. 0 any value was compared (negative Fc^2, T-1a).
        values = [_number(w) for w in fractions]
        for r in before:
            if r.keyword == "BASF":
                for word in r.words:
                    if not HKLF5_BASF_RANGE[0] <= _number(word) <= HKLF5_BASF_RANGE[1]:
                        verdict.errors.append("BASF %s outside %g to %g with HKLF 5 and L.S. cycles: a starting value outside "
                                              "the range is not verified yet (%s)" % ((word,) + HKLF5_BASF_RANGE + (_at(r),)))
        if sum(values) > HKLF5_BASF_RANGE[1] + 1e-9:
            verdict.errors.append("BASF values summing above %g with HKLF 5 and L.S. cycles are not verified yet"
                                  % HKLF5_BASF_RANGE[1])
        if sum(values) < HKLF5_BASF_RANGE[0] - 1e-9:
            verdict.errors.append("BASF values summing below %g with HKLF 5 and L.S. cycles are not verified yet"
                                  % HKLF5_BASF_RANGE[0])
    if any(c.kind in ("fv", "fv_minus_1") for a in ins.atoms for c in [*a.site, *a.u]):
        verdict.errors.append("HKLF 5 with free variables in coordinates or U is not verified yet")
    for a in ins.atoms:
        # some of the U of an anisotropic atom fixed (10.xxx) or zero, or some of the coordinates fixed: the
        # linear-transform path of the least squares, which has not been compared with HKLF 5 (its BASF row of the .lst)
        if (not a.is_isotropic and any(c.kind in ("fixed", "zero") for c in a.u)
                and any(c.kind not in ("fixed", "zero") for c in a.u)):
            verdict.errors.append("HKLF 5 with a partly fixed anisotropic U is not verified yet (%s)" % a.name)
            break
    for a in ins.atoms:
        if (any(c.kind == "free" for c in a.site)
                and any(c.kind in ("fixed", "zero") for c in a.site)):
            verdict.errors.append("HKLF 5 with partly fixed coordinates is not verified yet (%s)" % a.name)
            break


def _check_twin(ins, verdict, after_hklf):
    twins = [r for r in ins.by_keyword("TWIN") if id(r) not in after_hklf]
    fractions = [r for r in ins.by_keyword("BASF") if id(r) not in after_hklf]
    if not twins:
        if fractions:
            verdict.errors.append("BASF without TWIN: batch scales are not supported")
        return
    general = is_verified_general_twin(ins)
    if len(twins) != 1 or (not general and not is_inversion_twin(twins[0].words)):
        verdict.errors.append("TWIN: only the inversion twin and selected general twin forms are verified")
    count = abs(int(_number(twins[0].words[9]))) if general and len(twins[0].words) == 10 else 2
    fraction_words = [w for r in fractions for w in r.words]
    if ((fractions and (len(fraction_words) != count - 1 or not all(insfile.is_number(w) for w in fraction_words)))
            or (not general and len(fractions) > 1)):
        verdict.errors.append("WRONG NUMBER OF BASF COEFFICIENTS FOR TWIN")
    else:
        for r in fractions:
            for word in r.words:
                if not 0 <= _number(word) <= 1:
                    verdict.errors.append("BASF %s outside 0 to 1: a starting value outside the range "
                                          "is not verified yet (step 28b) (%s)" % (word, _at(r)))
        if general and sum(_number(w) for w in fraction_words) > 1:
            verdict.errors.append("TWIN with BASF fractions summing above 1 is not verified yet")
    if general and count == 4 and not fractions:
        verdict.errors.append("TWIN with four fixed fractions is not verified yet")
    if ins.latt > 0 and not general:
        verdict.errors.append("TWIN with centrosymmetric symmetry is not verified yet")
    if not ins.ls_cycles or ins.merg != 2:
        verdict.errors.append("TWIN requires L.S. 1 or more and MERG 2")
    blocked = {"EXTI", "SWAT", "XNPD", "CGLS"}
    has_exti = any(id(r) not in after_hklf for r in ins.by_keyword("EXTI"))
    if general:
        # the inversion twin takes these (sponge-combinations.md, A and C); the general twins were not compared with them
        blocked |= {"EXYZ", "SAME", "CHIV"}
    if has_exti and (general or is_inversion_twin(twins[0].words)):
        blocked.discard("EXTI")
        if general:
            # the inversion twin with EXTI takes what it takes without EXTI (sponge-combinations.md, C); the general twins with
            # EXTI were compared with BASF alone
            blocked |= GENERAL_TWIN_UNVERIFIED | {"DAMP", "SUMP"}
        if not fractions:
            verdict.errors.append("TWIN with EXTI and fixed fractions is not verified yet")
    if general:
        blocked |= GENERAL_TWIN_UNVERIFIED
        if count != 2:
            blocked.add("DAMP")
    for r in ins.records:
        if r.kind == lexer.INSTRUCTION and r.keyword in blocked and id(r) not in after_hklf:
            verdict.errors.append("TWIN with %s is not verified yet (%s)" % (r.keyword, _at(r)))
    for r in ins.by_keyword("FMAP"):
        if id(r) not in after_hklf and (not r.words or not insfile.is_number(r.words[0])
                                         or abs(_number(r.words[0])) != 2):
            verdict.errors.append("TWIN with this FMAP is not verified yet (%s)" % _at(r))
    # the inversion twin, with EXTI or without, takes every AFIX and HFIX that the plain path takes (the checks of _check_afix and of
    # the model builder stay; sponge-combinations.md, A and C); the general twins keep the forms that were compared
    plain_inversion = not general
    if not plain_inversion:
        for r in ins.by_keyword("HFIX"):
            if id(r) not in after_hklf and (len(r.words) != 2 or r.words[0] not in ("13", "23", "33", "43", "93", "137", "147")):
                verdict.errors.append("TWIN with HFIX %s is not verified yet (%s)" %
                                      (" ".join(r.words), _at(r)))
        for r in ins.by_keyword("AFIX"):
            if id(r) not in after_hklf and (len(r.words) != 1 or r.words[0] not in ("0", "13", "23", "33", "43", "93", "137", "147")):
                verdict.errors.append("TWIN with AFIX %s is not verified yet (%s)" %
                                      (" ".join(r.words), _at(r)))
        afix_codes = {r.words[0] for r in ins.by_keyword("AFIX")
                      if id(r) not in after_hklf and r.words}
        hfix_codes = {r.words[0] for r in ins.by_keyword("HFIX")
                      if id(r) not in after_hklf and r.words}
        if "13" in afix_codes and (afix_codes | hfix_codes).intersection({"33", "147"}):
            # each of them was compared alone, not the pair.  A HFIX 13 is in afix_codes through the
            # AFIX 13 record that the reading of the HFIX puts into ins.records (insfile.py); see
            # the note in _check_correction
            verdict.errors.append("TWIN with AFIX 13 and AFIX/HFIX 33/147 is not verified yet")
    if any(c.kind in ("fv", "fv_minus_1") for a in ins.atoms for c in [*a.site, *a.u]):
        verdict.errors.append("TWIN with free variables in coordinates or U is not verified yet")
    if general and any(a.sof.kind in ("fv", "fv_minus_1") for a in ins.atoms):
        # the inversion twin takes a free variable in the occupancy (step 28a); none of the
        # general twins (other matrices, three or more components, a negative n) was compared
        # with one (review of step 28b)
        verdict.errors.append("TWIN with a free variable in an occupancy is not verified yet for "
                              "the general twins")
    for a in ins.atoms:
        # some of the U of an anisotropic atom fixed (10.xxx) or zero: the linear-transform
        # path of the least squares, which has not been compared with TWIN (its BASF row would
        # be missing from the .lst, D-93)
        if (not a.is_isotropic and any(c.kind in ("fixed", "zero") for c in a.u)
                and any(c.kind not in ("fixed", "zero") for c in a.u)):
            verdict.errors.append("TWIN with a partly fixed anisotropic U is not verified yet (%s)"
                                  % a.name)
            break
    for a in ins.atoms:
        # some of the coordinates of an atom fixed (10.xxx) and the others refined: the same
        # linear-transform path of the least squares (step 22c)
        if (any(c.kind == "free" for c in a.site)
                and any(c.kind in ("fixed", "zero") for c in a.site)):
            verdict.errors.append("TWIN with partly fixed coordinates is not verified yet (%s)"
                                  % a.name)
            break
    for r in ins.by_keyword("SUMP"):
        if id(r) in after_hklf:
            continue
        if plain_inversion:
            # the inversion twin without EXTI takes the SUMP of the plain path (free variables: sponge-combinations.md, A).
            # BASF is the number after the free variables: a term with it was compared with the coefficient 1 only, and a
            # number beyond the free variables with no BASF is not a variable (compile_sump stops it)
            first_basf = max(len(ins.fvar), 1) + 1
            numbers = [_number(w) for w in r.words] if all(insfile.is_number(w) for w in r.words) else []
            terms = list(zip(numbers[2::2], numbers[3::2]))
            if (not numbers or len(numbers) % 2 or len(numbers) < 4
                    or any(number >= first_basf and (not fractions or coefficient != 1) for coefficient, number in terms)):
                verdict.errors.append("TWIN with this SUMP is not verified yet (%s)" % _at(r))
            continue
        allowed_sump = (len(r.words) == 4 and all(insfile.is_number(w) for w in r.words)
                        and _number(r.words[2]) == 1 and _number(r.words[3]) == 2)
        if general and count != 2:
            allowed_sump = False
        if general and count == 3 and len(r.words) == 6 and all(insfile.is_number(w) for w in r.words):
            allowed_sump = tuple(_number(w) for w in r.words[2:]) == (1, 2, 1, 3)
        if len(ins.fvar) > 1 or not fractions or not allowed_sump:
            # compared: c, sigma, coefficient 1 and the number 2 (BASF); not the other coefficients
            verdict.errors.append("TWIN with this SUMP is not verified yet (%s)" % _at(r))



# ABIN (step T-3, D-130; docs/findings/hklf5-abin-twst.md): the partial structure factors of name.fab, added to F of every
# reflection before the scale.  Only `ABIN` alone (the coefficient 1 and no damping: `ABIN`, `ABIN 1`, `ABIN 1 1`, `ABIN -1`,
# `ABIN 1 0` are the same for shelxl), HKLF 4 with no TWIN or the inversion twin (docs/findings/sponge-combinations.md, B) or HKLF 5
# (`ABIN and HKLF 5` of the findings: each line of a group takes A + iB of its own index); centrosymmetric or not.
# `ABIN 0` does not use the file.
ABIN_ACCEPTED_AT = ("n1 in -1, 0, 1 and n2 an integer of 1 or below: a coefficient of FVAR n1 (n1 of 2 or more) and a damping of "
                    "FVAR n2 (n2 of 2 or more) are not supported")


def abin_records(ins, after_hklf=None):
    """The ABIN instructions before HKLF."""
    after = after_hklf if after_hklf is not None else {id(r) for r in ins.after_hklf}
    return [r for r in ins.by_keyword("ABIN") if id(r) not in after]


def abin_numbers(record):
    """(n1, n2) of an ABIN instruction as numbers, with None for one that is not written; None where a word is no number."""
    if not all(insfile.is_number(w) for w in record.words):
        return None
    numbers = [_number(w) for w in record.words]
    return (numbers[0] if numbers else None, numbers[1] if len(numbers) > 1 else None)


def abin_used(ins):
    """Whether an ABIN before HKLF makes shelxl read name.fab: the last one, unless its first number is 0 (`ABIN 0`)."""
    records = abin_records(ins)
    if not records:
        return False
    numbers = abin_numbers(records[-1])
    return not (numbers is not None and numbers[0] == 0)


def _check_abin(ins, verdict, after_hklf):
    """The forms of ABIN that were compared with shelxl; the others are refused in takanawa's words."""
    records = abin_records(ins, after_hklf)
    if not records:
        return
    first = records[0]
    if len(records) > 1:
        verdict.errors.append("takanawa does not support more than one ABIN (%s)" % _at(records[1]))
    for r in records:
        numbers = abin_numbers(r)
        if numbers is None or len(r.words) > 2:
            verdict.errors.append("takanawa does not support this ABIN: it takes one or two numbers (%s)" % _at(r))
            continue
        n1, n2 = numbers
        if n1 is not None and n1 not in (-1.0, 0.0, 1.0):
            verdict.errors.append("takanawa does not support ABIN n1 with n1 of 2 or more (FVAR n1 is the coefficient of A and B) "
                                  "or with a number that is not an integer (%s)" % _at(r))
        elif n2 is not None and (n2 != int(n2) or n2 > 1):
            verdict.errors.append("takanawa does not support ABIN n1 n2 with n2 of 2 or more (FVAR n2 is the damping of A and B) "
                                  "or with a number that is not an integer (%s)" % _at(r))
    if abin_used(ins):
        twins = [r for r in ins.by_keyword("TWIN") if id(r) not in after_hklf]
        if any(not is_inversion_twin(r.words) for r in twins) and not is_hklf5(ins):
            # (the inversion twin: A + iB of each line's own index, docs/findings/sponge-combinations.md, B; a TWIN with HKLF 5 data is
            # `** ILLEGAL TWIN/HKLF COMBINATION **` whatever it is: job.refine_files stops with it, before it reads name.fab, as shelxl does)
            verdict.errors.append("takanawa does not support ABIN with a TWIN other than the inversion twin yet (%s)" % _at(first))
        if ins.hklf is not None and ins.hklf_format not in (4, 5):
            verdict.errors.append("takanawa does not support ABIN with HKLF %s (%s)" % (ins.hklf_format, _at(first)))
        for r in ins.records:
            if (r.kind == lexer.INSTRUCTION and r.keyword in ABIN_NOT_YET and id(r) not in after_hklf
                    and not (r.keyword == "BASF" and (twins or is_hklf5(ins)))):
                verdict.errors.append("takanawa does not support ABIN with %s yet (%s)" % (r.keyword, _at(r)))


# the instructions that change F or the way it is turned into Fc^2 that were not compared with ABIN (EXTI was: tests/shelxl/test_abin.py;
# SWAT agreed at L.S. 0, but a refinement of its g and U with the data made for it was not compared; BASF goes with TWIN (the inversion twin)
# and with HKLF 5, which are compared; CGLS is refused with HKLF 5 whatever it goes with)
ABIN_NOT_YET = ("SWAT", "BASF", "CGLS")


def is_osf_one(osf):
    """Whether the osf is 1.0 in single precision, the precision of the FVAR that shelxl reads
    (an assumption about shelxl, not checked: docs/findings/exti.md)."""
    return np.float32(osf) == np.float32(1.0)


def _check_extinction(ins, verdict, after_hklf):
    """Refuse extinction combinations whose behaviour has not been checked."""
    # (an FMAP 2 may carry an axis and nl, as without EXTI: the grid is set automatically then, with the warning of
    # `_check_fourier`; COD 2023478 and 2022814 have `fmap 2 53`, docs/findings/hklf5-abin-twst.md, `T-1c`; HKLF 4 data too,
    # docs/findings/sponge-combinations.md, C)
    # (HKLF 4 data take the restraints, constraints, AFIX and HFIX and free occupancies of the plain path: sponge-combinations.md, C;
    # the forms that HKLF 5 data were compared with are those of `_check_hklf5` and the lists below)
    _check_correction(ins, verdict, after_hklf, "EXTI", 1,
                      ("0", "13", "23", "33", "43", "83", "137", "147", "163"),
                      ("13", "23", "33", "43", "83", "137", "147", "163"), fmap_numbers=True, plain_path=not is_hklf5(ins))


def _check_swat(ins, verdict, after_hklf):
    """Refuse SWAT combinations whose behaviour has not been checked (docs/findings/swat.md)."""
    if (any(id(r) not in after_hklf for r in ins.by_keyword("EXTI"))
            and any(id(r) not in after_hklf for r in ins.by_keyword("SWAT"))):
        verdict.errors.append("EXTI and SWAT may not be used together")
    # the riding groups that the comparisons had (docs/findings/swat.md)
    # (HKLF 4 data take the restraints (SAME too), the pairs of AFIX 13 with 33 and the free variables of the occupancies, as
    # EXTI does: five synthetic inputs and CCDC 2530726, docs/findings/cif-inputs.md, 2.4.  SUMP numbers its terms with the
    # numbers of g and U (swat.md), EXYZ, the AFIX and HFIX of the lists above only, and the pairs of AFIX 13 with 83, 147 and 163 were
    # not compared)
    _check_correction(ins, verdict, after_hklf, "SWAT", 2,
                      ("0", "13", "23", "33", "43", "83", "137", "147", "163"),
                      ("13", "23", "33", "43", "83", "137", "147", "163"),
                      plain_path=not is_hklf5(ins), not_plain=("SUMP", "EXYZ", "codes", "pairs"))
    records = [r for r in ins.by_keyword("SWAT") if id(r) not in after_hklf]
    if len(records) != 1:
        return
    words = records[0].words
    plain = [w for w in words if re.fullmatch(r"[+-]?(\d+\.?\d*|\.\d+)", w)]
    if len(plain) != len(words):
        # shelxl reads 1e-3 as 1, which is not what the number says
        verdict.errors.append("SWAT: the numbers must be plain decimals (no exponent): %s"
                              % " ".join(words))
        return
    g = _number(words[0]) if words else swat_module.DEFAULT_G
    u = _number(words[1]) if len(words) > 1 else swat_module.DEFAULT_U
    if not 0 <= g <= 1:
        # shelxl sets a negative g to 0 and warns of a g above 1 (unusual EXTI or SWAT parameter)
        verdict.errors.append("SWAT: g outside 0 to 1 is not verified (%s)" % _at(records[0]))
    if not u > 0:
        verdict.errors.append("SWAT: U must be positive (%s)" % _at(records[0]))


def _check_correction(ins, verdict, after_hklf, name, n_numbers, afix_codes, hfix_codes, fmap_numbers=False, plain_path=False,
                      not_plain=()):
    """The checks that EXTI and SWAT share: the corrections of the calculated intensity that
    add parameters (the comparisons with shelxl are in docs/findings/exti.md and swat.md).  `plain_path`: the restraints and
    constraints (SAME, SUMP, EXYZ), every AFIX and HFIX that the plain path takes, the pairs of AFIX 13 with 33, 83, 147 and 163, and
    free variables in the occupancies are accepted (EXTI, HKLF 4: docs/findings/sponge-combinations.md, C).  `not_plain`: what of
    that the correction does not take, because its comparisons did not have the form: 'SUMP' and 'EXYZ' (refused), 'codes' (the AFIX
    and HFIX of the lists only) and 'pairs' (AFIX 13 with 83, 147 and 163 refused; with 33 it is taken)."""
    records = [r for r in ins.by_keyword(name) if id(r) not in after_hklf]
    if not records:
        return
    if len(records) != 1 or len(records[0].words) > n_numbers or any(
            not insfile.is_number(word) for word in records[0].words):
        verdict.errors.append("%s: expected one instruction with at most %s"
                              % (name, "one number" if n_numbers == 1 else "%d numbers" % n_numbers))
    if not ins.ls_cycles:
        # L.S. 0 keeps the osf of the input (compared with shelxl, docs/findings/exti.md); an osf
        # of 1.0 in single precision is estimated by shelxl, which is not reproduced (I-25) and
        # differs more with EXTI than without
        osf = ins.fvar[0] if ins.fvar else 1.0
        if not osf > 0 or is_osf_one(osf):
            verdict.errors.append("%s with L.S. 0 and an overall scale factor (first FVAR) of "
                                  "1.0 in single precision or not positive: shelxl estimates "
                                  "it, not verified yet" % name)
    codes = not plain_path or "codes" in not_plain
    blocked = {"XNPD", "CGLS"} if plain_path else {"SUMP", "SAME", "XNPD", "EXYZ", "CGLS"}
    blocked |= {word for word in not_plain if word in ("SUMP", "EXYZ")}
    for r in ins.records:
        if r.kind == lexer.INSTRUCTION and r.keyword in blocked and id(r) not in after_hklf:
            verdict.errors.append("%s with %s is not verified yet (%s)" % (name, r.keyword, _at(r)))
    for r in (ins.by_keyword("HFIX") if codes else []):
        if id(r) not in after_hklf and (len(r.words) != 2 or r.words[0] not in hfix_codes):
            verdict.errors.append("%s with HFIX %s is not verified yet (%s)" %
                                  (name, " ".join(r.words), _at(r)))
    for r in ins.by_keyword("AFIX", "FMAP") if codes else ins.by_keyword("FMAP"):
        if id(r) in after_hklf:
            continue
        allowed = afix_codes if r.keyword == "AFIX" else ("2",)
        if not r.words or r.words[0] not in allowed or (len(r.words) != 1 and not (fmap_numbers and r.keyword == "FMAP")):
            verdict.errors.append("%s with %s %s is not verified yet (%s)" %
                                  (name, r.keyword, " ".join(r.words), _at(r)))
    used_afix = {r.words[0] for r in ins.by_keyword("AFIX")
                 if id(r) not in after_hklf and r.words}
    used_hfix = {r.words[0] for r in ins.by_keyword("HFIX")
                 if id(r) not in after_hklf and r.words}
    # note: a HFIX 13 reaches this test through the AFIX 13 record that the reading of the HFIX
    # puts into ins.records (insfile.py), so "13" is in used_afix for HFIX 13 too; the pair of a
    # HFIX 13 with a 33, 147 or 163 is refused by this line, and a test pins that
    # (test_swat.py::test_hfix_13_is_accepted_and_its_pairs_with_33_147_163_are_refused, for EXTI
    # and SWAT).  If the HFIX stopped leaving an AFIX 13 record, this test would have to look at
    # used_hfix for the 13.  The 83 (OH or SH with a torsion, like 147) is in the set because no
    # input had a 13 and an 83 together (the 83 was compared without the 13 groups of COD
    # 2244034; review of step 27b).
    paired = {"83", "147", "163"} if plain_path else {"33", "83", "147", "163"}
    if ((not plain_path or "pairs" in not_plain) and "13" in used_afix
            and (used_afix | used_hfix).intersection(paired)):
        verdict.errors.append("%s with AFIX 13 and AFIX/HFIX %s is not verified yet"
                              % (name, "/".join(sorted(paired, key=int))))
    if plain_path:
        # (the free variables of the occupancies, and the extra FVAR of PART and SUMP; not the ones of the coordinates and U)
        free = any(c.kind in ("fv", "fv_minus_1") for a in ins.atoms for c in [*a.site, *a.u])
    else:
        free = len(ins.fvar) > 1 or any(c.kind in ("fv", "fv_minus_1") for a in ins.atoms for c in [a.sof, *a.site, *a.u])
    if free:
        verdict.errors.append("%s with free variables is not verified yet" % name)
    for a in ins.atoms:
        # some of the U of an anisotropic atom fixed (10.xxx) or zero: the linear-transform
        # path of the least squares, which has not been compared with EXTI
        if (not a.is_isotropic and any(c.kind in ("fixed", "zero") for c in a.u)
                and any(c.kind not in ("fixed", "zero") for c in a.u)):
            verdict.errors.append("%s with a partly fixed anisotropic U is not verified yet (%s)"
                                  % (name, a.name))
            break
    for a in ins.atoms:
        # some of the coordinates of an atom fixed (10.xxx) and the others refined: the same
        # linear-transform path of the least squares
        if (any(c.kind == "free" for c in a.site)
                and any(c.kind in ("fixed", "zero") for c in a.site)):
            verdict.errors.append("%s with partly fixed coordinates is not verified yet (%s)"
                                  % (name, a.name))
            break


def _fragment_body(ins, after_hklf):
    """ids of the records from a FRAG to its FEND, as insfile reads them; nothing after HKLF."""
    return insfile.fragment_ids(ins.records, skip=after_hklf)


def _number(word):
    return float(word.upper().replace("D", "E"))


def _check_cycles(r, v):
    """L.S. or CGLS with a negative number of cycles (findings R10): shelxl takes the absolute
    value of it, and takanawa would run none."""
    if r.words and insfile.is_number(r.words[0]) and _number(r.words[0]) < 0:
        v.errors.append("takanawa does not support a negative number of cycles for %s yet (%s)"
                        % (r.keyword, _at(r)))


def _check_afix_zero(ins, v, after_hklf):
    """AFIX 0 with a sof or a U (its third or fourth word) is refused: shelxl applies that sof to
    the atoms up to the next AFIX, but takanawa's model does not (AFIX 0 makes no group), so the
    occupancy would differ.  AFIX 0 and AFIX 0 d pass.  Nothing after HKLF is read, and nothing
    from a FRAG to its FEND, as in insfile."""
    fragment = _fragment_body(ins, after_hklf)
    for r in ins.records:
        if id(r) in after_hklf or id(r) in fragment:
            continue
        if r.kind != lexer.INSTRUCTION:
            continue
        if r.keyword == "AFIX" and len(r.words) > 2 and insfile.is_number(r.words[0]) \
                and int(_number(r.words[0])) == 0:
            v.errors.append("takanawa does not apply the sof or U of AFIX 0 yet (%s)" % _at(r))


def _check_occupancies(ins, v):
    """Refuse any negative initial occupancy the model uses, after PART and AFIX overrides (R15).

    SHELXL stops for free, fixed, fv and fv_minus_1 codings, negative FVAR values, overrides and
    H; exactly zero is accepted (probe_interim_guards.py, occupancy_*).  The sof read here is the
    one build gives the scatterer, so the check and the refinement agree.
    """
    for atom in ins.atoms:
        value = atom.sof.value(ins.fvar)
        if value < 0:
            v.errors.append("NEGATIVE OCCUPANCY FOR ATOM %s: the sof %g gives %g, and shelxl "
                            "stops there (%s)" % (insfile.display_name(atom),
                                                  atom.sof.written, value,
                                                  _at(atom.record)))


def _check_fourier(ins, v, after_hklf):
    """FMAP code 2 (a negative code too: it only changes the peak list) gives the
    highest peak and the deepest hole.  Other maps are not calculated (shelxl gives
    the two lines for them as well).  An FMAP axis and layer count are read only with
    a GRID of six numbers, and a GRID needs an FMAP axis; a GRID without FMAP does
    nothing."""
    fragment = _fragment_body(ins, after_hklf)
    fmap = [r for r in ins.records if r.kind == lexer.INSTRUCTION and r.keyword == "FMAP"
            and id(r) not in after_hklf and id(r) not in fragment]
    grids = [r for r in ins.records if r.kind == lexer.INSTRUCTION and r.keyword == "GRID"
             and id(r) not in after_hklf and id(r) not in fragment]
    plan = [r for r in ins.records if r.kind == lexer.INSTRUCTION and r.keyword == "PLAN"
            and id(r) not in after_hklf and id(r) not in fragment]
    for r in fmap:
        # FMAP takes code, axis and nl, all numbers: shelxl refuses another word, and a fourth
        # number (findings O04)
        if any(not insfile.is_number(w) for w in r.words):
            v.errors.append("takanawa does not read an FMAP with a word that is not a number "
                            "(%s)" % _at(r))
        elif len(r.words) > 3:
            v.errors.append("takanawa does not read an FMAP with more than three numbers (%s)"
                            % _at(r))
    if not fmap and ins.acta is None:
        if grids:
            v.warnings.append("Warning: GRID without FMAP is ignored (%s)" % _at(grids[0]))
        return
    if not fmap and general_twin_refuses_fmap(ins):
        # the FMAP 2 that ACTA implies is not verified with a general twin: a written FMAP stops the run (`_check_twin`), this
        # one does not (the owner: ACTA is a warning); only the outputs that need the map are left out
        v.warnings.append("Warning: ACTA implies an FMAP 2, which is not verified with this TWIN: no difference map is "
                          "calculated, so there are no highest peak, deepest hole or Q peaks (%s)" % _at(ins.acta.record))
        return
    # ACTA gives an FMAP 2 where the input has no FMAP (docs/findings/acta.md); then there is no line of its own to name
    fmap_record = fmap[-1] if fmap else ins.acta.record
    numbers = [float(w) for w in fmap[-1].words if insfile.is_number(w)] if fmap else []
    code = int(abs(numbers[0])) if numbers else 2
    if code != 2:
        v.warnings.append("Warning: takanawa calculates only the difference map (FMAP 2); "
                          "FMAP %d gives no highest peak, deepest hole or Q peaks (%s)"
                          % (code, _at(fmap_record)))
        return
    # PLAN npeaks only; the numbers after it make shelxl list some of the peaks: those
    # meeting its distance conditions (the sites of water molecules), by rules not
    # followed here (docs/findings/qpeaks.md)
    extra = [float(w) for w in plan[-1].words[1:] if insfile.is_number(w)] if plan else []
    if extra and extra[0] != 0:
        v.warnings.append("Warning: PLAN d1 and d2 are not followed: takanawa lists the "
                          "Q peaks of PLAN npeaks as if d1 were 0 (%s)" % _at(plan[-1]))
    if plan and plan[-1].words and insfile.is_number(plan[-1].words[0]) \
            and float(plan[-1].words[0]) < 0:
        # a negative npeaks also asks shelxl for the molecule tables and plots (findings O03)
        v.warnings.append("Warning: takanawa does not produce the molecule tables and plots of "
                          "a negative PLAN (%s)" % _at(plan[-1]))
    axis = int(numbers[1]) if len(numbers) > 1 else 0
    grid = [float(w) for w in grids[-1].words if insfile.is_number(w)] if grids else None
    nl = int(numbers[2]) if len(numbers) > 2 else 53
    if grid is not None and (len(grid) != 6 or axis not in (1, 2, 3) or nl == 0
                             or any(x == 0 for x in grid[3:])):
        v.warnings.append("Warning: GRID is used only with FMAP 2 axis nl and six numbers "
                          "(nl and the increments not 0); the grid is set automatically (%s)"
                          % _at(grids[-1]))
    elif grid is None and axis:
        v.warnings.append("Warning: FMAP axis and nl without GRID are not supported; "
                          "the grid is set automatically (%s)" % _at(fmap_record))


def _check_nrf(ins, v):
    """The second number nrf of L.S. and CGLS (docs/findings/rfree.md): nrf = -m of 2 or more leaves every m-th reflection out of
    the refinement (R_free), and a positive nrf makes ANIS act only after nrf cycles.  The forms that were compared with shelxl
    are accepted; the others are errors that name them."""
    nrf = ins.nrf
    if nrf == 0:
        return
    if not float(nrf).is_integer():
        v.errors.append("takanawa does not support a non-integer nrf (%g) of L.S./CGLS yet" % nrf)
        return
    if nrf > 0:
        if not ins.anis_atoms:
            return          # nothing for ANIS to act on: the cycles are the same as with nrf 0
        if nrf == (ins.ls_cycles or 0):
            v.errors.append("takanawa does not support L.S./CGLS nrf equal to the number of cycles with ANIS yet (the atoms "
                            "become anisotropic only for the final calculation)")
        if any(written[0].kind != "free" for _, written in ins.anis_atoms):
            v.errors.append("takanawa does not support L.S./CGLS nrf > 0 with ANIS for an atom whose U is fixed or tied to a free "
                            "variable yet")
        if any(r.keyword in ("DELU", "SIMU", "ISOR", "RIGU", "EADP") and id(r) not in {id(x) for x in ins.after_hklf}
               for r in ins.records if r.kind == lexer.INSTRUCTION):
            v.errors.append("takanawa does not support L.S./CGLS nrf > 0 with ANIS together with DELU, SIMU, ISOR, RIGU or EADP yet")
        return
    if is_hklf5(ins):
        v.errors.append("takanawa does not support L.S./CGLS nrf < 0 (R_free) with HKLF 5 data yet")


def _check_settings(ins, v):
    if any(len(r.words) > 1 and insfile.is_number(r.words[1]) for r in ins.sfac_records):
        v.errors.append("takanawa does not support SFAC with scattering factor "
                        "coefficients yet")
    if is_hklf5(ins):
        # MERG is read and changed to 0 for HKLF 5, as SHELXL does (reflections are never merged)
        if ins.merg not in (0, 1, 2, 3, 4):
            v.errors.append("takanawa does not support MERG %d yet" % ins.merg)
    elif ins.merg not in (2, 3):
        v.errors.append("takanawa does not support MERG %d yet" % ins.merg)
    elif ins.merg == 3:
        # MERG 3 is provisional in spec §5 (Friedel pairs averaged, not compared with shelxl yet);
        # it is warned about as the other unverified items are (silent-input-audit-3.md, D34)
        v.warnings.append("Warning: MERG 3 is not verified against shelxl")
    if ins.omit_s > 0:
        v.errors.append("takanawa does not support OMIT s with s > 0 yet")
    # f within 1e-4 of 1/3 is the default for shelxl too (it leaves it out of
    # the .res); takanawa computes with 1/3, so anything else is refused
    c, d, e, f = ins.wght[2:6]
    if (c, d, e) != (0, 0, 0) or abs(f - _WGHT_DEFAULTS[5]) > WGHT_F_TOLERANCE:
        v.errors.append("takanawa does not support WGHT c, d, e, f other than "
                        "0 0 0 0.3333 yet")
    _check_nrf(ins, v)
    twins = ins.by_keyword("TWIN")
    if ins.nextra != 0 and (is_hklf5(ins) or (twins and not is_inversion_twin(twins[0].words))):
        # nextra was compared with shelxl with an inversion twin, EXTI and SWAT, not with HKLF 5 data or a general twin
        # (docs/findings/lsx-nextra.md)
        v.errors.append("takanawa does not support L.S./CGLS nextra with HKLF 5 data or a twin other than the inversion "
                        "twin yet")
    if ins.hklf is None:
        v.errors.append("no HKLF instruction")
    elif 2 < len(ins.hklf) < 11 or len(ins.hklf) > 13:
        # HKLF N S r11 ... r33 sm m
        v.errors.append("HKLF with %d numbers: an incomplete transformation matrix "
                        "or more numbers than SHELXL reads" % len(ins.hklf))
    elif len(ins.hklf) == 13 and ins.hklf[12] != 0:
        v.errors.append("takanawa does not support HKLF m other than 0 yet")
    elif ins.hklf_format not in (4, 5):
        v.errors.append("takanawa does not support HKLF %d yet" % ins.hklf_format)
    elif ins.hklf_scale <= 0:
        # s = 0 ends in a ZeroDivisionError and a negative s in an error inside smtbx
        # (silent-input-audit-3.md, D33)
        v.errors.append("takanawa does not support HKLF with s <= 0")
    elif ins.hklf_matrix is not None and ins.hklf_matrix != (1, 0, 0, 0, 1, 0, 0, 0, 1):
        v.errors.append("takanawa does not support an HKLF transformation matrix yet")


def _check_atoms(ins, v):
    partial = [a for a in ins.atoms
               if any(c.kind == 'free' for c in a.site)
               and any(c.kind in ('fixed', 'zero') for c in a.site)]
    for atom in ins.atoms:
        kinds = [c.kind for c in atom.site]
        if any(k in ("fv", "fv_minus_1") for k in kinds):
            v.errors.append("takanawa does not support coordinates tied to free "
                            "variables yet (%s, %s)" % (atom.label, _at(atom.record)))
    if partial:
        _check_partly_fixed(ins, v, partial)


def _named_atoms(ins, record):
    """Indices of the atoms an instruction names, in the residues it applies to."""
    return {i for residue in insfile.residues_of(ins, record)
            for i in insfile.named_atoms(ins, record, residue)}


def _check_partly_fixed(ins, v, partial):
    """An atom with some of its coordinates fixed (10.125) and the others refined: only the forms
    compared with SHELXL are accepted (step 22c, D-13, docs/findings/partly-fixed-coordinates.md).
    The file as a whole is checked, not each atom: a form that was compared alone is not
    generalised to a file that has something else around it.  What was compared: one such atom;
    its coordinate fields written as 10 + p (no m = -1); one restraint line of DFIX, SADI, DELU or
    RIGU that names the atom, with its numbers and two or four atom names (no free-variable
    target, a DFIX target between 0 and 15); one EADP line of the atom and one other (EADP C1 C2
    was compared); riding hydrogen atoms typed after the atom (AFIX 13, 23, 43 on it, the hydrogen
    atoms with their coordinates); the atom alone in PART 1 with the occupancy 21; every other
    atom in PART 0 with a fixed occupancy; no coded U.  Each of those alone, not together."""
    atom = partial[0]
    fields = ','.join(axis for axis, code in zip('xyz', atom.site)
                      if code.kind in ('fixed', 'zero'))
    context = '%s, %s (%s)' % (atom.label, fields, _at(atom.record))

    def refuse(what):
        v.errors.append('%s with partly fixed coordinates is not verified (%s)' % (what, context))

    if len(partial) > 1:
        v.errors.append('multiple atoms with partly fixed coordinates are not verified (%s)' % context)
    if any(c.kind == 'zero' for a in partial for c in a.site):
        # m = -1 has no documented meaning (spec I-3); it was not compared
        refuse('a coordinate written with m = -1')
    if ins.shared_sites or any(keyword == 'EXYZ' for keyword, _ in ins.shared_refused):
        # the EXYZ of other atoms: the groups were not compared with a partly fixed atom
        refuse('EXYZ')
    afix = bool(ins.afix_groups)
    if afix and not (len(ins.afix_groups) == 1 and ins.afix_groups[0].pivot == atom.index
                     and ins.afix_groups[0].mn in (13, 23, 43)):
        refuse('AFIX')
    if any(a.generated for a in ins.atoms):
        # HFIX puts the hydrogen atoms in (AFIX groups with generated atoms): only hydrogen
        # atoms with the coordinates written in the file were compared
        refuse('HFIX')
    restraint_names = {'DFIX', 'DANG', 'SADI', 'SAME', 'CHIV', 'FLAT', 'DELU',
                       'RIGU', 'SIMU', 'ISOR', 'SUMP'}
    before_hklf = {id(r) for r in ins.records} - {id(r) for r in ins.after_hklf}
    rows = [r for r in ins.records if id(r) in before_hklf and r.kind == lexer.INSTRUCTION
            and r.keyword in restraint_names]
    if rows:
        r = rows[0]
        names = [w for w in r.words if not insfile.is_number(w)]
        numbers = [w for w in r.words if insfile.is_number(w)]
        count = 4 if r.keyword == 'SADI' else 2
        if (len(rows) != 1 or r.keyword not in ('DFIX', 'SADI', 'DELU', 'RIGU')
                or r.suffix or len(names) != count
                or any(not name.isalnum() for name in names)):
            refuse(r.keyword)
        elif len(numbers) != (2 if r.keyword == 'DFIX' else 1):
            # the target and the sigma of a DFIX, the sigma of the others; a sigma left to DEFS
            # or a second sigma was not compared
            refuse('%s with %d numbers' % (r.keyword, len(numbers)))
        elif r.keyword == 'DFIX' and not 0 < _number(numbers[0]) < 15:
            # 15 or more is a reference to a free variable (21.45), a negative one a lower bound
            refuse('DFIX with a target that is a free-variable reference or negative')
        elif atom.index not in _named_atoms(ins, r):
            # a restraint on other atoms only: it was not compared with a partly fixed atom
            v.errors.append('%s not on %s, the atom with partly fixed coordinates, is not verified (%s)'
                            % (r.keyword, atom.label, _at(r)))
    eadp = [r for r in ins.records if id(r) in before_hklf and r.kind == lexer.INSTRUCTION
            and r.keyword == 'EADP']
    if len(eadp) > 1:
        # only one EADP line (EADP C1 C2) was compared
        refuse('more than one EADP line')
    for r in eadp:
        named = _named_atoms(ins, r)
        if atom.index not in named:
            # an EADP that leaves the atom out: the group was not compared with a partly fixed atom
            v.errors.append('EADP not on %s, the atom with partly fixed coordinates, is not verified (%s)'
                            % (atom.label, _at(r)))
        elif len(named) != 2:
            # EADP C1 C2 was compared, not a group of three or more
            refuse('EADP with %d atoms' % len(named))
    coded_u = any(c.kind in ('fv', 'fv_minus_1', 'fixed', 'zero')
                  for a in ins.atoms for c in a.u)
    if coded_u:
        refuse('coded U')
    # occupancy and PART: the plain form (PART 0, a fixed occupancy) for every atom, and for the
    # atom itself also PART 1 with the occupancy 21 (free variable 2, as is)
    occupancy = False
    for a in ins.atoms:
        plain = a.part == 0 and a.sof.kind == 'fixed'
        if a is atom:
            occupancy = not plain
            if occupancy and not (a.part == 1 and a.sof.kind == 'fv'
                                  and a.sof.free_variable == 2 and a.sof.p == 1):
                refuse('occupancy or PART of %s (compared: PART 0 with a fixed occupancy, or PART 1 with 21)' % a.label)
                break
        elif not plain:
            refuse('occupancy or PART of %s (compared: PART 0 with a fixed occupancy)' % a.label)
            break
    categories = sum(map(bool, (afix, rows, ins.shared_u, occupancy)))
    if categories > 1:
        v.errors.append('combined constraints with partly fixed coordinates are not verified (%s)'
                        % context)


def _check_shared(ins, v):
    """EADP and EXYZ groups with an atom whose parameters another instruction sets: a riding
    U (U = -T), a U written with a negative free variable (any atom of an EADP group), an atom of
    an AFIX group (riding, fixed or rigid), and for EXYZ an atom with fixed or free-variable
    coordinates.  SHELXL's answer to those is not verified (docs/findings/eadp-exyz.md);
    a special position is refused by the model builder, which knows the site symmetry.  An EXYZ
    atom whose U is not tied to the first atom of its group by EADP is refused too: SHELXL does
    not refine that U (docs/findings/exyz-without-eadp.md)."""
    in_afix = {i for g in ins.afix_groups for i in g.atoms}
    # the atoms of a fitted ring (AFIX 5n, 6n with n = 6 or 9) move as a body, and their U are their own: EADP on them is
    # compared with shelxl (tests/shelxl/test_residue_restraints.py), EXYZ is not
    # (and the AFIX 6 and 9 with m = 0 that takanawa writes for them in a .res: AFIX 66 stays, AFIX 69 and 59 become AFIX 9)
    in_ring = {i for g in ins.afix_groups if g.m in (0, 5, 6) and g.n in (6, 9) for i in g.atoms}
    for keyword, group in ins.shared_refused:
        for i in group:
            atom = ins.atoms[i]
            if keyword == "EADP" and atom.riding_u_factor is not None:
                v.errors.append("takanawa does not support EADP for an atom with a riding "
                                "U (%s, %s)" % (insfile.display_name(atom), _at(atom.record)))
            elif keyword == "EADP" and any(c.kind == "fv_minus_1" for c in atom.u):
                # alone, a U written with a negative free variable is a fixed value (20-1); if the
                # first atom of a group has one, SHELXL refines the free variable like any other
                # (docs/findings/eadp-exyz.md).  Any atom of the group may have one: the codes of the
                # others are not kept
                v.errors.append("takanawa does not support EADP for a U written with a negative "
                                "free variable (%s, %s)" % (insfile.display_name(atom), _at(atom.record)))
            elif keyword == "EXYZ" and any(c.kind != "free" for c in atom.site):
                v.errors.append("takanawa does not support EXYZ for an atom with fixed or "
                                "free-variable coordinates (%s, %s)"
                                % (insfile.display_name(atom), _at(atom.record)))
    if ins.shared_sites and not ins.ls_cycles:
        # SHELXL 2025/1 does not come back from an EXYZ with L.S. 0 (observed with two inputs,
        # docs/findings/eadp-exyz.md); there is nothing to compare with
        v.errors.append("takanawa does not support EXYZ with L.S. 0: shelxl does not finish "
                        "(%s)" % _at(next(r for r in ins.records if r.kind == lexer.INSTRUCTION
                                         and r.keyword == "EXYZ")))
    tied_sites = {i for g in ins.shared_sites for i in g}
    for g in ins.afix_groups:
        if g.pivot is not None and g.pivot in tied_sites:
            # the group is built on the position of the parent, which another atom shares: SHELXL
            # builds it (nothing stops), where from is not verified
            v.errors.append("takanawa does not support EXYZ for the parent of an AFIX group "
                            "(%s, %s)" % (insfile.display_name(ins.atoms[g.pivot]), _at(g.record)))
    for keyword, groups in (("EADP", ins.shared_u), ("EXYZ", ins.shared_sites)):
        for group in groups:
            for i in group:
                atom = ins.atoms[i]
                name = insfile.display_name(atom)
                if i in in_afix and not (keyword == "EADP" and i in in_ring):
                    v.errors.append("takanawa does not support %s for an atom of an AFIX group "
                                    "(%s, %s)" % (keyword, name, _at(atom.record)))
    # the first atom of an EXYZ group is the one first in the file (its index is the lowest).
    # SHELXL refines the U of the others only when EADP ties them to it; the EADP groups that
    # were refused count as well, since their U is refused already and they are in the input
    tied_u = [set(g) for g in ins.shared_u + [g for keyword, g in ins.shared_refused
                                              if keyword == "EADP"]]
    for group in ins.shared_sites:
        first = min(group)
        for i in sorted(group):
            if i != first and not any(first in tied and i in tied for tied in tied_u):
                atom = ins.atoms[i]
                v.errors.append("takanawa does not support EXYZ for an atom whose U is not shared with "
                                "the first atom of the group by EADP (%s, %s): shelxl does not refine "
                                "that U" % (insfile.display_name(atom), _at(atom.record)))


def _verified_circular_input(ins, group):
    """Conservatively reject badly distorted or non-cyclic input orderings."""
    if ins.cell is None:
        return False
    a, b, c, alpha, beta, gamma = ins.cell
    ca, cb, cg = (math.cos(math.radians(x)) for x in (alpha, beta, gamma))
    points = [tuple(component.written for component in ins.atoms[i].site)
              for i in group.atoms]

    def distance(p, q):
        x, y, z = (p[i] - q[i] for i in range(3))
        square = ((a*x)**2 + (b*y)**2 + (c*z)**2 + 2*a*b*x*y*cg
                  + 2*a*c*x*z*cb + 2*b*c*y*z*ca)
        return math.sqrt(max(0., square))

    n = len(points)
    edges = [distance(points[i], points[(i + 1) % n]) for i in range(n)]
    diagonals = [distance(points[i], points[j]) for i in range(n)
                 for j in range(i + 1, n) if j - i not in (1, n - 1)]
    length = group.d or (1.42 if group.m == 5 else 1.39)
    return (length > 0 and min(edges) >= .7 * length and max(edges) <= 1.7 * length
            and max(edges) < min(diagonals))


def _fitted_ring_problems(ins, g):
    """Why takanawa does not fit the AFIX 5n or 6n group g (n = 6 or 9): the forms that were not compared with shelxl."""
    reasons = []
    if g.m not in (5, 6):
        reasons.append("only the rings AFIX 5n and 6n are fitted")
    elif len(g.atoms) != g.m:
        reasons.append("the group has %d atoms, not %d" % (len(g.atoms), g.m))
    if g.n == 6 and g.d is not None:
        reasons.append("an explicit d with n = 6")

    def names(indices):
        return ", ".join(insfile.display_name(ins.atoms[i]) for i in indices)

    hydrogen = [i for i in g.atoms if insfile._is_hydrogen(ins.atoms[i])]
    if hydrogen:
        reasons.append("hydrogen atoms among the atoms of the ring (%s)" % names(hydrogen))
    fixed = [i for i in g.atoms if not (all(c.kind == "free" for c in ins.atoms[i].site)
                                        and any(c.written != 0 for c in ins.atoms[i].site))]
    if fixed:
        reasons.append("atoms with fixed coordinates or with coordinates 0 (%s)" % names(fixed))
    elif g.m in (5, 6) and len(g.atoms) == g.m and not _verified_circular_input(ins, g):
        reasons.append("the atoms are not in the cyclic order of a ring of about the ideal size")
    odd_u = [i for i in g.atoms if any(c.kind != "free" for c in ins.atoms[i].u) or ins.atoms[i].riding_u_factor]
    if odd_u:
        reasons.append("a U that is fixed, tied to a free variable or riding (%s)" % names(odd_u))
    if len(g.record.words) > 4:
        reasons.append("more than d, sof and U on the AFIX line")
    on_ring = set(g.atoms)
    riders = [i for h in ins.afix_groups if h is not g and h.pivot in on_ring for i in h.atoms
              if any(c.kind != "free" for c in ins.atoms[i].site)]
    if riders:
        reasons.append("an atom that rides on the ring with fixed coordinates (%s)" % names(riders))
    return reasons


def _check_afix(ins, v):
    for g in ins.afix_groups:
        if g.m == 12:
            v.errors.append("takanawa does not support AFIX %d yet (%s)"
                            % (g.mn, _at(g.record)))
        elif g.m > 16:
            v.errors.append("takanawa does not fit FRAG fragments yet (AFIX %d, %s)"
                            % (g.mn, _at(g.record)))
        elif g.m in FITTED_SHAPES and g.n in (6, 9):
            names = ", ".join(insfile.display_name(ins.atoms[i]) for i in g.atoms)
            reasons = _fitted_ring_problems(ins, g)
            if reasons:
                v.errors.append("takanawa does not fit this AFIX %d group yet "
                                "(%s; %s; %s)" % (g.mn, names, _at(g.record), "; ".join(reasons)))
        elif (g.m in hfix.H_PER_GROUP and g.m != 12 and g.atoms
              and hfix.partly_without_coordinates([ins.atoms[i] for i in g.atoms])
              and (g.n in (0, 1, 2) or (g.n in (4, 7, 8) and g.m != 13) or (g.m == 13 and not hfix.has_no_coordinates(
                  [ins.atoms[g.atoms[0]]])))):
            # a group of which only some atoms have coordinates: SHELXL idealises a riding group
            # of CH2, CH3 (staggered), =CH2 whatever the given atoms are, and puts a CH3 with a
            # torsion angle by the search if its first atom has no coordinates; the rest it does
            # in ways that depend on the position of the cell origin (docs/findings/hfix.md §3).
            # A group that refines the X-H distance or the torsion angle (n = 4, 7, 8: AFIX 24, 28, 34, 37, 38, 94, 98) starts from the
            # atom of the group that sets its distance and its torsion angle: a first atom (a second one for m = 2) at 0 0 0 started it at
            # the origin (X-H 10.4 A, or a torsion angle off by 0.08 A), and takanawa has not compared what SHELXL does there
            v.errors.append("takanawa does not place a group of hydrogen atoms of which only some "
                            "have coordinates (AFIX %d, %s)" % (g.mn, _at(g.record)))
        elif (g.m in IDEALISED_M and g.n in (0, 1, 2) and g.atoms
              and not hfix.has_no_coordinates([ins.atoms[i] for i in g.atoms])):
            # SHELXL moves the hydrogen atoms of a CH3 that have coordinates to the ideal
            # positions when n = 0, 1 or 2 (findings R04); takanawa keeps the given positions
            v.errors.append("takanawa does not idealise the hydrogen atoms of AFIX %d that have "
                            "coordinates (%s)" % (g.mn, _at(g.record)))
        elif (g.m in hfix.H_PER_GROUP and g.m not in (1, 2, 15) and g.n in (0, 1, 2)
              and hfix.has_no_coordinates([ins.atoms[i] for i in g.atoms])
              and not (g.m in hfix.PLACED_M and len(g.atoms) == hfix.H_PER_GROUP[g.m])):
            # SHELXL puts the hydrogen atoms of a CH3, OH, =CH2 or acetylenic CH group where
            # the group with n = 3 has them, but those of an aromatic CH in a place of its own
            # (docs/findings/hfix.md §4); takanawa would leave them at 0 0 0
            v.errors.append("takanawa does not place the hydrogen atoms of AFIX %d with no "
                            "coordinates (n = 0, 1 or 2) (%s)" % (g.mn, _at(g.record)))

