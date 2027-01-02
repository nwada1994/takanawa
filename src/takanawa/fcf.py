"""The .fcf file: shelxl's LIST 4 and LIST 6 (spec §9.4; docs/findings/fcf.md).

Written after a refinement that asks for LIST 4 or 6 (and by default, as
shelxl does, LIST 6).  Its layout is shelxl's: a CIF with the header values
of spec §9.4 (title, list code, F(000), maximum |F|, resolution, symmetry,
cell), and the reflections:

- LIST 6: one line per Friedel class (Fo'^2 averaged, sigma', |F0|, phase of
  F0, with f'' set to zero: see fourier_data.py), in free format;
- LIST 4: one line per symmetry class (Fo^2 and sigma as merged, divided by the
  scale factor, and |F|^2 with f' and f''), in fixed columns, with the status.

The representative of a class is the index with the largest (l, k, h) among
the members of the class, and the lines are in ascending (l, k, h) order.

General twins (docs/findings/twin.md, 0.4.0): a measurement whose own index is a systematic absence and another component is present
is written under the index that the first component that is present makes of it (`written_indices`), and the rows of LIST 4 are in
blocks of as many lines as SHELXL's maximum vector length (623 with the default -c624; `listed_order`).

HKLF 5 data (docs/findings/hklf5-abin-twst.md, T-1b): LIST 4 has one row for each measurement, in the order of the file,
under the index of the measurement as written (hklf5.Hklf5Set.labels), with the mixed intensity of its group as Fc^2 (0.00
where it is negative); LIST 6 has the classes of the measurements, with Fo'^2 = Fo^2/K |F0|^2/I of each line averaged with the
same weights; the header maximum is the square root of the largest mixed intensity and the resolution is that of all the lines.
"""

from __future__ import annotations

import math
import re
from dataclasses import dataclass, field
from fractions import Fraction

import numpy as np
from cctbx import miller

from . import swat as swat_module
from .shelx import sfac
from .reflections import index_array, representative, representative_rows, representative_tuples

# the centring vectors of LATT |n| in shelxl's order (the first is none)
CENTRING = {
    1: [(0.0, 0.0, 0.0)],
    2: [(0.0, 0.0, 0.0), (0.5, 0.5, 0.5)],
    3: [(0.0, 0.0, 0.0), (2 / 3, 1 / 3, 1 / 3), (1 / 3, 2 / 3, 2 / 3)],
    4: [(0.0, 0.0, 0.0), (0.0, 0.5, 0.5), (0.5, 0.0, 0.5), (0.5, 0.5, 0.0)],
    5: [(0.0, 0.0, 0.0), (0.0, 0.5, 0.5)],
    6: [(0.0, 0.0, 0.0), (0.5, 0.0, 0.5)],
    7: [(0.0, 0.0, 0.0), (0.5, 0.5, 0.0)],
}

TITLE_LINES = {
    4: "# h,k,l, Fc-squared, Fo-squared, sigma(Fo-squared), status flag",
    6: "# h,k,l, Fo-squared, sigma(Fo-squared), Fc and phi(calc)",
}

# a term of a SYMM operator: a number (1, 1.5, .5, 1/2) or a variable; SHELXL writes
# .5 for one half as well as 0.5
_TERM = re.compile(r"([+-]?)\s*(\d*\.\d+|\d+(?:/\d+)?|[xyzXYZ])")


@dataclass
class Operator:
    """A symmetry operator: rotation rows (integers) and translation (floats)."""
    rotation: tuple          # 3 rows of 3 integers, for x, y, z
    translation: tuple       # 3 floats

    def __add__(self, centring):
        t = tuple(a + b for a, b in zip(self.translation, centring))
        return Operator(self.rotation, tuple(_reduce(x) for x in t))

    def negated(self):
        rot = tuple(tuple(-c for c in row) for row in self.rotation)
        return Operator(rot, tuple(-x for x in self.translation))


def _reduce(x):
    """A translation in (-1, 1), as shelxl writes them."""
    while x >= 1.0 - 1e-9:
        x -= 1.0
    while x <= -1.0 + 1e-9:
        x += 1.0
    return 0.0 if abs(x) < 1e-9 else x


def parse_operator(text):
    """A SYMM-style operator, e.g. '1/2-X, -Y, 1/2+Z' or 'x, -y-1/2, z-1/2'."""
    rows, trans = [], []
    for component in text.split(","):
        coefficients = [0, 0, 0]
        t = 0.0
        for sign, term in _TERM.findall(component.replace(" ", "")):
            s = -1.0 if sign == "-" else 1.0
            if term.lower() in ("x", "y", "z"):
                coefficients["xyz".index(term.lower())] += int(s)
            else:
                value = float(Fraction(term)) if "/" in term else float(term)
                t += s * value
        rows.append(tuple(coefficients))
        trans.append(_reduce(t))
    return Operator(tuple(rows), tuple(trans))


def format_fraction(x):
    """A translation as shelxl writes it: '+1/2', '-1/3', or '' for none."""
    if abs(x) < 1e-9:
        return ""
    f = Fraction(x).limit_denominator(12)
    sign = "-" if f < 0 else "+"
    f = abs(f)
    text = str(f.numerator) if f.denominator == 1 else "%d/%d" % (f.numerator, f.denominator)
    return sign + text


def format_operator(op):
    """shelxl's text of an operator: "-x+1/2, y, -z-1/3" (variables first, then the
    translation of each component)."""
    parts = []
    for row, t in zip(op.rotation, op.translation):
        text = ""
        for coefficient, var in zip(row, "xyz"):
            if coefficient == 0:
                continue
            if not text:
                text = ("-" if coefficient < 0 else "") + var
            else:
                text += ("-" if coefficient < 0 else "+") + var
        if not text:
            text = "0"
        text += format_fraction(t)
        parts.append(text)
    return ", ".join(parts)


def generate_operators(symm, latt):
    """The operators of the .ins in shelxl's order: the identity and the SYMM
    operators, each with the centring vectors (the centring outermost); for a
    centrosymmetric LATT (positive), the same again with the inversion."""
    ops = [Operator(((1, 0, 0), (0, 1, 0), (0, 0, 1)), (0.0, 0.0, 0.0))]
    ops += [parse_operator(text) for text in symm]
    centring = CENTRING.get(abs(latt), CENTRING[1])
    block = [op + c for c in centring for op in ops]
    if latt > 0:
        block += [op.negated() + c for c in centring for op in ops]
    return block


@dataclass
class Reflection:
    hkl: tuple               # the representative of the class
    f_sq_calc: float = 0.0   # LIST 4: |F|^2 with f' and f''
    f_sq_meas: float = 0.0   # LIST 4: Fo^2 / k; LIST 6: Fo'^2 / k
    f_sq_sigma: float = 0.0  # sigma / k (sigma' / k for LIST 6)
    f_calc: float = 0.0      # LIST 6: |F0|
    phase: float = 0.0       # LIST 6: phase of F0, degrees
    status: str = "o"        # LIST 4: observed
    order: tuple = None      # LIST 4 of a general twin: the representative of the row's class, where `hkl` may be another index (the one
                             # of a component that is present when the first is absent), and the number of components that are present
    lines: int = 1


@dataclass
class Document:
    name: str                # data_<name>
    title: str               # TITL
    list_code: int           # 1, 4 or 6
    f_calc_max: float
    f000: float
    d_high: float
    symmetry: list = field(default_factory=list)     # operator texts
    cell: tuple = (1.0, 1.0, 1.0, 90.0, 90.0, 90.0)
    reflections: list = field(default_factory=list)  # Reflection, in order
    multiplier: float = 1.0                          # LIST 4 only
    tied_rows: int = 0      # LIST 4 of a general twin: the rows written under the same index as another row of their block (their order is not SHELXL's)


def _right(tag, value, column):
    """The tag, and the value ending at `column`."""
    return tag + value.rjust(column - len(tag))


def write(doc):
    """The text of the .fcf with LF line ends; job.py writes it in text mode, so the file has the line ends of the
    operating system (LF on Linux and macOS as shelxl's; CRLF on Windows, where SHELXL's own were not checked: the
    rule of spec §3 is to write the line ends as shelxl does)."""
    if doc.list_code == 1:
        # LIST 1 has the rows of LIST 6 with Fo instead of Fo^2 (a negative Fo'^2 is 0), and neither header nor last line
        return "".join("index %d %d %d fobs %.2f fcalc %.2f %.1f\n" % (
            r.hkl[0], r.hkl[1], r.hkl[2], math.sqrt(max(r.f_sq_meas, 0.0)), r.f_calc, r.phase) for r in doc.reflections)
    out = [
        "#",
        TITLE_LINES[doc.list_code],
        "#",
        "data_%s" % doc.name,
        "_shelx_title ' %s'" % doc.title,
        _right("_shelx_refln_list_code", str(doc.list_code), 33),
        _right("_shelx_F_calc_maximum", "%.2f" % doc.f_calc_max, 33),
        _right("_exptl_crystal_F_000", "%.2f" % doc.f000, 33),
        _right("_reflns_d_resolution_high", "%.4f" % doc.d_high, 33),
        "",
        "loop_",
        " _space_group_symop_operation_xyz",
    ]
    out += [" '%s'" % text for text in doc.symmetry]
    out += [""]
    a, b, c, alpha, beta, gamma = doc.cell
    out += [
        _right("_cell_length_a", "%.4f" % a, 25),
        _right("_cell_length_b", "%.4f" % b, 25),
        _right("_cell_length_c", "%.4f" % c, 25),
        _right("_cell_angle_alpha", "%.3f" % alpha, 25),
        _right("_cell_angle_beta", "%.3f" % beta, 25),
        _right("_cell_angle_gamma", "%.3f" % gamma, 25),
        "",
    ]
    if doc.list_code == 4:
        out += ["_shelx_F_squared_multiplier" + ("%10.3f" % doc.multiplier), ""]
        out += ["loop_", " _refln_index_h", " _refln_index_k", " _refln_index_l",
                " _refln_F_squared_calc", " _refln_F_squared_meas",
                " _refln_F_squared_sigma", " _refln_observed_status"]
        for r in doc.reflections:
            out.append("%4d%4d%4d%14.2f%14.2f%13.2f %s" % (
                r.hkl[0], r.hkl[1], r.hkl[2], r.f_sq_calc, r.f_sq_meas, r.f_sq_sigma,
                r.status))
        out.append(" " * 48)
    else:
        out += ["loop_", " _refln_index_h", " _refln_index_k", " _refln_index_l",
                " _refln_F_squared_meas", " _refln_F_squared_sigma", " _refln_F_calc",
                " _refln_phase_calc"]
        for r in doc.reflections:
            out.append("%d %d %d %.2f %.2f %.2f %.1f" % (
                r.hkl[0], r.hkl[1], r.hkl[2], r.f_sq_meas, r.f_sq_sigma, r.f_calc,
                r.phase))
        out.append(" ")
    return "\n".join(out) + "\n"


def phase_degrees(z):
    """The phase of a structure factor in degrees, in [0, 360) as shelxl writes
    it (0.0 and 180.0 for real structure factors; a phase of -0.1 is 359.9)."""
    p = math.degrees(math.atan2(z.imag, z.real)) % 360.0
    if p > 360.0 - 1e-9:
        p = 0.0
    return 0.0 if abs(p) < 1e-9 else p


def f000_from_unit(ins):
    """F(000) without the anomalous part, as shelxl takes it: the contents of the
    cell from the UNIT instruction (one number per SFAC entry, in SFAC order)
    times the electrons of each element (of a long SFAC line, its factor at
    theta = 0).  None when UNIT does not give one number per SFAC entry: shelxl
    stops there (docs/findings/unit.md)."""
    if not ins.unit or len(ins.unit) != len(ins.sfac):
        return None
    return sum(number * sfac.electrons(ins, k) for k, number in enumerate(ins.unit))


def atomic_number(sfac_label):
    """Z of an SFAC label: the element's, with D (deuterium) and T (tritium) as
    hydrogen (Z = 1; cctbx's table has no D or T)."""
    from cctbx.eltbx import chemical_elements, xray_scattering
    if sfac_label.upper() in ("D", "T"):
        return 1
    element = xray_scattering.get_standard_label(sfac_label, exact=True)
    return chemical_elements.proper_upper_list().index(element.upper()) + 1


def atom_contents(ins, xs, fvar=None):
    """The atoms in the cell per SFAC entry (floats, in SFAC order), as shelxl counts
    them: the sof times Z for a general and a special site alike; a sof of 1 on a
    special site counts as the site's multiplicity (the default share).  The sof is
    taken from the .ins, not from the model's occupancy, which build divides by the
    share of a special site (docs/findings/unit.md); where build gave the .ins's atom the share
    of its site, `sof_read` has the sof as it was written.  An atom of a negative PART counts its
    sof times Z on a special site as well (three SHELXL listings of a PART -1 atom on a two-fold
    axis, docs/findings/listing-format.md).  An atom with the sof 11 that EXYZ moved counts on the site
    where it was written (docs/findings/eadp-special.md).  `fvar` gives the values of the free variables (the
    .ins's by default)."""
    fvar = ins.fvar if fvar is None else fvar
    cells = xs.space_group().order_z()
    sites = xs.special_position_settings()
    scatterers = xs.scatterers()
    contents = [0.0] * len(ins.sfac)
    for atom in ins.atoms:
        written = atom.sof_read or atom.sof
        sof = written.value(fvar)
        where = scatterers[atom.index].site
        if atom.written_at is not None and written.kind == "fixed" and written.p == 1.0:
            where = atom.written_at
        mult = sites.site_symmetry(where).multiplicity()
        share = sof == 1.0 and mult < cells and not atom.part < 0
        contents[atom.sfac - 1] += mult if share else sof * cells
    return contents


def f000_from_atoms(ins, xs):
    """F(000) from the atoms: the electrons of the atoms in the cell (atom_contents).
    Used when UNIT does not give the contents (see f000_from_unit)."""
    total = sum(count * sfac.electrons(ins, k) for k, count in enumerate(atom_contents(ins, xs)))
    return float(round(total))


def _f000(ins, xs):
    """The F(000) of the .fcf: from UNIT, as shelxl does (spec §9.4)."""
    value = f000_from_unit(ins)
    return f000_from_atoms(ins, xs) if value is None else value


def without_absent_first_components(sg, reps, factors):
    """`factors` (F of the first component at the representatives `reps`) with 0 where the measurement's own index is a systematic absence
    of the space group `sg`: the first component of such a measurement has no structure factor (A + iB of ABIN neither: the least squares has
    the same, native_rows.Lines.absent), and the measurement is kept for another component that is present."""
    from . import twin
    return np.where(twin.absent_real(sg, np.array(reps, dtype=np.int64).reshape(-1, 3)), 0.0, factors)


def merg_of(refinement):
    """The MERG of the input of `refinement` (2 without one)."""
    ins = refinement.model.ins
    return 2 if ins is None else ins.merg


def calculated_intensities(refinement, fo, abin=True):
    """(representatives, |F|^2, extinction multipliers, F, A) of the merged reflections `fo` (a miller array: those of the
    refinement, or the free ones) for the current model, as LIST 4 has them: the representatives are the indices the .fcf
    writes, |F|^2 is the calculated intensity before the scale and before the extinction correction (mixed over the twin
    components, and with SWAT multiplied by A^2), the multiplier m is 1 without EXTI, F the structure factor of the
    representative and A the SWAT multiplier (1 without SWAT).  Not for HKLF 5 data.  `abin` False leaves A + iB of ABIN
    out, as SHELXL does for the free reflections of R_free (docs/findings/rfree.md)."""
    from . import fourier_data

    xs = refinement.model.xray_structure
    cs = xs.crystal_symmetry()
    sg = cs.space_group()
    # the LIST 4 classes are the merged data: Friedel opposites are one class
    # only when they are merged (MERG 3; MERG 2 keeps them apart)
    if merg_of(refinement) == 0:
        # MERG 0: the measurements are listed under their own indices (|F| is that of the index and of any equivalent)
        reps_array = index_array(fo.indices())
        reps = [tuple(row) for row in reps_array.tolist()]
    else:
        reps_array, reps = representative_rows(fo.indices(), sg, friedel=not fo.anomalous_flag())
    full, _ = fourier_data.structure_factors(reps_array, cs, xs, held=refinement._held, parts="F", abin=abin)
    components = getattr(refinement, "twin_components", ())
    mates = []
    if getattr(refinement, "twin_law_rows", None) is not None:
        full = without_absent_first_components(sg, reps, full)
    if components:
        from . import twin
        rows = getattr(refinement, "twin_law_rows", None)
        if rows is None:
            rows = [np.array(component.twin_law.num(), dtype=np.int64).reshape(3, 3).T for component in components]
        reps_array = np.array(reps, dtype=np.int64).reshape(-1, 3)
        from . import native_rows
        partial = getattr(xs, "_takanawa_abin", None) if abin else None
        general = getattr(refinement, "twin_law_rows", None) is not None
        for k, law in enumerate(rows, start=1):
            rounded, exact = twin.component_indices(reps_array, law)
            absent = twin.absent_real(cs.space_group(), exact)
            factors = np.asarray(fourier_data.component_factors(
                [tuple(int(v) for v in h) for h in rounded], reps, cs, xs, held=refinement._held, abin=False, absent=absent))
            if partial is not None:
                # A + iB of the line of this component, as the least squares has it (native_rows.twin_partial: the inversion twin's second
                # component takes the conjugate of A + iB at h; a general twin's, A + iB of its own index); an index that the symmetry
                # extinguishes has none
                factors = factors + np.where(absent, 0.0, native_rows.twin_partial(
                    partial, reps_array, rounded, np.full(len(reps_array), k), general))
            mates.append(factors)
    a = np.ones(len(reps))
    swat = getattr(refinement, "swat", None)
    if swat is not None:
        # SWAT multiplies F by A(s) (swat.py): Fc^2 and the maximum Fc are those of A F
        a = swat_module.multipliers(
            swat_module.s_squared(xs.unit_cell(), reps, True), *swat.values)[0]
    extinction = getattr(refinement, "extinction", None)
    if swat is None and not components:
        # |F|^2 of every reflection at once (the hypot of the ufunc is the libm's that abs() of one number takes; the array abs()
        # of a complex array is not the same to the last bit)
        intensity = squared_amplitudes(full)
        if extinction is None:
            return reps, intensity, np.ones(len(reps)), full, a
        multiplier = np.asarray([extinction.compute(hkl, value, False)[0] for hkl, value in zip(reps, intensity.tolist())],
                                dtype=float)
        return reps, intensity, multiplier, full, a
    intensity = []
    for index in range(len(reps)):
        value = float(abs(full[index]) ** 2)
        if components:
            value = ((1 - sum(component.value for component in components)) * value
                     + sum(component.value * float(abs(factors[index]) ** 2)
                           for component, factors in zip(components, mates)))
        if swat is not None:
            value *= float(a[index] ** 2)      # (of the mixed intensity, as the least squares has it)
        intensity.append(value)
    multiplier = [extinction.compute(hkl, value, False)[0] if extinction is not None else 1.0
                  for hkl, value in zip(reps, intensity)]
    return reps, np.asarray(intensity, dtype=float), np.asarray(multiplier, dtype=float), full, a


def squared_amplitudes(factors):
    """|F|^2 of an array of complex structure factors: the bits of abs(F) ** 2 made one by one (hypot(re, im), and
    the pow of the libm, which differs from the product in the last bit for one number in a thousand)."""
    factors = np.asarray(factors, dtype=complex)
    amplitude = np.hypot(factors.real, factors.imag)
    return np.float_power(amplitude, 2.0)


def written_indices(refinement, reps):
    """(written, lines): the index that the .fcf writes each reflection under, for the representatives `reps` of the classes of a set of
    merged reflections, and the number of lines (components that are present) that each has.  The index is the representative
    itself, except in a general twin, where a measurement whose own index is a systematic absence is written under the index that the
    matrix of the first component that is present makes of it (twin.written_indices); the lines are 1 without a general twin."""
    rows = getattr(refinement, "twin_law_rows", None)
    if rows is None:
        return [tuple(int(v) for v in h) for h in reps], np.ones(len(reps), dtype=np.int64)
    from . import twin
    written, lines = twin.written_indices(refinement.model.xray_structure.space_group(),
                                          np.array(reps, dtype=np.int64).reshape(-1, 3), rows)
    return [tuple(int(v) for v in h) for h in written], lines


# shelxl's LIST 4 of a twin has the reflections in blocks: the classes in the order of the representatives (the largest (l, k, h)), in
# blocks of as many classes as fit in the maximum vector length (a line is a component of a class that is present: the sum of the
# intensities that the mixed one is), and each block in the order of the indices that the rows are written under (docs/findings/twin.md,
# 0.4.0).  The maximum vector length is the -c of the command line less 1 (job._vector_length: 623 with the default -c624, 999 with -c1000)
VECTOR_LENGTH = 623


def _blocks(own, lines, vector_length):
    """The rows of `own` (n x 3 integers) in the order of the representatives, cut into blocks of at most `vector_length` lines."""
    first = np.lexsort((own[:, 0], own[:, 1], own[:, 2]))
    blocks, block, total = [], [], 0
    for row in first:
        if block and total + lines[row] > vector_length:
            blocks.append(block)
            block, total = [], 0
        block.append(int(row))
        total += int(lines[row])
    blocks.append(block)
    return first, blocks


def listed_order(own, written, lines, vector_length=VECTOR_LENGTH):
    """The order of the rows of LIST 4 of a general twin, as indices into the rows: the rows in the order of `own` (n x 3 integers, the
    representative of each class), cut into blocks that hold at most `vector_length` lines (`lines`, the number of present components
    of each row), and the rows of each block in the order of `written` (the index each is written under); rows with the same index stay in
    the order of `own`.  The same as the order of `own` where nothing is written under another index."""
    own = np.asarray(own, dtype=np.int64).reshape(-1, 3)
    written = np.asarray(written, dtype=np.int64).reshape(-1, 3)
    first, blocks = _blocks(own, lines, vector_length)
    if np.array_equal(own, written):
        return first
    return np.array([row for block in blocks for row in _by_written(block, written)], dtype=np.int64)


def rows_under_one_index(own, written, lines, vector_length=VECTOR_LENGTH):
    """The number of rows that are written under the same index as another row of their block: SHELXL's order of such rows was not found
    (`_by_written`), so where there are any the order of the LIST 4 may differ from SHELXL's there."""
    own = np.asarray(own, dtype=np.int64).reshape(-1, 3)
    written = np.asarray(written, dtype=np.int64).reshape(-1, 3)
    if np.array_equal(own, written):
        return 0
    count = 0
    for block in _blocks(own, lines, vector_length)[1]:
        seen = {}
        for row in block:
            key = tuple(int(v) for v in written[row])
            seen[key] = seen.get(key, 0) + 1
        count += sum(n for n in seen.values() if n > 1)
    return count


def _by_written(rows, written):
    # (rows written under the same index stay in the order of their representatives; SHELXL's order of such rows in a block is neither
    # that nor the opposite and none of nine sorting algorithms gave it: a known difference, docs/findings/twin.md, 0.4.0)
    return sorted(rows, key=lambda r: (written[r][2], written[r][1], written[r][0]))


def _observation_sets(refinement):
    """The merged reflections of the refinement with the status of the .fcf (`o`), then the free reflections of
    R_free (`x`), when there are any."""
    sets = [(refinement.ls.observations.fo_sq, "o")]
    free = getattr(refinement, "free", None)
    if free is not None and free.n_free:
        sets.append((free.free, "x"))
    return sets


def document(refinement, ins, name, list_code, vector_length=VECTOR_LENGTH):
    """The Document of the refined model: the reflections as shelxl lists them for
    LIST 4 (symmetry classes, Fo^2 and |F|^2) or LIST 6 (Friedel classes, Fo'^2
    and |F0| with its phase: fourier_data.py).  `vector_length`: SHELXL's maximum vector length (-c less 1), the size of the
    blocks of a general twin's LIST 4 (`listed_order`)."""
    from . import fourier_data
    from cctbx import miller
    from cctbx.array_family import flex

    xs = refinement.model.xray_structure
    cs = xs.crystal_symmetry()
    sg = cs.space_group()
    k = refinement.fcf_scale()
    rows = []
    tied_rows = 0
    header_only = []        # the free reflections that LIST 6 leaves out (the resolution of the header has them)
    if list_code in (1, 6):
        data = refinement.fourier_data()
        reps_array, reps = representative_rows(data.indices, sg, friedel=True)
        if refinement.hklf5 is not None:
            # HKLF 5 data: the header maximum is that of the mixed intensity (below), so that only F0 is calculated; the
            # extinction is in the Fo^2 and sigma of `data` (Refinement.fourier_data)
            full, zero = None, fourier_data.structure_factors(reps_array, cs, xs, held=refinement._held, parts="F0")[1]
            magnitudes = []
        else:
            full, zero = fourier_data.structure_factors(reps_array, cs, xs, held=refinement._held)
            if getattr(refinement, "twin_law_rows", None) is not None:
                zero = refinement.class_f0(data, reps)
            # the maximum |F| is over both Friedel opposites of each class
            mates, _ = fourier_data.structure_factors(-reps_array, cs, xs, held=refinement._held, parts="F")
            magnitudes = abs(full).tolist() + abs(mates).tolist()
        a = a_rows = np.ones(len(reps))
        swat = getattr(refinement, "swat", None)
        if swat is not None:
            # SWAT multiplies F by A(s) (swat.py): the Fc and the maximum Fc are those of A F
            a = swat_module.multipliers(
                swat_module.s_squared(xs.unit_cell(), reps, True), *swat.values)[0]
            a_rows = refinement.class_multipliers(data, reps)
            if full is not None:        # (HKLF 5 data: the header maximum is that of the mixed intensity, below)
                magnitudes = (abs(full) * np.abs(a)).tolist() + (abs(mates) * np.abs(a)).tolist()
        # (a class of a general twin has the |F0| and the phase of its last member's line (in the order of this file), where that member's
        # first component is absent and it is written under the index of a component: Refinement.class_f0, fourier_data.build;
        # with SWAT, A of that member's own index: class_multipliers)
        calculated = (np.abs(zero) * np.abs(a_rows)).tolist()
        # (SWAT with g above 1: A is negative at low angles, and SHELXL writes |A F0| with the phase of A F0, 180 degrees
        # from that of F0)
        phased = np.where(a_rows < 0, -zero, zero).tolist() if swat is not None else zero.tolist()
        rows += [Reflection(hkl, 0.0, fo, sig, calc, phase_degrees(z))
                 for hkl, fo, sig, calc, z in zip(reps, data.fo_sq.tolist(), data.sigma.tolist(), calculated, phased)]
        free = getattr(refinement, "free", None)
        if free is not None and free.n_free and refinement.hklf5 is None:
            # LIST 6 has none of the free reflections, but the header (the maximum |F| and the resolution) counts them
            free_reps = representative_tuples(free.free.indices(), sg, friedel=True)
            header_only = list(free_reps)
            f_free, _ = fourier_data.structure_factors(free_reps, cs, xs, held=refinement._held, parts="F", abin=False)
            f_mate, _ = fourier_data.structure_factors([tuple(-v for v in r) for r in free_reps], cs, xs,
                                                       held=refinement._held, parts="F", abin=False)
            a_free = np.ones(len(free_reps))
            if swat is not None:
                a_free = np.abs(swat_module.multipliers(
                    swat_module.s_squared(xs.unit_cell(), free_reps, True), *swat.values)[0])
            magnitudes += (abs(f_free) * a_free).tolist() + (abs(f_mate) * a_free).tolist()
    elif refinement.hklf5 is not None:
        # HKLF 5 (docs/findings/hklf5-abin-twst.md, T-1b): one row for each measurement, in the order of the file,
        # under its label, however many times an index is there; Fc^2 is the mixed intensity of its group.  With EXTI it
        # is the mixed intensity before the correction, and Fo^2 and sigma are divided by K m, m the multiplier of the
        # measurement (made from that intensity and the index of its label, as the least squares has it; T-1c).  With SWAT
        # it is A^2 times the mixed intensity, A that of the label (the data of the least squares), and Fo^2 is as it is.
        fo = refinement.hklf5.labelled()
        reps = [tuple(int(v) for v in h) for h in fo.indices()]
        mixed = np.asarray(refinement.ls.fc_sq.data(), dtype=float)
        multipliers = np.ones(len(reps))
        if refinement.extinction is not None:
            mixed = mixed / refinement.ls.extinction_multipliers
            multipliers = np.array([refinement.extinction.compute(hkl, float(intensity), False)[0]
                                    for hkl, intensity in zip(reps, mixed)])
        for hkl, value, sig, intensity, multiplier in zip(reps, fo.data(), fo.sigmas(), mixed, multipliers):
            # a negative mixed intensity (a negative BASF) is written as 0.00 by SHELXL
            rows.append(Reflection(hkl=hkl, f_sq_calc=max(float(intensity), 0.0), f_sq_meas=float(value) / (k * multiplier),
                                   f_sq_sigma=float(sig) / (k * multiplier)))
    else:
        # LIST 4: the merged reflections of the refinement (status o) and, with R_free, the free ones (status x)
        magnitudes = []
        for fo, status in _observation_sets(refinement):
            reps, intensity, multiplier, full, a = calculated_intensities(refinement, fo, abin=status == "o")
            magnitudes += (abs(full) * np.abs(a)).tolist()
            # (a negative mixed intensity, of a twin with a BASF below 0, is written as 0.00, as for HKLF 5 data: docs/findings/twin.md, 0.4.0)
            written, lines = written_indices(refinement, reps)
            scale = k * multiplier
            calculated = np.maximum(intensity, 0.0).tolist()
            measured = (fo.data().as_numpy_array() / scale).tolist()
            sigmas = (fo.sigmas().as_numpy_array() / scale).tolist()
            for hkl, own, count, calc, meas, sig in zip(written, reps, lines.tolist(), calculated, measured, sigmas):
                rows.append(Reflection(hkl, calc, meas, sig, 0.0, 0.0, status, own, count))
    components = getattr(refinement, "twin_components", ())
    if refinement.hklf5 is not None:
        # the header maximum of HKLF 5 data is the square root of the largest mixed intensity, LIST 6 as well as LIST 4
        # (before the extinction correction)
        mixed = np.asarray(refinement.ls.fc_sq.data(), dtype=float)
        if refinement.extinction is not None:
            mixed = mixed / refinement.ls.extinction_multipliers
        magnitudes = [math.sqrt(max(float(mixed.max(initial=0.0)), 0.0))]
    elif components:
        # In the compared general-twin LIST 4 and 6 the header maximum is
        # the square root of the maximum mixed intensity, including LIST 6; the inversion twin has it too (the maximum of
        # |F| over both opposites, which this had for it, is the same only where F(-h) is the conjugate of F(h): a structure
        # with anomalous scattering, or ABIN, has a larger one; docs/findings/sponge-combinations.md, B)
        corrected = np.asarray(refinement.ls.fc_sq.data())
        if refinement.extinction is not None:
            corrected = corrected / refinement.ls.extinction_multipliers
        largest = max(corrected, default=0.0)
        free = getattr(refinement, "free", None)
        if free is not None and free.n_free:
            # (the free reflections have their mixed intensity too: calculated_intensities)
            largest = max(largest, float(calculated_intensities(refinement, free.free, abin=False)[1].max()))
        magnitudes = [math.sqrt(largest)]
    if list_code == 4 and refinement.hklf5 is None and merg_of(refinement) < 2:
        # data that are not merged: MERG 0 keeps the order of the file, MERG 1 sorts each block of the file's order
        # (docs/findings/reflections-weights-0-6.md; SHELXL's order of the measurements of one index under MERG 1 is not found)
        if merg_of(refinement) == 1:
            rows = [r for start in range(0, len(rows), vector_length)
                    for r in sorted(rows[start:start + vector_length], key=lambda r: (r.hkl[2], r.hkl[1], r.hkl[0]))]
    elif refinement.hklf5 is None or list_code in (1, 6):
        if any(r.order is not None for r in rows):
            arguments = ([r.order for r in rows], [r.hkl for r in rows], np.array([r.lines for r in rows]), vector_length)
            tied_rows = rows_under_one_index(*arguments)
            rows = [rows[i] for i in listed_order(*arguments)]
        else:
            rows.sort(key=lambda r: (r.hkl[2], r.hkl[1], r.hkl[0]))
    all_reps = flex.miller_index([r.hkl for r in rows] + [tuple(h) for h in header_only])
    d = miller.set(cs, all_reps, anomalous_flag=True).d_spacings().data()
    d_high = float(min(d)) if len(d) else 0.0
    if getattr(refinement, "twin_law_rows", None) is not None:
        # a general twin: the resolution of the measurements, whatever index a row is written under (the index of a component of a measurement
        # whose first component is absent has another d)
        sets = [observations for observations, _ in _observation_sets(refinement)]
        d_high = float(min(min(observations.d_spacings().data()) for observations in sets if observations.size()))
    if refinement.hklf5 is not None:
        # the resolution is that of the lines, the lines of the components as well as the measurements, without the lines that are
        # systematically absent (an absent observation or component of a group that is kept: shelxl does not count it)
        d_high = float(refinement.hklf5.d_min(present_only=True))
    return Document(
        name=name, title=ins.title, list_code=list_code,
        f_calc_max=float(max(magnitudes, default=0.0)),
        f000=_f000(ins, xs), d_high=d_high,
        symmetry=[format_operator(op) for op in generate_operators(ins.symm, ins.latt)],
        cell=tuple(float(v) for v in xs.unit_cell().parameters()),
        reflections=rows, tied_rows=tied_rows)


__all__ = ["Document", "Reflection", "Operator", "write", "generate_operators",
           "parse_operator", "format_operator", "format_fraction", "representative",
           "phase_degrees", "f000_from_unit", "f000_from_atoms", "atom_contents", "document"]
