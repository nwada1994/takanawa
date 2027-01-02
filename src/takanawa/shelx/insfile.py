"""An .ins/.res file as SHELXL reads it, resolved into plain data.

The records from the lexer are walked once, in file order, keeping the state
SHELXL keeps: SFAC numbering, free variables, PART and RESI, the AFIX in force
and the atom a "U = -T" refers to.  Nothing here depends on cctbx; turning
this into a model to refine is the job of `build`.

Rules (SHELXL manual):
- atom: name sfac x y z [sof [U | U11 U22 U33 U23 U13 U12]]; sof defaults to
  11 (fixed at 1, times the site multiplicity), U to 0.05
- a parameter 10m + p with |p| < 5 is: free p (m = 0), fixed p (m = 1),
  p*fv_m (m > 1), p*(fv_|m| - 1) (m < -1); fv_1 is the scale factor
- U = -T with 0.5 < T < 5: T times Ueq of the previous atom not constrained in
  this way
- sof (and U) on AFIX override the atom's for the atoms of that AFIX; sof on
  PART overrides both
- RESI class number, in either order
"""

from __future__ import annotations

import math
import re
from collections import deque
from dataclasses import dataclass, field

from .. import listing
from . import hfix, lexer

# A fixed coordinate (the 10 + p of a field, step 22c) is printed by SHELXL up to 1.0e-6 away
# from what was written (10.125 -> 10.125001, the largest of the examples listed in
# docs/findings/partly-fixed-coordinates.md; the print is rounded to 1e-6).  2.5e-6 of the cell
# edge (about 0.00004 A in the cells of the comparison inputs) is allowed in the comparison with
# SHELXL (spec §2), and a fixed coordinate of an atom on a special position is accepted when it
# is that close to what the site symmetry gives (the refinement holds the symmetry value; the
# .res keeps what was written).
FIXED_COORDINATE_TOLERANCE = 2.5e-6


@dataclass(frozen=True)
class Coded:
    """One atom parameter as written in the file."""
    written: float

    @property
    def m(self):
        # nearest integer to written/10, ties away from zero (Fortran's NINT), so that
        # |p| <= 5 as SHELXL reads it: 15 -> (2, -5), 25 -> (3, -5), 5 -> (1, -5),
        # -45 -> (-5, 5) (findings R03, D58: sof -45 gives 1.0 with FVAR 5 = 1.2, sof 5 is a
        # fixed -5 and stops with NEGATIVE OCCUPANCY)
        x = self.written / 10
        return int(math.copysign(math.floor(abs(x) + 0.5), x))

    @property
    def p(self):
        return round(self.written - 10 * self.m, 10)

    @property
    def kind(self):
        m = self.m
        if m == 0:
            return "free"
        if m == 1:
            return "fixed"
        if m >= 2:
            return "fv"
        if m <= -2:
            return "fv_minus_1"
        # m = -1 has no documented meaning; iotbx (checked against SHELXL by
        # its author) takes it as a fixed 0
        return "zero"

    @property
    def free_variable(self):
        """SHELXL number of the free variable used, or None."""
        return abs(self.m) if self.kind in ("fv", "fv_minus_1") else None

    def value(self, fvar):
        kind, p = self.kind, self.p
        if kind in ("free", "fixed"):
            return p
        if kind == "zero":
            return 0.0
        if self.free_variable > len(fvar):
            raise IndexError("free variable %d is not defined by FVAR"
                             % self.free_variable)
        fv = fvar[self.free_variable - 1]
        return p * fv if kind == "fv" else p * (fv - 1)

    @property
    def is_riding_u(self):
        """U = -T: T times Ueq of an earlier atom (only for isotropic U)."""
        return self.kind == "free" and -5 < self.p < -0.5


@dataclass
class Atom:
    index: int
    record: lexer.Record
    name: str
    sfac: int                       # 1-based SFAC number
    element: str                    # SFAC label
    site: tuple[Coded, Coded, Coded]
    sof: Coded                      # after AFIX/PART overrides
    sof_from: str                   # 'atom', 'default', 'afix' or 'part'
    u: tuple[Coded, ...]            # 1 (isotropic) or 6: U11 U22 U33 U23 U13 U12
    u_from: str                     # 'atom', 'default' or 'afix'
    part: int = 0
    residue_number: int = 0
    residue_class: str | None = None
    afix: int = 0                   # AFIX mn in force
    afix_group: int | None = None
    u_reference: int | None = None  # atom whose Ueq a U = -T refers to
    generated: bool = False         # a hydrogen atom HFIX made (docs/findings/hfix.md)
    sof_read: Coded | None = None   # the sof as written, where build gave a special position its share
    # (x, y, z) as written, of an atom that EXYZ moved to the place of the first atom of its group (build): SHELXL
    # takes the share of a sof 11 and the count in the cell contents from where an atom is written
    written_at: tuple[float, float, float] | None = None
    # ANIS with a positive nrf (L.S. n nrf): the atom stays isotropic for the first nrf cycles and refine.Refinement gives it
    # the six Uij of its round U after them (docs/findings/rfree.md)
    anis_delayed: bool = False

    @property
    def is_isotropic(self):
        return len(self.u) == 1

    @property
    def is_or_becomes_anisotropic(self):
        """Anisotropic now, or isotropic only until the cycle that ANIS acts in (nrf > 0).  A check that must stop what takanawa
        has not compared for anisotropic atoms asks this, not `is_isotropic`."""
        return not self.is_isotropic or self.anis_delayed

    @property
    def riding_u_factor(self):
        if self.is_isotropic and self.u[0].is_riding_u:
            return -self.u[0].p
        return None

    @property
    def label(self):
        """As SHELXL writes it in a CIF: NAME or NAME_residue."""
        if self.residue_number:
            return "%s_%d" % (self.name, self.residue_number)
        return self.name


def all_coordinates_fixed(atom):
    """True when the input fixes the three coordinates of the atom (10 + x, 10 + y, 10 + z; -1 as iotbx's 0)."""
    return all(code.kind in ("fixed", "zero") for code in atom.site)


def zero_occupancy_fixed(atom, fvar):
    """True when the occupancy of the atom is fixed at 0 (sof 10.0): it scatters nothing (step L-6o)."""
    return atom.sof.kind in ("fixed", "zero") and atom.sof.value(fvar) == 0.0


@dataclass
class AfixGroup:
    mn: int
    record: lexer.Record
    d: float | None
    pivot: int | None               # atom before the AFIX (riding, rotating)
    atoms: list[int] = field(default_factory=list)

    @property
    def m(self):
        return self.mn // 10

    @property
    def n(self):
        return self.mn % 10


class InsError(ValueError):
    def __init__(self, record, message):
        super().__init__("line %d: %s" % (record.first_line, message))
        self.record = record


class ShelxError(InsError):
    """An error that SHELXL gives with its own text and no line number: the text
    is what the terminal and name.lst show (docs/findings/unit.md).  `reading` is
    whether SHELXL gives it while it reads the .ins, before it empties name.fcf (spec
    §3, D-38)."""
    reading = True

    def __init__(self, record, message):
        ValueError.__init__(self, message)
        self.record = record
        self.messages = [message]


class OpenStars(str):
    """A message SHELXL writes as ' ** text' with no closing stars (the lines for a bad
    AFIX group; the line that ends them, TERMINATING BECAUSE ..., has them)."""


class ShelxMessages(ShelxError):
    """Several ' ** ... **' lines in a row, that SHELXL gives after the reading
    (docs/findings/hfix.md): name.fcf is empty by then."""
    reading = False

    def __init__(self, messages, reading=False):
        ShelxError.__init__(self, None, messages[0])
        self.messages = list(messages)
        self.reading = reading


# what SHELXL says for an atom line it cannot read (an undefined SFAC number, too few
# numbers); docs/findings/unit.md
BAD_ATOM = "BAD ATOM OR UNKNOWN INSTRUCTION"


# Fortran-style real numbers only (no 'nan', 'inf', '1_000', ...)
_NUMBER = re.compile(r"^[+-]?(\d+\.?\d*|\.\d+)([EeDd][+-]?\d+)?$")
_EXPONENT = re.compile(r"^[+-]?(?:\d+\.?\d*|\.\d+)[EeDd][+-]?\d+$")


def _reject_exponents(records):
    for record in records:
        if record.kind not in (lexer.INSTRUCTION, lexer.ATOM, lexer.Q_PEAK):
            continue
        if record.kind == lexer.INSTRUCTION and record.keyword in ("TITL", "SYMM", "EQIV"):
            continue
        words = record.words
        if record.keyword == "SFAC":
            # The first field is an element label; the short form contains labels only.
            words = words[1:] if any(is_number(w) for w in words) else []
        for word in words:
            if _EXPONENT.fullmatch(word):
                raise InsError(record, "D/E exponent %r is not allowed" % word)
        if record.kind == lexer.INSTRUCTION and record.keyword == "HKLF":
            break


def is_number(word):
    return _NUMBER.match(word) is not None


def _float(record, word):
    """A number of an instruction or atom; SHELXL says a word that is not one is an atom
    name where there should be none (docs/findings/syntax.md)."""
    if not is_number(word):
        raise ShelxError(record, "ATOM NAMES NOT ALLOWED")
    return float(word.replace("D", "E").replace("d", "e"))


def _floats(record, words):
    return [_float(record, w) for w in words]


@dataclass
class SfacLong:
    """An SFAC line that writes the scattering factor of one element: `SFAC E a1 b1 a2 b2 a3 b3 a4 b4 c f' f" mu r wt`
    (docs/findings/sfac-long.md).  The factor at theta is sum a_i exp(-b_i (sin theta / lambda)^2) + c; f', f'' are the
    dispersion, mu the absorption cross section per atom in barn, r the covalent radius in Angstrom and wt the atomic
    weight."""
    label: str
    a: tuple[float, float, float, float]
    b: tuple[float, float, float, float]
    c: float
    fp: float
    fdp: float
    mu: float
    radius: float
    weight: float

    @property
    def f000(self):
        """The factor at theta = 0: what SHELXL takes as the number of electrons of the element (F(000), RIGU)."""
        return sum(self.a) + self.c


def _sfac_long(ins, record):
    """The entry of an SFAC line that has numbers: a name and 14 numbers.  SHELXL reads the name at any place; takanawa
    reads it at the start (`ins.unsupported` otherwise)."""
    names = [w for w in record.words if not is_number(w)]
    if not names or not (names[0].lstrip("$")[:1].isalpha()):
        raise ShelxError(record, "NO ELEMENT NAME FOR SFAC")
    if len(names) != 1 or len(record.words) != 15:
        raise ShelxError(record, "WRONG NUMBER OF NUMERICAL PARAMETERS")
    name = names[0]
    if name.startswith("$"):
        raise ShelxError(record, "UNKNOWN ELEMENT %s IN SFAC INSTRUCTION" % name.lstrip("$").upper())
    if record.words[0] != name:
        message = "takanawa does not support SFAC with scattering factor coefficients after the first number yet"
        if message not in ins.unsupported:
            ins.unsupported.append(message)
    values = _floats(record, [w for w in record.words if is_number(w)])
    weight = values[13]
    if weight <= 0:
        raise ShelxError(record, "PARAMETER OUT OF RANGE")
    return SfacLong(name, tuple(values[0:8:2]), tuple(values[1:8:2]), values[8], values[9], values[10], values[11],
                    values[12], weight)


@dataclass
class Acta:
    """The ACTA instruction in force (the last one before HKLF; docs/findings/acta.md).  `two_theta_full` is its number, the
    2 theta of the CIF's full data in degrees (None: SHELXL's default); `nohkl` is the word that SHELXL 2025/1 reads and, as
    takanawa does, puts the reflections in the CIF all the same."""
    record: lexer.Record
    two_theta_full: float | None = None
    nohkl: bool = False


@dataclass
class InsFile:
    records: list[lexer.Record]
    title: str = ""
    wavelength: float | None = None
    cell: tuple[float, ...] | None = None
    cell_su: tuple[float, ...] | None = None
    z: float | None = None
    latt: int = 1
    symm: list[str] = field(default_factory=list)
    sfac: list[str] = field(default_factory=list)
    sfac_records: list[lexer.Record] = field(default_factory=list)
    # the SFAC entries that have coefficients, by their position in `sfac` (from 0)
    sfac_long: dict[int, SfacLong] = field(default_factory=dict)
    disp: dict[str, tuple[float, float]] = field(default_factory=dict)
    # the third number of each DISP line (mu, per atom), by the label as written
    disp_mu: dict[str, float] = field(default_factory=dict)
    unit: list[float] = field(default_factory=list)
    fvar: list[float] = field(default_factory=list)
    temperature: float = 20.0
    wght: tuple[float, ...] = (0.1, 0.0, 0.0, 0.0, 0.0, 1 / 3)
    hklf: tuple[float, ...] | None = None
    omit_hkl: list[tuple[int, int, int]] = field(default_factory=list)
    omit_s: float = -2.0
    omit_two_theta: float = 180.0
    merg: int = 2
    # the number of TWST (the last one before HKLF), as the input writes it: the twin component that the reflection
    # statistics count (reflections.twst_selection)
    twst: float | None = None
    shel: tuple[float, float] | None = None
    ls_cycles: int | None = None
    # the ACTA before HKLF: SHELXL reads every ACTA line (its numbers are checked) and the last one counts
    acta: Acta | None = None
    ls_extra: tuple[float, ...] = ()    # the numbers of L.S./CGLS after the cycles: nrf, nextra (docs/findings/lsx-nextra.md)
    anis_atoms: list = field(default_factory=list)      # (atom, its U as written) of the atoms ANIS made anisotropic
    # DAMP damp limse, as the input writes them (the diagonal is multiplied by 1 + damp/1000;
    # SHELXL's defaults when the line is missing: docs/findings/damp.md)
    damp: tuple[float, float] = (0.7, 15.0)
    # the indices of the atoms that OMIT names: they take no part in the structure factors and derivatives (shelx/omit.py)
    omitted: frozenset = frozenset()
    atoms: list[Atom] = field(default_factory=list)
    afix_groups: list[AfixGroup] = field(default_factory=list)
    # the blocks of the BLOC instructions (shelx/bloc.py), None where there is none
    bloc: object = None
    # the groups of atoms that EADP and EXYZ tie (shared.py): tuples of atom indices, the first
    # atom of each group in the file first
    shared_u: list[tuple[int, ...]] = field(default_factory=list)
    shared_sites: list[tuple[int, ...]] = field(default_factory=list)
    # atom index -> (x, y, z) as written, for the atoms of the EXYZ groups
    shared_sites_written: dict[int, tuple[float, float, float]] = field(default_factory=dict)
    # EADP groups with a riding U or a negative free-variable U, and EXYZ groups with fixed or
    # free-variable coordinates, left as they are (shared.py): (keyword, atom indices)
    shared_refused: list[tuple[str, tuple[int, ...]]] = field(default_factory=list)
    residues: dict[int, str | None] = field(default_factory=dict)
    q_peaks: list[lexer.Record] = field(default_factory=list)
    fragments: dict[int, list[lexer.Record]] = field(default_factory=dict)
    after_hklf: list[lexer.Record] = field(default_factory=list)
    # residue number in force at each instruction (by id of the record)
    residue_at: dict[int, int] = field(default_factory=dict)
    # warnings SHELXL gives while it reads (' ** Warning: ... **'), without the stars
    warnings: list[str] = field(default_factory=list)
    # what the input asks for that takanawa does not do (spec §5), found while reading
    unsupported: list[str] = field(default_factory=list)
    # the first riding group that holds an atom other than hydrogen: shelxl stops with it only
    # after it has read the reflections and checked the Ueq dependence (command-line.md §2)
    riding_error: ShelxError | None = None

    def by_keyword(self, *keywords):
        return [r for r in self.records
                if r.kind == lexer.INSTRUCTION and r.keyword in keywords]

    @property
    def nrf(self):
        """The second number of L.S. and CGLS (R_free reflections, 0 when left out)."""
        return self.ls_extra[0] if self.ls_extra else 0.0

    @property
    def nextra(self):
        """The third number of L.S. and CGLS: the number of extra parameters that SHELXL adds to p in GooF, Restrained GooF,
        the su and the next WGHT (0 when left out; a real number, negative values allowed)."""
        return self.ls_extra[1] if len(self.ls_extra) > 1 else 0.0

    @property
    def hklf_format(self):
        return int(self.hklf[0]) if self.hklf else None

    @property
    def hklf_scale(self):
        return self.hklf[1] if self.hklf and len(self.hklf) > 1 else 1.0

    @property
    def hklf_matrix(self):
        """r11 ... r33 of HKLF; with ten numbers on the line r33 is left out and is 1."""
        if self.hklf and len(self.hklf) >= 10:
            return tuple(self.hklf[2:11]) + (1.0,) * (11 - min(len(self.hklf), 11))
        return None

    @property
    def hklf_sigma_scale(self):
        """sm of HKLF (SHELXL takes |sigma sm| for a negative one)."""
        return abs(self.hklf[11]) if self.hklf and len(self.hklf) > 11 else 1.0


_WGHT_DEFAULTS = (0.1, 0.0, 0.0, 0.0, 0.0, 1 / 3)
# the counts of numbers that SHELXL reads on HKLF: N, N s, and from the matrix with r33 left out (10) to the number after m (14)
_HKLF_NUMBERS = (1, 2, 10, 11, 12, 13, 14)

# instructions whose parameters are all numbers, with how many SHELXL takes (fewest, most;
# None: no limit); outside this, ' ** WRONG NUMBER OF NUMERICAL PARAMETERS **'
# (docs/findings/syntax.md).  A su in brackets after a number is one more number, so it
# breaks the count of every instruction here except TEMP, LATT and OMIT h k l.
_NUMBER_COUNTS = {
    "TEMP": (0, None), "LATT": (1, None), "SHEL": (2, 2), "SIZE": (3, 3),
    "DAMP": (0, 2), "MERG": (0, 1), "WGHT": (0, 6), "PART": (0, 2),
    "L.S.": (0, 3), "CGLS": (0, 3), "OMIT": (1, 3), "TWST": (1, 1), "MOVE": (0, None),
}

# MOVE with sign 1 and a translation this small (the sum of |dx|, |dy|, |dz|) does nothing: SHELXL leaves the atoms as they are written
# and does not refuse a free variable reference (docs/findings/move-omit-atoms.md; 0.0000999 does nothing and 0.0001 moves)
_MOVE_SMALL = 1e-4 - 1e-9


def _read_acta(record):
    """The ACTA of a record: `ACTA`, `ACTA 2theta`, `ACTA NOHKL`, `ACTA 2theta NOHKL` and `ACTA NOHKL 2theta`.  As SHELXL
    gives it, a second NOHKL or another word is `ATOM NAMES NOT ALLOWED`, a second number (a su in brackets is one too)
    `WRONG NUMBER OF NUMERICAL PARAMETERS`, and a number below 1 `PARAMETER OUT OF RANGE`."""
    words = list(record.words)
    nohkl = False
    for k, word in enumerate(words):
        if word.upper() == "NOHKL":
            nohkl = True
            del words[k]
            break
    values = _floats(record, words)
    if len(values) > 1:
        raise ShelxError(record, "WRONG NUMBER OF NUMERICAL PARAMETERS")
    if values and values[0] < 1:
        raise ShelxError(record, "PARAMETER OUT OF RANGE")
    return Acta(record, values[0] if values else None, nohkl)


def _numbers_of(record, words):
    """The numbers of an instruction that takes only numbers, checked against
    `_NUMBER_COUNTS`; an instruction that is not in the table is left to its own code."""
    limits = _NUMBER_COUNTS.get(record.keyword)
    if limits is None:
        return None
    if record.keyword == "OMIT" and not all(is_number(w) for w in words):
        return None                 # OMIT atom names: not supported, see policy
    v = _floats(record, words)
    low, high = limits
    if record.keyword == "LATT" and not v:
        raise ShelxError(record, "PARAMETER OUT OF RANGE")
    if len(v) < low or (high is not None and len(v) > high):
        raise ShelxError(record, "WRONG NUMBER OF NUMERICAL PARAMETERS")
    return v


def _check_group_open(ins, state, record):
    """A riding group that has all its atoms stops the next atom line with MISSING AFIX 0,
    whatever else is wrong with the line (an unknown SFAC number, too few values, a name used
    twice) except a word that is not a number (docs/findings/hfix.md §8).  The name is as
    written, in capitals."""
    if state.get("ring_open"):
        # the ring has all its atoms and the AFIX 0 that follows the hydrogen atoms of HFIX is not a line of the input: shelxl stops
        # on the next atom as it does without HFIX (tests/shelxl/test_afix_rings_owner.py, HFIX 43 C6 and C7 without AFIX 0)
        raise ShelxError(record, "MISSING AFIX 0 (OR OTHER AFIX) BEFORE ATOM %-6s" % record.keyword.upper())
    k = state["afix_group"]
    if k is None:
        return
    group = ins.afix_groups[k]
    limit = hfix.H_PER_GROUP.get(group.m) if (
        group.m > 0 and group.n in (0, 1, 2, 3, 4, 7, 8)) else None
    if limit is not None and len(group.atoms) >= limit:
        raise ShelxError(record, "MISSING AFIX 0 (OR OTHER AFIX) BEFORE ATOM %-6s"
                         % record.keyword.upper())


def _move(record, numbers):
    """(dx, dy, dz, sign) of a MOVE (x' = dx + sign x, and so y and z), or None where it moves nothing.  The numbers after the fourth
    are not read; a sign other than 1 or -1 is `PARAMETER OUT OF RANGE`, as SHELXL gives it (manual, MOVE;
    docs/findings/move-omit-atoms.md)."""
    dx, dy, dz, sign = (list(numbers[:4]) + [0.0, 0.0, 0.0, 1.0][len(numbers[:4]):])
    if abs(abs(sign) - 1.0) > 1e-6:
        raise ShelxError(record, "PARAMETER OUT OF RANGE")
    sign = 1.0 if sign > 0 else -1.0
    if sign > 0 and abs(dx) + abs(dy) + abs(dz) < _MOVE_SMALL:
        return None
    return dx, dy, dz, sign


def _moved_site(record, site, move):
    """The coordinates of an atom line under MOVE.  The move acts on the number that is written (10 + p keeps its 10: the fixed value
    p moves), and what comes out is read as it stands: a free coordinate that a MOVE takes to 5 or more is a fixed one (10 + p)
    afterwards, and so SHELXL holds it (docs/findings/move-omit-atoms.md).  A free variable reference in the coordinates cannot
    be moved."""
    if any(c.kind in ("fv", "fv_minus_1") for c in site):
        raise ShelxError(record, "FREE VARIABLE REFERENCE PREVENTS MOVE")
    *shift, sign = move
    out = []
    for c, d in zip(site, shift):
        value = 10 + d + sign * (c.written - 10) if c.kind == "fixed" else d + sign * c.written
        out.append(Coded(round(value, 10)))
    return tuple(out)


def _atom(ins, record, index, state):
    words = record.words
    for word in words:
        if not is_number(word):
            raise ShelxError(record, "ATOM NAMES NOT ALLOWED")
    _check_group_open(ins, state, record)
    if len(words) < 4:
        raise ShelxError(record, BAD_ATOM)
    # the SFAC number is read as a real number: 1.0 is 1, 1.5 is not an atom
    sfac_number = _float(record, words[0])
    if not math.isfinite(sfac_number) or sfac_number != int(sfac_number) \
            or not 1 <= sfac_number <= len(ins.sfac):
        raise ShelxError(record, BAD_ATOM)
    sfac = int(sfac_number)
    values = _floats(record, words[1:])
    if len(values) == 6:
        # One number after Uiso is ignored, as SHELXL does it for every atom (docs/findings/syntax.md): the atom lines
        # of SHELXT end with the peak height, and so does a Q line that was moved before HKLF.
        values = values[:5]
    if len(values) not in (3, 4, 5, 10):
        raise ShelxError(record, BAD_ATOM)
    site = tuple(Coded(v) for v in values[:3])
    # the hydrogen atoms that HFIX makes are put where they belong to the moved parent: MOVE does not move them
    if state["move"] is not None and not getattr(record, "generated", False):
        site = _moved_site(record, site, state["move"])
    sof, sof_from = Coded(11.0), "default"
    if len(values) >= 4:
        sof, sof_from = Coded(values[3]), "atom"
    u, u_from = (Coded(0.05),), "default"
    if len(values) == 5:
        u, u_from = (Coded(values[4]),), "atom"
    elif len(values) == 10:
        u, u_from = tuple(Coded(v) for v in values[4:]), "atom"
    group = state["afix_group"]
    if group is not None:
        overrides = state["afix_overrides"]
        if overrides.get("sof") is not None:
            sof, sof_from = Coded(overrides["sof"]), "afix"
        if overrides.get("u") is not None and len(u) == 1:
            u, u_from = (Coded(overrides["u"]),), "afix"
    if state["part_sof"] is not None:
        sof, sof_from = Coded(state["part_sof"]), "part"
    atom = Atom(
        index=index, record=record, name=record.keyword, sfac=sfac,
        element=ins.sfac[sfac - 1], site=site, sof=sof, sof_from=sof_from,
        u=u, u_from=u_from, part=state["part"],
        residue_number=state["residue"][0], residue_class=state["residue"][1],
        afix=state["afix"], afix_group=group)
    if atom.riding_u_factor is not None:
        if state["u_reference"] is None:
            raise InsError(record, "U = %g but no earlier atom to refer to"
                           % u[0].written)
        atom.u_reference = state["u_reference"]
    else:
        state["u_reference"] = index
    return atom


def read(text, apply_shared=True):
    """The InsFile of `text`.  `apply_shared` False leaves the atoms of EADP and EXYZ groups as
    they are written (shared.apply is not run): a .res that SHELXL wrote gives every atom of a
    group the group's values and the first atom's codes, so the comparison (dev/compare.py) reads
    each atom's own line through it."""
    return resolve(lexer.lex(text), apply_shared=apply_shared)


def fragment_ids(records, skip=()):
    """ids of the records from a FRAG to its FEND, read as resolve reads them: a FRAG inside a FRAG
    does not nest, the first FEND ends the block, and HKLF does not end it.  The FRAG and FEND lines
    are not in it.  Records whose id is in `skip` (those after HKLF) neither start nor are in one."""
    body, inside = set(), False
    for r in records:
        if id(r) in skip:
            continue
        if inside:
            if r.kind == lexer.INSTRUCTION and r.keyword == "FEND":
                inside = False
            else:
                body.add(id(r))
        elif r.kind == lexer.INSTRUCTION and r.keyword == "FRAG":
            inside = True
    return body


def _is_hydrogen(atom):
    return atom.element.upper() in ("H", "D")


def display_name(atom, with_part=True, with_residue=True):
    """The name as SHELXL prints it in its messages about an atom: Cl1 for the atom CL1 of
    element Cl, _2 after it for an atom of the residue 2 (none for the residue 0), and ^a, ^b...
    after that for the atoms of PART 1, 2... (the pivot of an AFIX group as well as the atoms it
    is bonded to).  `MISSING AFIX 0 ... BEFORE ATOM` gives the bare name
    (docs/findings/hfix.md §8)."""
    # a negative PART has no letter here: the messages were seen for the positive ones only
    return listing.display_name(atom.name.upper(), atom.element, atom.residue_number if with_residue else 0,
                                atom.part if with_part and atom.part > 0 else 0)


def _close_group(ins, state, record):
    """The AFIX group in force ends at `record` (the next AFIX, or HKLF).  SHELXL
    reads a riding group (m a hydrogen geometry, n = 3 or 4) that holds an atom other
    than hydrogen as an error (docs/findings/command-line.md §2); the error is kept in
    `ins.riding_error` and raised after the reflections are read (job, build)."""
    k = state["afix_group"]
    if k is None:
        return
    group = ins.afix_groups[k]
    if group.m in hfix.H_PER_GROUP and group.n in (3, 4) and ins.riding_error is None:
        for i in group.atoms:
            if not _is_hydrogen(ins.atoms[i]):
                ins.riding_error = ShelxError(
                    record, "Riding model unsuitable for %s - use DFIX, SADI "
                    "or rigid group instead" % display_name(ins.atoms[i]))
                return


def _check_open_afix(ins, state, record):
    """At HKLF, a riding group (AFIX m with m > 0) that is still open with no atoms is
    an error; a group with m = 0, or one closed by AFIX 0, is not
    (docs/findings/command-line.md §2)."""
    k = state["afix_group"]
    if k is not None and not ins.afix_groups[k].atoms and ins.afix_groups[k].m > 0:
        raise ShelxError(record, "INCOMPLETE AFIX   GROUP")


def _drop_empty_afix_groups(ins):
    """The groups that ended with no atoms are not groups (SHELXL does not stop for
    them); the atoms keep their group by its new number."""
    kept = [g for g in ins.afix_groups if g.atoms]
    if len(kept) == len(ins.afix_groups):
        return
    new_number = {}
    for old, g in enumerate(ins.afix_groups):
        if g.atoms:
            new_number[old] = len(new_number)
    for atom in ins.atoms:
        if atom.afix_group is not None:
            atom.afix_group = new_number[atom.afix_group]
    ins.afix_groups = kept


def _check_free_variables(ins):
    n = len(ins.fvar)
    for atom in ins.atoms:
        for c in atom.site + (atom.sof,) + atom.u:
            if c.free_variable is not None and c.free_variable > n:
                raise InsError(atom.record, "free variable %d used but FVAR has "
                               "%d values" % (c.free_variable, n))


def _make_anisotropic(ins, atom):
    """ANIS: an isotropic atom gets the six Uij of a round atom (hfix.iso_to_cif_u), free
    whether its U was free, fixed (10.04) or tied to a free variable (21.0): SHELXL writes
    them all as free values (docs/findings/anis.md)."""
    u = atom.u[0]
    if atom.riding_u_factor is not None:
        return
    if ins.cell is None:
        raise ShelxError(atom.record, "CELL MISSING")
    values = hfix.iso_to_cif_u(u.value(ins.fvar), ins.cell)
    ins.anis_atoms.append((atom, atom.u))
    atom.u = tuple(Coded(v) for v in values)


def _hydrogen_sfac(ins):
    for number, label in enumerate(ins.sfac, 1):
        if label.upper() == "H":
            return number
    raise ShelxError(None, "H SFAC REQUIRED FOR HFIX")


def _apply_rules(ins, state, atom):
    """ANIS and HFIX instructions that name `atom`, the atom just read.  Returns the
    lines HFIX puts after it (none, or AFIX, the hydrogen atoms and AFIX 0).

    ANIS (docs/findings/anis.md): the names of every ANIS stay in force; the count of
    the latest ANIS that has one (n, or all for ANIS alone) is the number of isotropic
    atoms to convert next, and the atoms converted by name use it up as well."""
    hydrogen = _is_hydrogen(atom)
    lines = []
    handled = False
    named = False
    for rule in state["rules"]:
        if rule.record.keyword == "ANIS":
            if hydrogen:
                _anis_hydrogen_unsupported(ins, rule, atom)
                continue
            if id(atom.record) in rule.named:
                named = True
            continue
        if hydrogen:
            continue
        if not rule.hit(atom.name, atom.element, atom.residue_number,
                        atom.residue_class) or handled:
            continue
        handled = True                  # only the first HFIX that names an atom counts
        if rule.m in hfix.H_PER_GROUP:
            used = state["names"].setdefault(atom.residue_number, set())
            lines = hfix.hydrogen_lines(rule, atom.name, _hydrogen_sfac(ins),
                                        atom.sof.written, used)
    if not hydrogen and atom.is_isotropic and (named or state["anis_count"] > 0):
        _make_anisotropic(ins, atom)
        state["anis_count"] = max(state["anis_count"] - 1, 0)
    return lines


def _atoms_in_order(records):
    """hfix.Located for every atom line before HKLF, in order: ANIS finds the atoms its names
    stand for in this list, wherever they are in the file.  The lines of a FRAG ... FEND are not
    atoms (spec §5), so they are skipped here as `resolve` skips them."""
    out, residue, sfac = [], (0, None), []
    fragment = False
    for r in records:
        if fragment:
            if r.kind == lexer.INSTRUCTION and r.keyword == "FEND":
                fragment = False
            continue
        if r.kind != lexer.INSTRUCTION and r.kind != lexer.ATOM:
            continue
        if r.kind == lexer.INSTRUCTION and r.keyword == "FRAG":
            fragment = True
        elif r.kind == lexer.INSTRUCTION and r.keyword == "RESI":
            residue = _residue_of(r.words)
        elif r.kind == lexer.INSTRUCTION and r.keyword == "SFAC":
            sfac.extend(w for w in r.words if not is_number(w))
        elif r.kind == lexer.INSTRUCTION and r.keyword == "HKLF":
            break
        elif r.kind == lexer.ATOM:
            try:
                number = _float(r, r.words[0])
                element = sfac[int(number) - 1] if (math.isfinite(number)
                    and number == int(number) and 1 <= number <= len(sfac)) else ""
            except (ValueError, IndexError, ShelxError):
                element = ""
            if element.upper() not in ("H", "D"):
                out.append(hfix.Located(id(r), r.keyword.upper(), element, *residue))
    return out


def _residue_of(words):
    """(number, class) of the words of a RESI instruction, in either order."""
    number, cls = 0, None
    for w in words[:2]:
        if is_number(w):
            number = int(float(w))
        else:
            cls = w.upper()
    return number, cls


def _anis_hydrogen_unsupported(ins, rule, atom):
    """ANIS $H names the hydrogen atoms by their element: takanawa does not make them
    anisotropic (spec §5), whether they come before the instruction or after it."""
    if any(token.startswith("$") and token[1:].split("_")[0].upper() == atom.element.upper()
           and hfix.covers(rule, atom.residue_number, atom.residue_class)
           for token in rule.tokens):
        message = "ANIS for hydrogen atoms ($H) is not supported (line %d)" % rule.record.first_line
        if message not in ins.unsupported:
            ins.unsupported.append(message)


def _no_match_warnings(ins, state):
    for rule in state["all_rules"]:
        n = len(rule.unmatched())
        if n:
            ins.warnings.append("Warning: no match for %d atoms in %s"
                                % (n, rule.record.keyword))


def resolve(records, apply_shared=True):
    _reject_exponents(records)
    out = []
    ins = InsFile(records=out)
    state = {
        "part": 0, "part_sof": None, "residue": (0, None),
        "afix": 0, "afix_group": None, "afix_overrides": {}, "rigid_overrides": {},
        "open_rigid": None, "u_reference": None,
        "rules": [], "all_rules": [], "names": {}, "anis_count": 0, "move": None,
    }
    unit = {"seen": False, "checked": False}
    scan = _atoms_in_order(records)

    def check_unit(record):
        """shelxl checks UNIT when it reads the first atom or the first L.S. or CGLS,
        whichever comes first: that it is there, then that it has one number per SFAC
        entry (docs/findings/unit.md)."""
        if unit["checked"]:
            return
        unit["checked"] = True
        if not unit["seen"]:
            raise ShelxError(record, "UNIT MISSING")
        if len(ins.unit) != len(ins.sfac):
            raise ShelxError(record, "WRONG NUMBER OF NUMERICAL PARAMETERS")

    seen_atom_keys = {}
    fragment = None
    after_hklf = False
    queue = deque(records)

    while queue:
        record = queue.popleft()
        out.append(record)
        if record.kind in (lexer.COMMENT, lexer.AFTER_END):
            continue
        if after_hklf:
            # HKLF must be the last instruction before END
            if record.keyword != "END":
                ins.after_hklf.append(record)
            continue
        if fragment is not None:
            # FRAG ... FEND: coordinates of a fragment to fit, not atoms
            if record.kind == lexer.INSTRUCTION and record.keyword == "FEND":
                fragment = None
            else:
                ins.fragments[fragment].append(record)
            continue
        if record.kind == lexer.Q_PEAK:
            ins.q_peaks.append(record)
        if record.kind in (lexer.ATOM, lexer.Q_PEAK):
            check_unit(record)
            atom = _atom(ins, record, len(ins.atoms), state)
            # shelxl: one atom of a name in each PART n or -n of a residue, and no other beside one in PART 0
            parts = seen_atom_keys.setdefault((atom.name.upper(), atom.residue_number), set())
            part = abs(atom.part)
            if part in parts or (parts and (part == 0 or 0 in parts)):
                raise ShelxError(record, "DUPLICATE ATOM %s IN RESIDUE %d %s PART NUMBER %d"
                                 % (atom.name.upper(), atom.residue_number, "WITH" if part in parts else "HAS", part if part in parts else 0))
            parts.add(part)
            atom.generated = getattr(record, "generated", False)
            if atom.afix_group is not None:
                ins.afix_groups[atom.afix_group].atoms.append(atom.index)
            ins.atoms.append(atom)
            state["names"].setdefault(atom.residue_number, set()).add(atom.name.upper())
            lines = _apply_rules(ins, state, atom) if state["rules"] or state[
                "anis_count"] else []
            if lines:
                # the hydrogen atoms HFIX makes follow the atom, as if they were typed there.  In a ring that AFIX 5n or 6n
                # (n = 6, 9) fits they go between its atoms, and shelxl continues the ring after them with AFIX 5n+5 or 6n+5
                # (the .res of a ring with HFIX 43 reads AFIX 66, C1, C2, AFIX 43, H2, AFIX 65, C3 ...), until the ring has
                # all its atoms
                k = atom.afix_group
                if k is not None:
                    ring = ins.afix_groups[k]
                    # (and the AFIX 6 and 9 with m = 0, a rigid group of the atoms up to the next AFIX line of the input, which shelxl
                    # also keeps rigid after the hydrogen atoms of HFIX: the .res of takanawa writes AFIX 69 and 59 as AFIX 9)
                    if (((ring.m in (5, 6) and len(ring.atoms) < ring.m) or ring.m == 0) and ring.n in (6, 9)
                            and lines[-1].split()[:1] == ["AFIX"] and float(lines[-1].split()[1]) == 0):
                        lines = lines[:-1] + ["AFIX %d" % (ring.mn // 10 * 10 + 5)]
                    elif (ring.m in (5, 6) and ring.n in (6, 9) and len(ring.atoms) == ring.m
                            and lines[-1].split()[:1] == ["AFIX"] and float(lines[-1].split()[1]) == 0):
                        state["ring_closed_by_hfix"] = True
                made = lexer.lex("\n".join(lines) + "\n")
                for r in made:
                    r.first_line = record.first_line
                    r.generated = True
                queue.extendleft(reversed(made))
            continue
        if record.kind != lexer.INSTRUCTION:
            continue
        kw, words = record.keyword, record.words
        ins.residue_at[id(record)] = state["residue"][0]
        numbers = _numbers_of(record, words)
        if kw == "FRAG":
            fragment = int(_float(record, words[0])) if words else 17
            ins.fragments[fragment] = []
        elif kw == "TITL":
            ins.title = record.rest
        elif kw == "CELL":
            v = _floats(record, words)
            if len(v) != 7:
                raise ShelxError(record, "BAD CELL")
            ins.wavelength, ins.cell = v[0], tuple(v[1:7])
        elif kw == "ZERR":
            v = _floats(record, words)
            if len(v) > 7:
                raise ShelxError(record, "WRONG NUMBER OF NUMERICAL PARAMETERS")
            ins.z, ins.cell_su = v[0], tuple(v[1:7])
        elif kw == "LATT":
            ins.latt = int(numbers[0])
        elif kw == "SYMM":
            ins.symm.append(record.rest)
        elif kw == "SFAC":
            if any(is_number(w) for w in words):
                entry = _sfac_long(ins, record)     # long form: name + coefficients
                ins.sfac_long[len(ins.sfac)] = entry
                ins.sfac.append(entry.label)
            else:
                ins.sfac.extend(w.lstrip("$") for w in words)
            ins.sfac_records.append(record)
        elif kw == "DISP":
            # exactly f', f'' and mu: SHELXL rejects 2 or 4 numbers
            # (docs/findings/command-line.md)
            if len(words) != 4:
                raise ShelxError(record, "WRONG NUMBER OF NUMERICAL PARAMETERS")
            v = _floats(record, words[1:4])
            ins.disp[words[0].lstrip("$")] = (v[0], v[1])
            ins.disp_mu[words[0].lstrip("$")] = v[2]
        elif kw == "UNIT":
            if unit["seen"]:
                raise ShelxError(record, "REPEATED UNIT   INSTRUCTION")
            unit["seen"] = True
            ins.unit = _floats(record, words)
        elif kw == "FVAR":
            ins.fvar.extend(_floats(record, words))
        elif kw == "TEMP":
            if ins.atoms:
                raise ShelxError(record, "TEMP MUST PRECEDE ALL ATOMS")
            if numbers:
                ins.temperature = numbers[0]
        elif kw == "WGHT":
            v = numbers
            ins.wght = tuple(v) + _WGHT_DEFAULTS[len(v):]
        elif kw == "HKLF":
            check_unit(record)
            _close_group(ins, state, record)
            _check_open_afix(ins, state, record)
            ins.hklf = tuple(_floats(record, words))
            if ins.hklf and len(ins.hklf) not in _HKLF_NUMBERS:
                raise ShelxError(record, "WRONG NUMBER OF NUMERICAL PARAMETERS")
            after_hklf = True
        elif kw == "OMIT":
            if numbers is not None:
                v = numbers
                if len(v) == 3:
                    ins.omit_hkl.append(tuple(int(x) for x in v))
                elif len(v) <= 2:
                    if v:
                        ins.omit_s = v[0]
                    if len(v) > 1:
                        ins.omit_two_theta = v[1]
        elif kw == "MOVE":
            state["move"] = _move(record, numbers)
        elif kw == "MERG":
            if numbers:
                ins.merg = int(numbers[0])
        elif kw == "TWST":
            # SHELXL looks for UNIT here as it does at the first atom and the first L.S. (UNIT MISSING, T-2, docs/findings/
            # hklf5-abin-twst.md); the number is read like the other numbers of instructions (one number: bare TWST, two
            # numbers, and a su in brackets are `WRONG NUMBER OF NUMERICAL PARAMETERS`, a word is `ATOM NAMES NOT ALLOWED`)
            check_unit(record)
            ins.twst = numbers[0]
        elif kw == "SHEL":
            # the two numbers are the limits in either order (SHEL 0.9 999 is SHEL 999 0.9, docs/findings/cif-inputs.md): kept as
            # (low resolution, high resolution), d in Angstrom
            ins.shel = (max(numbers), min(numbers))
        elif kw == "ACTA":
            # read like TWST: UNIT must be there (`UNIT MISSING`), a number is the 2 theta of the full data of the CIF
            # (at least 1), the word NOHKL once; only the last ACTA counts
            check_unit(record)
            ins.acta = _read_acta(record)
        elif kw in ("L.S.", "CGLS"):
            check_unit(record)
            # the last line decides all its numbers: one that leaves a number out has SHELXL's default for it (0), as the nrf of
            # `L.S. 4 -10` followed by `L.S. 5` is 0, and a bare `L.S.` is `L.S. 0 0 0` (docs/findings/rfree.md, section 1.9)
            v = numbers
            ins.ls_cycles = int(v[0]) if v else 0
            ins.ls_extra = tuple(v[1:])
        elif kw == "DAMP":
            # a number left out is SHELXL's default for it: damp 0.7, limse 15 (damp.md)
            v = numbers
            ins.damp = (v[0] if v else 0.7, v[1] if len(v) > 1 else 15.0)
        elif kw == "PART":
            v = numbers
            state["part"] = int(v[0]) if v else 0
            state["part_sof"] = v[1] if len(v) > 1 else None
        elif kw == "RESI":
            number, cls = _residue_of(words)
            state["residue"] = (number, cls)
            ins.residues[number] = cls
            ins.residue_at[id(record)] = number
        elif kw == "HFIX":
            if ins.atoms:
                raise ShelxError(record, "HFIX MUST PRECEDE ALL ATOMS IN .INS FILE")
            try:
                rule = hfix.parse_hfix(record, state["residue"][0])
            except hfix.HfixError as e:
                raise ShelxError(record, str(e)) from None
            if ins.sfac:
                _hydrogen_sfac(ins)         # SHELXL asks for H in SFAC for any HFIX, HFIX 0 too
            try:
                _, not_found = hfix.resolve_names(rule, scan)
                hfix.close_hfix_ranges(rule, not_found)
            except hfix.HfixError as e:
                raise ShelxError(record, str(e)) from None
            state["rules"].append(rule)
            state["all_rules"].append(rule)
        elif kw == "ANIS":
            try:
                rule = hfix.parse_anis(record, state["residue"][0])
                # SHELXL finds the atoms the names stand for when it reads the instruction,
                # wherever they are in the file (docs/findings/anis.md)
                rule.named, rule.not_found = hfix.resolve_names(rule, scan)
            except hfix.HfixError as e:
                raise ShelxError(record, str(e)) from None
            state["anis_count"] = math.inf if rule.everything else rule.count
            if rule.specs:
                state["rules"].append(rule)
                state["all_rules"].append(rule)
                # SHELXL names atoms that were read before the instruction as well
                for earlier in ins.atoms:
                    if _is_hydrogen(earlier):
                        _anis_hydrogen_unsupported(ins, rule, earlier)
                    elif id(earlier.record) in rule.named and earlier.is_isotropic:
                        _make_anisotropic(ins, earlier)
        elif kw == "AFIX":
            v = _floats(record, words)
            mn = int(v[0]) if v else 0
            m, n = divmod(mn, 10)
            if getattr(record, "generated", False):
                if mn == 0 and state.get("ring_closed_by_hfix"):
                    state["ring_closed_by_hfix"], state["ring_open"] = False, True
            else:
                state["ring_open"] = False      # an AFIX line of the input: the ring is closed, or another group begins
            if n != 5:
                _close_group(ins, state, record)
            state["afix"] = mn
            # sof and U on AFIX apply until the next AFIX instruction
            state["afix_overrides"] = {"sof": v[2] if len(v) > 2 else None,
                                       "u": v[3] if len(v) > 3 else None}
            if n == 5 and state["open_rigid"] is not None:
                if getattr(record, "generated", False):
                    # the AFIX 5n or 6n that HFIX puts after its hydrogen atoms in a ring is not a line of the input: the ring
                    # goes on with the sof and U of the last AFIX line that the input has for it (shelxl: AFIX 66 0 21 0.07
                    # with atoms written 11, HFIX 43; the atoms after a hydrogen atom that the file has itself, with AFIX 43
                    # and AFIX 65 lines, take their own, or those of the AFIX 65 line, and keep them after a HFIX)
                    state["afix_overrides"] = state["rigid_overrides"][state["open_rigid"]]
                else:
                    state["rigid_overrides"][state["open_rigid"]] = state["afix_overrides"]
            if n == 5:
                # dependent atoms of the rigid group that riding (n=3,4) or
                # rotating (n=7,8) atoms interrupted, e.g. AFIX 35 for the H
                # of a rigid methyl group
                if state["open_rigid"] is None:
                    raise InsError(record, "AFIX %d outside a rigid group" % mn)
                state["afix_group"] = state["open_rigid"]
                continue
            state["afix_group"] = None
            if n not in (3, 4, 7, 8):
                state["open_rigid"] = None
            if mn == 0:
                continue
            d = v[1] if len(v) > 1 and v[1] > 0 else None    # d[#]: 0 = default
            group = AfixGroup(mn=mn, record=record, d=d,
                              pivot=len(ins.atoms) - 1 if ins.atoms else None)
            ins.afix_groups.append(group)
            state["afix_group"] = len(ins.afix_groups) - 1
            if n in (6, 9):
                state["open_rigid"] = state["afix_group"]
                state["rigid_overrides"][state["open_rigid"]] = state["afix_overrides"]
    _drop_empty_afix_groups(ins)
    _check_free_variables(ins)
    _no_match_warnings(ins, state)
    from . import omit
    ins.omitted = omit.read(ins)
    if ins.nrf > 0:
        # L.S. n nrf with nrf > 0: ANIS acts only after nrf cycles (docs/findings/rfree.md); until then the atoms are
        # isotropic as written, and refine.Refinement makes them anisotropic then (anis_delayed)
        for atom, written in ins.anis_atoms:
            atom.anis_delayed, atom.u = True, written
    if apply_shared:
        from . import shared
        shared.apply(ins)
    if ins.by_keyword("BLOC"):
        from . import bloc
        ins.bloc = bloc.read(ins)
    return ins


def residues_of(ins, record):
    """Residue numbers an instruction applies to: its suffix (number, class
    or '*') or else the residue in force where it stands."""
    suffix = record.suffix
    if suffix is None:
        return [ins.residue_at.get(id(record), 0)]
    if suffix.isdigit():
        return [int(suffix)]
    if suffix == "*":
        return sorted({atom.residue_number for atom in ins.atoms})
    return sorted(n for n, cls in ins.residues.items() if cls == suffix.upper())


def expand_ranges(ins, words, residue):
    """Words with 'A > B' / 'A < B' replaced by A, the non-hydrogen atoms in
    between in file order (forwards / backwards) and B (manual, SAME)."""
    in_residue = [a for a in ins.atoms if a.residue_number == residue]
    position = {}
    for k, atom in enumerate(in_residue):
        position.setdefault(atom.name.upper(), k)
    out = []
    i = 0
    while i < len(words):
        word = words[i]
        if word in (">", "<") and out and i + 1 < len(words):
            a = position.get(out[-1].split("_")[0].upper())
            b = position.get(words[i + 1].split("_")[0].upper())
            if a is not None and b is not None:
                step = 1 if word == ">" else -1
                out.extend(atom.name for atom in
                           (in_residue[k] for k in range(a + step, b, step))
                           if not _is_hydrogen(atom))
            i += 1
            continue
        out.append(word)
        i += 1
    return out


def named_atoms(ins, record, residue, written_numbers=True):
    """Indices of the atoms an instruction names in `residue` (ranges
    expanded; '_n' on a name picks residue n unless not `written_numbers`;
    elements and numbers skipped)."""
    by_name = {}
    for atom in ins.atoms:
        by_name.setdefault((atom.residue_number, atom.name.upper()), []).append(atom.index)
    found = []
    for word in expand_ranges(ins, record.words, residue):
        if is_number(word) or word.startswith("$") or not word[:1].isalpha() \
                or word.upper() == "LAST":
            continue
        base, *parts = word.split("_")
        res = residue
        for part in parts:
            if part.isdigit() and written_numbers:
                res = int(part)
            elif part in ("+", "-"):
                res = residue + (1 if part == "+" else -1)
        found.extend(by_name.get((res, base.upper()), []))
    return found
