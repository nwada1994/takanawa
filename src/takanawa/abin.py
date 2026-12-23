"""ABIN: the structure factors A + iB of a part of the structure that is not in the model (name.fab).

`ABIN` (alone, or with the numbers that mean the same: `ABIN 1`, `ABIN 1 1`, `ABIN -1`, `ABIN 1 0`) adds, to the structure
factor of every reflection, the A + iB that the file name.fab gives for it, before the scale: Fc^2 = k^2 |F + A + iB|^2
(spec §5, D-130; docs/findings/hklf5-abin-twst.md, 3.9 and the section of T-3).  `ABIN 0` does not use the file.

The file is read as shelxl reads it: lines of the five numbers h k l A B (a fixed layout or numbers separated by blanks, tabs
or commas, a D or E exponent), the reading ends at the line whose h, k and l are 0 (or at the end of the file); the numbers
are taken five at a time, and what follows the fifth on a line is left out.  The index of a line may be any index of the class
of the data (the opposite one too); how A and B are carried to the other indices of the class, and which index of the class
they are anchored at (the one name.fcf shows), is `PartialFactors`' own rule.  A class that the file has twice has the values
of its last line.

HKLF 5 data take A + iB for every line of a group, the components too, at the index written on the line (docs/findings/hklf5-abin-twst.md,
`ABIN and HKLF 5`): `at(indices, lines=True)`.  A systematically absent index has F = 0, takes no A + iB and needs no line.

A group with its centre at the origin and a group with no centre are read (docs/findings/hklf5-abin-twst.md, T-3, `ABIN and HKLF 5`,
and docs/findings/sponge-combinations.md, B); one with a centre away from the origin (I4(1)/a and P4/n of the first setting) was
not compared.  shelxl carries a line at the index g to another index h of its class by one operation of a list, the same in
every group: the identity and the SYMM lines of the .ins in the order they are written, each followed by its product with the
inversion (the Friedel opposite; in a group with no centre it is not an operation of the group).  The last operation of the
list that takes g to h is the one used; the value at h is the line moved by the phase of its translation, and the conjugate of that when
the operation is the product with the inversion (the Friedel law of a density).  Of the lines of a class (a class and its Friedel
opposite are one here) the last counts.  The order of the SYMM lines matters where a proper operation and one with the inversion both
take g to h (the zones whose indices a proper operation carries to their opposites).
"""

from __future__ import annotations

import hashlib
import re

import numpy as np
from cctbx import miller, sgtbx
from cctbx.array_family import flex


class FabError(ValueError):
    """A line of name.fab that takanawa does not read (shelxl stops at those with no message of its own)."""


_SEPARATORS = re.compile(r"[\s,]+")
_ZERO_LINE = (0, 0, 0)


def _number(word, line_number):
    try:
        value = float(word.replace("D", "E").replace("d", "e"))
    except ValueError:
        raise FabError("name.fab line %d: %r is not a number" % (line_number, word)) from None
    if not np.isfinite(value):
        raise FabError("name.fab line %d: %r is not a finite number" % (line_number, word))
    return value


def _index(word, line_number):
    value = _number(word, line_number)
    if value != int(value):
        raise FabError("name.fab line %d: the index %s is not an integer (not verified)" % (line_number, word))
    return int(value)


def read(text):
    """(indices, values) of the lines of name.fab: an integer array (n, 3) and the complex A + iB (n,), in the order of the
    file, up to the line of h = k = l = 0.

    shelxl's list-directed reading takes five numbers for each line: a line with fewer takes the rest from the next lines
    (the numbers after the first on that line are dropped), numbers beyond the fifth are left out, blank lines do not count, and
    an end of file in the middle of a line ends the reading (docs/findings/hklf5-abin-twst.md, T-3 section)."""
    rows = []
    values = []
    pending = []                    # the numbers of the record being read, with the line each is in
    for number, line in enumerate(text.splitlines(), 1):
        words = [w for w in _SEPARATORS.split(line.strip()) if w]
        for word in words:
            pending.append((word, number))
            if len(pending) == 5:
                break               # what follows the fifth number of a record is left out
        if len(pending) < 5:
            continue                # the record goes on in the next line
        h = tuple(_index(word, n) for word, n in pending[:3])
        if h == _ZERO_LINE:
            break
        a, b = (_number(word, n) for word, n in pending[3:])
        rows.append(h)
        values.append(complex(a, b))
        pending = []
    if not rows:
        return np.zeros((0, 3), dtype=np.int64), np.zeros(0, dtype=complex)
    return np.array(rows, dtype=np.int64), np.array(values, dtype=complex)


_BASE = 1 << 20     # for ordering the indices by (l, k, h): |index| < 2**19


def _order_key(indices):
    """A number for each index that orders the indices by (l, k, h), as `reflections.representative` does."""
    return (indices[:, 2] * _BASE + indices[:, 1]) * _BASE + indices[:, 0]


def _operations(group, symm):
    """[(R, t)]: the rotation parts (integer 3x3 arrays) and the translations of the identity and the SYMM lines of the .ins in the order
    they are written (`symm`, the strings of the lines).  The lattice centring is left out: it changes no index.  A list that does not
    give every rotation of the group (shelxl stops at it) is refused; without `symm` only a group of the identity alone is read (the
    order of the lines is what decides which operation shelxl takes)."""
    ops = [sgtbx.rt_mx("x,y,z")]
    if symm is None:
        if len(list(group.smx())) > 1:
            raise ValueError("PartialFactors needs the SYMM lines of the .ins, in the order they are written")
    else:
        ops += [sgtbx.rt_mx("".join(str(line).split()).rstrip(",")) for line in symm]
    rotations = [(np.array(op.r().num(), dtype=np.int64).reshape(3, 3) // op.r().den(), np.array(op.t().num(), dtype=float) / op.t().den())
                 for op in ops]
    given = {tuple(r.ravel()) for r, _ in rotations} | {tuple(-r.ravel()) for r, _ in rotations}
    wanted = {tuple((np.array(op.r().num(), dtype=np.int64) // op.r().den()).ravel()) for op in group.smx()}
    if not wanted <= given:
        raise FabError("the SYMM lines of the .ins do not give every operation of the space group: not read (SHELXL stops at such a list)")
    return rotations


class PartialFactors:
    """A + iB of the classes of the data, from the lines of a name.fab for `crystal_symmetry` (the centre of symmetry, if there is one, at the
    origin).

    shelxl carries the A + iB of a line at the index g to another index h of its class by one operation of a list (docs/findings/
    hklf5-abin-twst.md, T-3 and `ABIN and HKLF 5`; the lines of COD 2023116 and 2023343 have B different from 0, where the Friedel law and the
    inversion of the group give different values): the identity and the SYMM lines of the .ins in the order they are written (`symm`), each
    followed by its product with the inversion, **the last that takes g to h**.  The value at h is the line moved by the phase of the
    translation of that operation, **and the complex conjugate of that when the operation is the product with the inversion** (the Friedel
    law of a density, which the inversion of a group with a centre does not give where B is not 0; a group with no centre has no such
    operation, and a Friedel pair is carried by it alone).  Where a proper operation and one with the inversion both take g to h (g and h in
    a zone whose indices a proper operation carries to their opposites: h0l of P2(1)/c, C2/c and P2(1), hk0 of Pbca and P4) the one later in the
    list decides, whatever the group.  A class and its Friedel opposite are one class here, and of the lines of a class the last counts.
    - HKLF 5 data take A + iB at the index written on each line (`at(indices, lines=True)`): the line of the file carried to that
      index;
    - HKLF 4 data: the reflection is at the representative index r of its class (the index that name.fcf shows: the largest (l, k, h) of the
      indices of the class: of the equivalents of the index and, in a group with a centre, of their opposites too, `reflections.representative`)
      and takes A + iB there as above; the index of the data (cctbx's asymmetric unit) has that of r moved by the group's operations
      **without a conjugate**: F at it is that of r by the same operations, so |F + A + iB| is the same at every index of the class.
    `at(indices)` gives A + iB at any miller indices (the class of an index with no line has none: `missing`).

    The inverted structure (the classical Flack x, absolute_structure.py; the second component of an inversion twin, native_rows.abin_lines
    and fcf.py) is F(-h) + the conjugate of A + iB **at h**, not `at(-h)`: the two are the same where B comes from a density with no f'', and
    differ where the part has f'' (docs/findings/hklf5-abin-twst.md, `ABIN and HKLF 5`, 3.1 and 3.2)."""

    CACHE = 6               # the index lists whose lookups are kept (the data, the .fcf, the map: a few)

    def __init__(self, indices, values, crystal_symmetry, symm=None):
        """`symm`: the SYMM operators of the .ins as written, in the order of the file (the identity is first, the lattice centring
        and the centre of the LATT are not in them); the order decides which operation shelxl takes."""
        group = crystal_symmetry.space_group()
        # a group with a centre that is not at the origin (I41/a:1, P4/n:1) was not compared; a group with no centre is
        # (sponge-combinations.md, B)
        self.centric = bool(group.is_centric())
        if self.centric and not group.is_origin_centric():
            raise FabError("ABIN with a space group whose centre of symmetry is not at the origin is not verified")
        self.crystal_symmetry = crystal_symmetry
        self.n_lines = len(values)
        self._operations = _operations(group, symm)
        self._images = {}
        self._lines = {}                    # representative index of the class and its opposite -> (the index of its last line, the line)
        if len(values):
            indices = np.asarray(indices, dtype=np.int64).reshape(-1, 3)
            for h, key, value in zip(indices, self._representatives(indices, True), values):
                self._lines[tuple(int(v) for v in key)] = (h, value)

    def _representatives(self, indices, opposites):
        """The representative index of each of `indices` (n, 3): the largest (l, k, h) of the images of the index by the rotation parts of
        the SYMM lines and, with `opposites`, by their products with the inversion."""
        indices = np.asarray(indices, dtype=np.int64).reshape(-1, 3)
        best = indices.copy()
        best_key = _order_key(best)
        for rotation, _ in self._operations:
            for image in ((indices @ rotation, -(indices @ rotation)) if opposites else (indices @ rotation,)):
                key = _order_key(image)
                better = key > best_key
                best[better] = image[better]
                best_key[better] = key[better]
        return best

    def _of_class(self, indices):
        """(classes, representatives, anchors, values, has_line) of `indices`: the representative index of the class of each (with its
        opposite) and the one of the merged data of HKLF 4 (the opposite counts in a group with a centre only), the index and the value of the
        line that the class has (anchor 0 and value 0 where it has none); kept for the last few lists of indices."""
        indices = np.ascontiguousarray(np.asarray(indices, dtype=np.int64).reshape(-1, 3))
        token = (len(indices), hashlib.blake2b(indices.tobytes(), digest_size=16).digest())
        if token not in self._images:
            if len(self._images) >= self.CACHE:
                self._images.pop(next(iter(self._images)))
            classes = self._representatives(indices, True)
            lines = [self._lines.get(tuple(int(v) for v in r)) for r in classes]
            has = np.array([line is not None for line in lines], dtype=bool)
            anchors = np.array([line[0] if line is not None else (0, 0, 0) for line in lines], dtype=np.int64).reshape(-1, 3)
            values = np.array([line[1] if line is not None else 0j for line in lines], dtype=complex)
            reps = classes if self.centric else self._representatives(indices, False)
            self._images[token] = (classes, reps, anchors, values, has)
        return self._images[token]

    def _carry(self, anchors, targets, proper_first=False):
        """(phase, product): what carries the value at each of `anchors` (n, 3) to the index in `targets`: the phase of the translation of
        the last operation of the list that takes the one to the other, exp(-2 pi i g.t) of the written line (F(gR) = F(g) exp(-2 pi i g.t)),
        and whether that operation is the product with the inversion (the conjugate of the value with the phase follows for a line).
        `proper_first`: the last operation that is a written line, if one takes the anchor there (the move of a merged reflection from
        the representative index to the index of the data takes no conjugate), the product with the inversion if none does."""
        n = len(anchors)
        used = np.full(n, -1)
        product = np.zeros(n, dtype=bool)
        last_proper = np.full(n, -1)
        for k, (rotation, _) in enumerate(self._operations):
            image = anchors @ rotation
            plain = np.all(image == targets, axis=1)
            inverted = np.all(-image == targets, axis=1)
            used[plain | inverted] = k
            product[plain | inverted] = inverted[plain | inverted]
            last_proper[plain] = k
        if proper_first:
            used = np.where(last_proper >= 0, last_proper, used)
            product = np.where(last_proper >= 0, False, product)
        if np.any(used < 0):
            raise RuntimeError("no operation of the SYMM lines takes an index of name.fab to the index of its class")
        translations = np.array([t for _, t in self._operations])[used]
        return np.exp(-2j * np.pi * np.einsum("ij,ij->i", anchors, translations)), product

    def absent(self, indices):
        """Which of `indices` (n, 3) are systematically absent in the group.  An absent line of HKLF 5 data (a component or an
        observation that the group keeps) has F = 0 and takes no A + iB, whatever a line of name.fab for its class says, and asks
        for none (the HKLF 4 data have no such line: shelxl rejects them; docs/findings/hklf5-abin-twst.md, `ABIN and HKLF 5`)."""
        indices = np.asarray(indices, dtype=np.int64).reshape(-1, 3)
        if not len(indices):
            return np.zeros(0, dtype=bool)
        miller_set = miller.set(self.crystal_symmetry, flex.miller_index([tuple(int(v) for v in h) for h in indices]),
                                anomalous_flag=True)
        return np.asarray(miller_set.sys_absent_flags().data().as_numpy_array(), dtype=bool)

    def at(self, indices, lines=False):
        """A + iB at `indices` (n, 3), a complex array; 0 at a class that has no line (use `missing` to find them) and at a
        systematically absent index.  `lines`: the indices are those of lines that are not merged (HKLF 5): each takes the line of its class
        carried to the index it is written at, with the conjugate where the operation that shelxl takes is a product with the inversion;
        merged data (HKLF 4) take the line carried to the representative index of their class and from there to the index they are given,
        without a conjugate (docs/findings/hklf5-abin-twst.md, `ABIN and HKLF 5`, 3)."""
        indices = np.asarray(indices, dtype=np.int64).reshape(-1, 3)
        out = np.zeros(len(indices), dtype=complex)
        _, reps, anchors, values, has = self._of_class(indices)
        if has.any():
            if lines:
                phase, product = self._carry(anchors[has], indices[has])
                carried = values[has] * phase
                out[has] = np.where(product, np.conj(carried), carried)
            else:
                phase, product = self._carry(anchors[has], reps[has])
                carried = values[has] * phase
                at_representative = np.where(product, np.conj(carried), carried)
                move, _ = self._carry(reps[has], indices[has], proper_first=True)
                out[has] = at_representative * move
        out[self.absent(indices)] = 0.0
        return out

    def missing(self, indices):
        """The positions (in `indices`) of the classes that have no line in the file (a systematically absent index asks for none)."""
        indices = np.asarray(indices, dtype=np.int64).reshape(-1, 3)
        _, _, _, _, has = self._of_class(indices)
        absent = self.absent(indices)
        return [i for i in range(len(indices)) if not has[i] and not absent[i]]
