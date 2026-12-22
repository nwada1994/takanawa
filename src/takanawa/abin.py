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

A group with its centre at the origin and a group with no centre are read (docs/findings/hklf5-abin-twst.md, T-3, and
docs/findings/sponge-combinations.md, B); one with a centre away from the origin (I4(1)/a and P4/n of the first setting) was not
compared.  In a group with a centre shelxl carries the line to the other indices of its class by the last operation of the SYMM
lines of the .ins (each with its product with the inversion) that takes the index of the line there, and takes the conjugate where
that is the product with the inversion: the SYMM lines are read in the order they are written (`PartialFactors`).  For a group with no
centre a Friedel pair is two classes: a line gives A + iB at its index (carried to the equivalent indices of the class by the phase of
the operation) and the conjugate at the opposite index, and of the lines of a pair the later counts, as shelxl's does (the lines at -h
and at h are both used when the file has both).
"""

from __future__ import annotations

import hashlib
import re

import numpy as np
from cctbx import crystal, miller, sgtbx
from cctbx.array_family import flex

from .reflections import representative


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
    """[(R, t)] the rotation parts (integer 3x3 arrays) and translations of the identity and the symmetry operations of the group,
    in the order shelxl takes them: the identity, the SYMM lines of the .ins as written (`symm`, strings), then the operations of the
    group that the lines do not give (a product of the lines; shelxl stops at a list that is not complete, so these are for a group
    given without an .ins), each with the product with the inversion that a group with a centre has as well.  The lattice
    centring is left out: it changes no index."""
    ops = [sgtbx.rt_mx("x,y,z")]
    if symm is None:
        ops += list(group.smx())[1:]
    else:
        ops += [sgtbx.rt_mx("".join(str(line).split()).rstrip(",")) for line in symm]
    listed = {tuple(int(v) for v in np.array(op.r().num()) // op.r().den()) for op in ops}
    for op in group.smx():
        r = tuple(int(v) for v in np.array(op.r().num()) // op.r().den())
        if r not in listed and tuple(-v for v in r) not in listed:
            ops.append(op)
            listed.add(r)
    return [(np.array(op.r().num(), dtype=np.int64).reshape(3, 3) // op.r().den(), np.array(op.t().num(), dtype=float) / op.t().den())
            for op in ops]


class PartialFactors:
    """A + iB of the classes of the data, from the lines of a name.fab for `crystal_symmetry` (with the centre at the origin, or with no
    centre: `centric`; for a group with no centre read the rules below with "the representative index" and "the opposite index" as the
    index of the class and its Friedel opposite, which is another class: A + iB at an index of the data is that of its class, moved by
    the phase of the operation, and the line at the opposite index gives the conjugate to the other).

    A group with a centre (docs/findings/hklf5-abin-twst.md, T-3 and `ABIN and HKLF 5`; the lines of COD 2023116 and 2023343 have B
    different from 0, where the Friedel law and the inversion of the group give different values).  shelxl carries the A + iB of
    a line at the index g to another index h of its class by one of the operations of the group: the identity, the SYMM lines of the .ins
    and the product of each with the inversion, taken in the order they are written (`symm`), **the last that takes g to h**.
    The value at h is the line moved by the phase of the translation of that operation, **and its complex conjugate when the operation
    is the product with the inversion** (the Friedel law of a density, which the inversion of the group does not give where B is not 0).
    Where the proper operation and the one with the inversion both take g to h (g and h in a zone whose indices a proper operation
    carries to their opposites: h0l of P2(1)/c and C2/c, hk0 of Pbca) the one later in the list decides, whatever the group.
    - HKLF 5 data take A + iB at the index written on each line (`at(indices, lines=True)`): the line of the file carried to that
      index;
    - HKLF 4 data are merged: the reflection is at the representative index r of its class (the index that name.fcf shows: the largest
      (l, k, h) of the class and of its opposites, `reflections.representative`) and takes A + iB there as above; the index of the data
      (cctbx's asymmetric unit) has that of r moved by the group's operations, the inversion included, **without a conjugate**: F of a
      centrosymmetric structure with the centre at the origin is the same at h and -h, so |F + A + iB| is the same at every index of
      the class.
    A class that the file has twice has the values of its last line.  `at(indices)` gives A + iB at any miller indices (the
    class of an index with no line has none: `missing`)."""

    CACHE = 6               # the index lists whose lookups are kept (the data, the .fcf, the map: a few)

    def __init__(self, indices, values, crystal_symmetry, symm=None):
        """`symm`: the SYMM operators of the .ins as written, in the order of the file (the identity is first, the lattice centring
        and the centre of the LATT are not in them); the order is what decides which operation shelxl takes in a group with a centre."""
        group = crystal_symmetry.space_group()
        # a group with a centre that is not at the origin (I41/a:1, P4/n:1) was not compared; a group with no centre is
        # (sponge-combinations.md, B)
        self.centric = bool(group.is_centric())
        if self.centric and not group.is_origin_centric():
            raise FabError("ABIN with a space group whose centre of symmetry is not at the origin is not verified")
        self.crystal_symmetry = crystal_symmetry
        self.n_lines = len(values)
        self._images = {}
        if self.centric:
            self._operations = _operations(group, symm)
            self._lines = {}                # representative index of the class -> (the index of its last line, the line)
            if len(values):
                indices = np.asarray(indices, dtype=np.int64).reshape(-1, 3)
                for h, representative_of_h, value in zip(indices, self._representatives(indices), values):
                    self._lines[tuple(int(v) for v in representative_of_h)] = (h, value)
            return
        # the proper operations only: the classes that the Friedel law (the complex conjugate) joins in pairs (for a group with no
        # centre they are the group's own operations, and a Friedel pair is two classes)
        self._proper = crystal.symmetry(unit_cell=crystal_symmetry.unit_cell(), space_group=group.build_derived_acentric_group())
        self._table = {}
        if len(values):
            indices = np.asarray(indices, dtype=np.int64).reshape(-1, 3)
            keys, phases = self._classes(indices)
            keys_opposite, phases_opposite = self._classes(-indices)
            for h, key, phase, key_opposite, phase_opposite, value in zip(
                    indices, keys, phases, keys_opposite, phases_opposite, values):
                # a class whose proper operations carry h to -h (a zone of a group with no centre, h0l of P2(1)) is reached from the
                # line by two operations that end at the same index, which is not verified; the other classes have the line itself at
                # the index of the line and its conjugate at the opposite index
                if key == key_opposite and tuple(int(v) for v in h) == tuple(-v for v in self._representative(h)):
                    self._table[key] = value * phase
                    continue
                self._table[key_opposite] = np.conj(value) * phase_opposite
                if key != key_opposite:
                    self._table[key] = value * phase

    def _representative(self, h):
        return representative(tuple(int(v) for v in h), self.crystal_symmetry.space_group(), friedel=True)

    def _representatives(self, indices):
        """The representative index of each of `indices` (n, 3): the largest (l, k, h) of the images of the index by the rotation
        parts of the group and their products with the inversion (a group with a centre)."""
        indices = np.asarray(indices, dtype=np.int64).reshape(-1, 3)
        best = indices.copy()
        best_key = _order_key(best)
        for rotation, _ in self._operations:
            for image in (indices @ rotation, -(indices @ rotation)):
                key = _order_key(image)
                better = key > best_key
                best[better] = image[better]
                best_key[better] = key[better]
        return best

    def _classes(self, indices):
        """(keys, phases): the asymmetric-unit index of each index under the proper operations of the group (the
        opposite index is another class) and the phase that takes a value at the index to there (`map_to_asu` of the unit
        complex number at each index)."""
        indices = [tuple(int(v) for v in h) for h in indices]
        if not indices:
            return [], np.zeros(0, dtype=complex)
        miller_set = miller.set(self._proper, flex.miller_index(indices), anomalous_flag=True)
        moved = miller.array(miller_set, flex.complex_double([1 + 0j] * len(indices))).map_to_asu()
        return [tuple(h) for h in moved.indices()], np.array(moved.data(), dtype=complex)

    def _lookup(self, indices):
        """(keys, phases) of `indices` for the table of a group with no centre; kept for the last few lists of indices."""
        indices = np.ascontiguousarray(np.asarray(indices, dtype=np.int64).reshape(-1, 3))
        token = (len(indices), hashlib.blake2b(indices.tobytes(), digest_size=16).digest())
        if token not in self._images:
            if len(self._images) >= self.CACHE:
                self._images.pop(next(iter(self._images)))
            keys, phases = self._classes(indices)
            self._images[token] = (keys, np.asarray(phases, dtype=complex))
        return self._images[token]

    def _of_class(self, indices):
        """(representatives, anchors, values, has_line) of `indices` for a group with a centre: the representative index of each, and
        the index and value of the line that its class has (anchor 0 and value 0 where it has none); kept for the last few lists."""
        indices = np.ascontiguousarray(np.asarray(indices, dtype=np.int64).reshape(-1, 3))
        token = (len(indices), hashlib.blake2b(indices.tobytes(), digest_size=16).digest())
        if token not in self._images:
            if len(self._images) >= self.CACHE:
                self._images.pop(next(iter(self._images)))
            reps = self._representatives(indices)
            lines = [self._lines.get(tuple(int(v) for v in r)) for r in reps]
            has = np.array([line is not None for line in lines], dtype=bool)
            anchors = np.array([line[0] if line is not None else (0, 0, 0) for line in lines], dtype=np.int64).reshape(-1, 3)
            values = np.array([line[1] if line is not None else 0j for line in lines], dtype=complex)
            self._images[token] = (reps, anchors, values, has)
        return self._images[token]

    def _carry(self, anchors, targets):
        """(phase, product): what carries the value at each of `anchors` (n, 3) to the index in `targets` (a group with a centre): the phase
        of the translation of the operation that takes the one to the other, the last such operation of the list in the order of shelxl
        (a product with the inversion where the operation is one), and whether it is a product with the inversion (the conjugate follows
        for a line, not for the move of a merged reflection from the representative index to the index of the data)."""
        n = len(anchors)
        used = np.full(n, -1)
        product = np.zeros(n, dtype=bool)
        for k, (rotation, _) in enumerate(self._operations):
            image = anchors @ rotation
            plain = np.all(image == targets, axis=1)
            inverted = np.all(-image == targets, axis=1)
            used[plain | inverted] = k
            product[plain | inverted] = inverted[plain | inverted]
        if np.any(used < 0):
            raise FabError("ABIN: an index of name.fab is not in the class of the index asked for (internal error)")
        translations = np.array([t for _, t in self._operations])[used]
        # F(g R) = F(g) exp(-2 pi i g.t) for an operation (R, t); the product with the inversion is (-R, -t)
        exponent = np.einsum("ij,ij->i", anchors, translations) * np.where(product, -1.0, 1.0)
        return np.exp(-2j * np.pi * exponent), product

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
        systematically absent index.  `lines`: the indices are those of lines that are not merged (HKLF 5): in a group with a centre
        each takes the line of its class carried to the index it is written at, with the conjugate where the operation that shelxl takes is
        a product with the inversion; the merged data of HKLF 4 are looked up at the representative index of their class and have that,
        without a conjugate, at the index they are given (docs/findings/hklf5-abin-twst.md, `ABIN and HKLF 5`, 3)."""
        indices = np.asarray(indices, dtype=np.int64).reshape(-1, 3)
        out = np.zeros(len(indices), dtype=complex)
        if self.centric:
            reps, anchors, values, has = self._of_class(indices)
            if has.any():
                if lines:
                    phase, product = self._carry(anchors[has], indices[has])
                    carried = values[has] * phase
                    out[has] = np.where(product, np.conj(carried), carried)
                else:
                    phase, product = self._carry(anchors[has], reps[has])
                    at_representative = values[has] * phase
                    at_representative = np.where(product, np.conj(at_representative), at_representative)
                    move, _ = self._carry(reps[has], indices[has])
                    out[has] = at_representative * move
        else:
            keys, phases = self._lookup(indices)
            for i, key in enumerate(keys):
                value = self._table.get(key)
                if value is not None:
                    out[i] = value * np.conj(phases[i])
        out[self.absent(indices)] = 0.0
        return out

    def missing(self, indices):
        """The positions (in `indices`) of the classes that have no line in the file (a systematically absent index asks for none)."""
        indices = np.asarray(indices, dtype=np.int64).reshape(-1, 3)
        absent = self.absent(indices)
        if self.centric:
            _, _, _, has = self._of_class(indices)
            return [i for i in range(len(indices)) if not has[i] and not absent[i]]
        keys, _ = self._lookup(indices)
        return [i for i, key in enumerate(keys) if key not in self._table and not absent[i]]
