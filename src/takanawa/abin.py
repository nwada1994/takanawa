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
`ABIN and HKLF 5`): `at(indices, lines=True)`, in which a line on the other side of the representative index of its class has the
conjugate where the group has a centre.  A systematically absent index has F = 0, takes no A + iB and needs no line.

A group with its centre at the origin and a group with no centre are read (docs/findings/hklf5-abin-twst.md, T-3, and
docs/findings/sponge-combinations.md, B); one with a centre away from the origin (I4(1)/a and P4/n of the first setting) was not
compared.  For a group with no centre a Friedel pair is two classes: a line gives A + iB at its index (carried to the equivalent
indices of the class by the phase of the operation) and the conjugate at the opposite index, and of the lines of a pair the later
counts, as shelxl's does (the lines at -h and at h are both used when the file has both).
"""

from __future__ import annotations

import hashlib
import re

import numpy as np
from cctbx import crystal, miller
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


class PartialFactors:
    """A + iB of the classes of the data, from the lines of a name.fab for `crystal_symmetry` (with the centre at the origin, or with no
    centre: `centric`; for a group with no centre read the rules below with "the representative index" and "the opposite index" as the
    index of the class and its Friedel opposite, which is another class: A + iB at an index of the data is that of its class, moved by
    the phase of the operation, and the line at the opposite index gives the conjugate to the other).

    What shelxl does with the numbers of a line (docs/findings/hklf5-abin-twst.md, T-3; the lines of COD 2023116 and 2023343
    have B different from 0, where the Friedel law and the inversion of the group give different values).  Two steps, which read
    as opposites and are not:
    - from the line to the representative index r of its class (the index that name.fcf shows: the largest (l, k, h) of the
      class and of its opposites, `reflections.representative`): A + iB at r is the line moved to r by the proper operations of
      the group (with the phase of their translations), and **the complex conjugate** of the line moved so when the line is
      at the opposite index (-h; the Friedel law of a real density, which the inversion of the group does not give where B is
      not 0).  A class whose proper operations carry h to -h (a centric zone of the group without its inversion, h0l of P2(1)/c
      and C2/c) is reached by two operations that end at the same index, and shelxl gives what the one applied last would
      give (seen, not known): the conjugate of the line when the line is at r, the line itself when it is at -r;
    - from r to the index of the data: **no conjugate**.  F of a centrosymmetric structure with the centre at the origin is the
      same at h and -h, so the Fc^2 of the .fcf is |F + A + iB| at r, and the A + iB of the index of the data is the one of r
      moved to it by the group's operations, the inversion included, without a conjugate.
    A class that the file has twice has the values of its last line.  `at(indices)` gives A + iB at any miller indices (the
    class of an index with no line has none: `missing`)."""

    CACHE = 6               # the index lists whose lookups are kept (the data, the .fcf, the map: a few)

    def __init__(self, indices, values, crystal_symmetry):
        group = crystal_symmetry.space_group()
        # a group with a centre that is not at the origin (I41/a:1, P4/n:1) was not compared; a group with no centre is
        # (sponge-combinations.md, B)
        self.centric = bool(group.is_centric())
        if self.centric and not group.is_origin_centric():
            raise FabError("ABIN with a space group whose centre of symmetry is not at the origin is not verified")
        self.crystal_symmetry = crystal_symmetry
        self.n_lines = len(values)
        # the proper operations only: the classes that the Friedel law (the complex conjugate) joins in pairs (for a group with no
        # centre they are the group's own operations, and a Friedel pair is two classes)
        self._proper = crystal.symmetry(unit_cell=crystal_symmetry.unit_cell(), space_group=group.build_derived_acentric_group())
        self._table = {}
        self._images = {}
        if len(values):
            indices = np.asarray(indices, dtype=np.int64).reshape(-1, 3)
            keys, phases = self._classes(indices)
            keys_opposite, phases_opposite = self._classes(-indices)
            for h, key, phase, key_opposite, phase_opposite, value in zip(
                    indices, keys, phases, keys_opposite, phases_opposite, values):
                # a class whose proper operations carry h to -h (a centric zone of the group without its inversion, h0l of
                # P2(1)/c and C2/c) is reached from the line by two operations that end at the same index, a proper one and
                # one with the inversion; shelxl gives there what the one applied last would give (seen, not known), which is the
                # conjugate of the line when the line is at the representative index r (the index of name.fcf) and the line
                # itself (moved by the proper operation) when it is at -r (synthetic P2(1)/c and C2/c with B different from 0,
                # the lines at r, -r and a random one of the two); the other classes have the line itself at the index of the
                # line and its conjugate at the opposite index
                if key == key_opposite and tuple(int(v) for v in h) == tuple(-v for v in self._representative(h)):
                    self._table[key] = value * phase
                    continue
                self._table[key_opposite] = np.conj(value) * phase_opposite
                if key != key_opposite:
                    self._table[key] = value * phase

    def _representative(self, h):
        return representative(tuple(int(v) for v in h), self.crystal_symmetry.space_group(), friedel=True)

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
        """(keys, phases) of `indices` for the table: the class of the representative index of each, and the phase of the
        one of h and -h that is in it; kept for the last few lists of indices."""
        indices = np.ascontiguousarray(np.asarray(indices, dtype=np.int64).reshape(-1, 3))
        token = (len(indices), hashlib.blake2b(indices.tobytes(), digest_size=16).digest())
        if token not in self._images:
            if len(self._images) >= self.CACHE:
                self._images.pop(next(iter(self._images)))
            if not self.centric:
                keys, phases = self._classes(indices)
                self._images[token] = (keys, np.asarray(phases, dtype=complex))
                return self._images[token]
            group = self.crystal_symmetry.space_group()
            reps = [representative(tuple(int(v) for v in h), group, friedel=True) for h in indices]
            key_h, phase_h = self._classes(indices)
            key_opposite, phase_opposite = self._classes(-indices)
            key_rep, _ = self._classes(reps)
            keys = [a if a == r else b for a, b, r in zip(key_h, key_opposite, key_rep)]
            phases = np.array([pa if a == r else pb for a, pa, pb, r in zip(key_h, phase_h, phase_opposite, key_rep)],
                              dtype=complex)
            self._images[token] = (keys, phases)
        return self._images[token]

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
        a line at the opposite of the representative index of its class takes the conjugate of what the class has there (the Friedel law of
        a density, which F of a centrosymmetric structure with f'' does not have; the merged data of HKLF 4 are looked up at the
        representative index and take none: docs/findings/hklf5-abin-twst.md, `ABIN and HKLF 5`, 5)."""
        keys, phases = self._lookup(indices)
        out = np.zeros(len(keys), dtype=complex)
        for i, key in enumerate(keys):
            value = self._table.get(key)
            if value is not None:
                out[i] = value * np.conj(phases[i])
        if lines and self.centric:
            out = np.where(self._opposite_to_representative(indices), np.conj(out), out)
        out[self.absent(indices)] = 0.0
        return out

    def _opposite_to_representative(self, indices):
        """Which of `indices` (a group with a centre) are on the other side of the representative index of their class: the index h is
        reached from the representative r by an operation that has the inversion (h is in the class of -r and not in the class of r), or h
        is -r where the proper operations carry r to -r (h0l of P2(1)/c and C2/c; the classes of four indices were not compared and are
        left alone)."""
        indices = np.asarray(indices, dtype=np.int64).reshape(-1, 3)
        reps = np.array([self._representative(h) for h in indices], dtype=np.int64).reshape(-1, 3)
        key_h, _ = self._classes(indices)
        key_rep, _ = self._classes(reps)
        key_minus, _ = self._classes(-indices)
        opposite = np.zeros(len(indices), dtype=bool)
        for i, (a, r, b) in enumerate(zip(key_h, key_rep, key_minus)):
            if a == r and b == r:
                opposite[i] = bool(np.all(indices[i] == -reps[i])) and not bool(np.all(indices[i] == reps[i]))
            else:
                opposite[i] = a != r
        return opposite

    def missing(self, indices):
        """The positions (in `indices`) of the classes that have no line in the file (a systematically absent index asks for none)."""
        keys, _ = self._lookup(indices)
        absent = self.absent(indices)
        return [i for i, key in enumerate(keys) if key not in self._table and not absent[i]]
