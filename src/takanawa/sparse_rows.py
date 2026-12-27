"""The rows of the restraints, kept sparse (docs/findings/restraint-speed.md).

A restraint row has a dozen entries that are not 0 among the thousands of independent parameters, so a set of rows is a CSR
matrix (`indptr`, `cols`, `vals`) with the residuals and the weights of its rows, and the matrix of the normal equations
gets the products of the entries of each row (`Rows.add_to`).  Nothing here makes an array of rows times parameters, except
`Rows.design`, which is for the tests.

The products are made by the C++ kernel (`tk_restraint_pairs`) where it is built and by numpy where it is not.  Both give the
products in a fixed order (the kernel in that of the rows, numpy by the number of entries of a row), and the caller adds
them in that order, so what is added does not depend on the threads.
"""

import numpy as np
from cctbx.array_family import flex

PAIRS_AT_ONCE = 1 << 21         # most products made at one time (16 bytes each, with their places)


def _library():
    """The C++ function of the products, or None where the kernel is not built (or is of an older version)."""
    from . import native_rows
    lib = native_rows.LIB
    return None if lib is None else getattr(lib, "tk_restraint_pairs", None)


class Rows:
    """The rows of a kind of restraint: residual delta = target - value, weights of the normal equations, and the
    derivatives d(value - target)/dx of the independent parameters x as sparse rows.  `reporting_weights` are those of R and of
    the restrained GooF.  `display` is a tuple of DisplayRow or a function that makes it when the tables want it.

    The rows are CSR: the entries of row r are cols[indptr[r]:indptr[r + 1]] and vals[...], in no order; a column may
    come twice in a row (the entries add up).  A set of rows made for its values only (an objective that is not built into
    the normal equations) has no entries (`indptr` is None)."""

    def __init__(self, delta, weights, reporting_weights, n_columns, indptr=None, cols=None, vals=None, display=()):
        self.delta = delta
        self.weights = weights
        self.reporting_weights = reporting_weights
        self.n_columns = n_columns
        self.indptr = indptr
        self.cols = None if cols is None else np.ascontiguousarray(cols, dtype=np.int32)
        self.vals = None if vals is None else np.ascontiguousarray(vals, dtype=float)
        self._display = display

    @classmethod
    def from_dense(cls, delta, design, weights, reporting_weights, display=()):
        """Rows from a dense array (rows x columns): the few rows that are made by hand."""
        design = np.asarray(design, dtype=float).reshape(len(delta), -1) if len(delta) else np.zeros((0, 0))
        rows, cols = np.nonzero(design)
        indptr = np.zeros(len(delta) + 1, dtype=np.int64)
        np.cumsum(np.bincount(rows, minlength=len(delta)), out=indptr[1:])
        return cls(np.asarray(delta, dtype=float), np.asarray(weights, dtype=float),
                   None if reporting_weights is None else np.asarray(reporting_weights, dtype=float),
                   design.shape[1], indptr, cols, design[rows, cols], display)

    @property
    def reported_count(self):
        return len(self.delta)

    @property
    def display_rows(self):
        if callable(self._display):
            self._display = tuple(self._display())
        return self._display

    @property
    def sum_z2(self):
        return float((self.weights if self.reporting_weights is None else self.reporting_weights) @ self.delta**2)

    def _entries(self):
        if self.indptr is None:
            raise RuntimeError("these rows were made without their derivatives")
        return np.diff(self.indptr)

    @property
    def design(self):
        """The rows as a dense array (rows x columns).  For the tests: the refinement does not make it."""
        counts = self._entries()
        dense = np.zeros((len(self.delta), self.n_columns))
        np.add.at(dense, (np.repeat(np.arange(len(self.delta)), counts), self.cols), self.vals)
        return dense

    def columns(self, selected):
        """The columns `selected` of the rows as a dense array (rows x len(selected))."""
        counts = self._entries()
        selected = np.asarray(selected, dtype=np.int64)
        place = np.full(self.n_columns, -1, dtype=np.int64)
        place[selected] = np.arange(len(selected))
        dense = np.zeros((len(self.delta), len(selected)))
        wanted = place[self.cols] >= 0
        np.add.at(dense, (np.repeat(np.arange(len(self.delta)), counts)[wanted], place[self.cols[wanted]]),
                  self.vals[wanted])
        return dense

    def touches(self, column):
        """Whether any row has a derivative that is not 0 in `column`."""
        self._entries()
        return bool(np.any((self.cols == column) & (self.vals != 0)))

    def places(self):
        """The places in the packed upper triangle that `add_to` adds to, a chunk of rows at a time (a place may come more than
        once).  They are those of the columns of the rows, whatever the values are."""
        lib, counts = _library(), self._entries()
        for first, last in _chunks(counts):
            yield _pairs(lib, self.n_columns, first, last, self.indptr, self.cols, self.vals, np.zeros(len(self.delta)))[0]

    def add_to(self, packed, rhs, factor):
        """Add factor times the sum over the rows of w x x^T to `packed` (flex.double, the upper triangle by rows) and
        factor times the sum of w delta x to `rhs`, the rows in order."""
        if not len(self.delta):
            return
        counts = self._entries()
        n = self.n_columns
        scale = factor * self.weights
        lib = _library()
        for first, last in _chunks(counts):
            index, value = _pairs(lib, n, first, last, self.indptr, self.cols, self.vals, scale)
            packed.add_selected(flex.size_t(index), flex.double(value))
        total = np.bincount(self.cols, weights=self.vals * np.repeat(self.weights * self.delta, counts), minlength=n)
        rhs += flex.double(factor * total)


def _chunks(counts):
    """Ranges (first, last) of rows whose products fit in PAIRS_AT_ONCE (a row with more is alone)."""
    squares = np.cumsum(counts.astype(np.int64) ** 2)
    first, base = 0, 0
    while first < len(counts):
        last = int(np.searchsorted(squares, base + PAIRS_AT_ONCE, side="right"))
        last = max(last, first + 1)
        yield first, last
        first, base = last, int(squares[last - 1])


def _pairs(lib, n, first, last, indptr, cols, vals, scale):
    """(places in the packed upper triangle, products) of the rows first:last."""
    counts = np.diff(indptr[first:last + 1])
    if lib is not None:
        room = int(np.sum(counts.astype(np.int64) ** 2))
        index, value = np.empty(room, dtype=np.int64), np.empty(room)
        done = lib(n, first, last, indptr.ctypes.data, cols.ctypes.data, vals.ctypes.data, scale.ctypes.data,
                   index.ctypes.data, value.ctypes.data)
        return index[:done], value[:done]
    return _pairs_numpy(n, first, last, indptr, cols, vals, scale)


def _pairs_numpy(n, first, last, indptr, cols, vals, scale):
    """`_pairs` without the kernel: the rows with the same number of entries together (their products in the order of the
    rows of each number)."""
    counts = np.diff(indptr[first:last + 1])
    indexes, values = [], []
    for k in np.unique(counts):
        if not k:
            continue
        rows = first + np.flatnonzero(counts == k)
        entry = indptr[rows][:, None] + np.arange(k)
        c, v = cols[entry].astype(np.int64), vals[entry]
        product = (scale[rows][:, None, None] * v[:, :, None]) * v[:, None, :]
        i, j = c[:, :, None], c[:, None, :]
        wanted = np.broadcast_to(i <= j, product.shape)
        indexes.append(np.broadcast_to(i * n - i * (i + 1) // 2 + j, product.shape)[wanted])
        values.append(product[wanted])
    if not indexes:
        return np.empty(0, dtype=np.int64), np.empty(0)
    return np.concatenate(indexes), np.concatenate(values)


def assemble(n_rows, rows, cols, vals):
    """(indptr, cols, vals) of CSR rows from the entries (rows, cols, vals): the entries that are 0 are left out, and the
    entries are put in the order of their rows where they are not (a stable sort)."""
    rows, cols, vals = np.asarray(rows, dtype=np.int64), np.asarray(cols), np.asarray(vals, dtype=float)
    if len(rows) > 1 and np.any(rows[1:] < rows[:-1]):
        order = np.argsort(rows, kind="stable")
        rows, cols, vals = rows[order], cols[order], vals[order]
    kept = vals != 0
    if not kept.all():
        rows, cols, vals = rows[kept], cols[kept], vals[kept]
    indptr = np.zeros(n_rows + 1, dtype=np.int64)
    np.cumsum(np.bincount(rows, minlength=n_rows), out=indptr[1:])
    return indptr, cols, vals
