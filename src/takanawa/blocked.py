"""The cycles of BLOC (shelx/bloc.py, docs/findings/bloc.md): which columns of the Jacobian and which independent
parameters a cycle refines, and the su that are kept from the cycles.

As SHELXL, a cycle makes its matrix from the atoms of the block alone: the derivative of an atom's x y z (or sof
and U) goes into it only when the block names that atom (the x y z of an atom of an EXYZ group go with the first
atom of the group), and every parameter of the block's atoms is solved with the scale factor, the free variables,
BASF, EXTI and SWAT.  The independent parameters of the other atoms keep rows and columns of zeros, which are taken
out as the parameters that the data do not fix are (refine._regularize_unidentifiable_columns)."""

from __future__ import annotations

import math

import numpy as np
from scitbx import sparse
from scitbx.array_family import flex

from . import native_rows

# the parameters that every cycle refines
GLOBAL = ("FVAR", "BASF", "EXTI", "SWAT")
# the kinds of an atom's independent parameter (Refinement._parameter_names) that a negative number of BLOC refines
_ADP_KINDS = frozenset(("uiso", "u11", "u22", "u33", "u12", "u13", "u23", "occ"))


def positional(name, owner):
    """Whether the independent parameter named `name` (Refinement._parameter_names) with the owner `owner` moves atoms: x, y,
    z, a torsion angle, a group's rotation or size, a riding distance."""
    return owner is not None and name[0] not in GLOBAL and owner[1] not in _ADP_KINDS


def derivative_jacobian(ls):
    """The Jacobian that the derivatives of the matrix of `ls` are made with: that of the reparametrisation, without
    what the block of the cycle leaves out."""
    jacobian = ls.reparametrisation.jacobian_transpose_matching_grad_fc()
    block = getattr(ls, "block", None)
    return jacobian if block is None else block.mask(jacobian)


class CycleBlock:
    """The block of one cycle, for the parameters of one reparametrisation."""

    def __init__(self, ins, block, xray_structure, names, owners, n_independents):
        self.block = block
        self.key = (block.positions, block.adps)
        shared = {i: group[0] for group in ins.shared_sites for i in group}
        pm = xray_structure.parameter_map()
        n_columns = 0
        columns = []
        for i in range(xray_structure.scatterers().size()):
            e = pm[i]
            positions = shared.get(i, i) in block.positions
            adps = i in block.adps
            for start, width, taken in ((e.site, 3, positions), (e.u_iso, 1, adps), (e.u_aniso, 6, adps),
                                        (e.occupancy, 1, adps), (e.fp, 1, False), (e.fdp, 1, False)):
                if start >= 0:
                    n_columns = max(n_columns, start + width)
                    if taken:
                        columns.extend(range(start, start + width))
        self.columns = np.zeros(n_columns, dtype=bool)
        self.columns[columns] = True
        free = np.ones(n_independents, dtype=bool)
        for k, (label, _) in enumerate(names):
            if label in GLOBAL or owners[k] is None:
                continue
            atom, kind = owners[k]
            free[k] = atom in (block.adps if kind in _ADP_KINDS else block.positions)
        self.free = np.flatnonzero(free)
        self.fixed = np.flatnonzero(~free)
        self._free = free

    @property
    def has_positions(self):
        return bool(self.block.positions)

    @property
    def has_adps(self):
        return bool(self.block.adps)

    def mask(self, jacobian):
        """`jacobian` (the independent parameters by the full ones) without the columns that the block leaves out
        and without the rows of the parameters that it does not refine."""
        jacobian.compact()
        masked = sparse.matrix(jacobian.n_rows, jacobian.n_cols)
        free = self._free
        for j, column in enumerate(jacobian.cols()):
            if j >= self.columns.size or not self.columns[j]:
                continue
            for i, value in native_rows.entries(column):
                if free[i]:
                    masked[i, j] = value
        return masked


def packed_block(packed, n, rows):
    """The square matrix of the rows and columns `rows` of the packed upper triangle `packed` of order `n`."""
    values = packed.as_numpy_array()
    rows = np.asarray(rows, dtype=np.int64)
    starts = rows * n - rows * (rows - 1) // 2 - rows
    block = np.empty((rows.size, rows.size))
    for a, row in enumerate(rows):
        # (the rows are in ascending order: the columns from the diagonal on are the upper triangle's)
        block[a, a:] = values[starts[a] + rows[a:]]
        block[a:, a] = block[a, a:]
    return block


class CycleSu:
    """The covariance of the parameters that each block's cycles determined, with the su scale in it, in the names of
    the parameters (ANIS in the middle of a run changes their numbers).  Of each block the last cycle's is kept, and
    the one with the largest variances of the coordinates where that is another: SHELXL writes the su of a parameter
    from the last cycle that refined it and the su of a distance, angle, torsion angle or plane as the largest that
    any cycle gives it, from the covariance of that cycle's block alone."""

    def __init__(self):
        self.last = {}          # block key -> (cycle, names, matrix)
        self.largest = {}       # block key -> (size, cycle, names, matrix)

    def add(self, cycle, key, names, matrix, sites, moving):
        """Keep the covariance `matrix` of the parameters `names` that cycle `cycle` (the block `key`) determined;
        `sites`: the fractional coordinates after it, `moving`: which of the parameters move atoms (positional)."""
        entry = (cycle, tuple(names), matrix, sites)
        self.last[key] = entry
        # (the variances of the coordinates only, and their logarithms: an angle of a torsion, in radians, else outweighs
        # every x, y and z, in fractions of the cell)
        variances = np.diagonal(matrix)[np.asarray(moving, dtype=bool)]
        variances = variances[variances > 0]
        size = float(np.mean(np.log(variances))) if variances.size else -math.inf
        if key not in self.largest or size >= self.largest[key][0]:
            self.largest[key] = (size, *entry)

    def __bool__(self):
        return bool(self.last)

    @staticmethod
    def _rows(names, index):
        rows = [index.get(name) for name in names]
        keep = [a for a, row in enumerate(rows) if row is not None]
        return np.array([rows[a] for a in keep], dtype=np.int64), np.array(keep, dtype=np.int64)

    def composite(self, names):
        """The covariance matrix of the independent parameters `names` (a dense array): each parameter's from the
        last cycle that determined it, 0 for one that no cycle did."""
        index = {name: k for k, name in enumerate(names)}
        matrix = np.zeros((len(names), len(names)))
        for _, kept, block, _ in sorted(self.last.values(), key=lambda entry: entry[0]):
            rows, keep = self._rows(kept, index)
            matrix[np.ix_(rows, rows)] = block[np.ix_(keep, keep)]
        return matrix

    def blocks(self, names):
        """[(rows, matrix, sites)] of every cycle that is kept: the independent parameters, their covariance and the
        coordinates after the cycle."""
        index = {name: k for k, name in enumerate(names)}
        entries = {entry[0]: entry for entry in self.last.values()}
        entries.update({entry[1]: entry[1:] for entry in self.largest.values()})
        out = []
        for cycle in sorted(entries):
            _, kept, block, sites = entries[cycle]
            rows, keep = self._rows(kept, index)
            out.append((rows, block[np.ix_(keep, keep)], sites))
        return out


class BlockSites:
    """The covariance of the Cartesian sites of atoms that one cycle's block gives: that of the parameters that the
    cycle did not determine is 0.  `sites`: the fractional coordinates after that cycle, where SHELXL takes the
    derivatives of the measurements whose su it makes from the cycle."""

    def __init__(self, rows, matrix, sites, jacobian, xray_structure):
        self.sites = sites
        self.matrix = matrix
        self.position = {int(row): a for a, row in enumerate(rows)}
        self.jacobian = jacobian
        self.map = xray_structure.parameter_map()
        self.orthogonalisation = np.array(xray_structure.unit_cell().orthogonalization_matrix()).reshape(3, 3)

    def sites_covariance(self, indices):
        """The packed covariance of the Cartesian sites of the atoms `indices`, as
        cctbx.covariance.extract_covariance_matrix_for_sites gives it."""
        n = 3 * len(indices)
        columns, used = [], {}
        for index in indices:
            start = self.map[index].site
            for k in range(3):
                entries = [] if start < 0 else [(self.position[i], v) for i, v in native_rows.entries(
                    self.jacobian.col(start + k)) if i in self.position]
                columns.append(entries)
                for a, _ in entries:
                    used.setdefault(a, len(used))
        jacobian = np.zeros((len(used), n))
        for c, entries in enumerate(columns):
            for a, value in entries:
                jacobian[used[a], c] += value
        rows = np.fromiter(used, dtype=np.int64, count=len(used))
        covariance = jacobian.T @ self.matrix[np.ix_(rows, rows)] @ jacobian
        turn = np.zeros((n, n))
        for i in range(len(indices)):
            turn[3 * i:3 * i + 3, 3 * i:3 * i + 3] = self.orthogonalisation
        covariance = turn @ covariance @ turn.T
        return flex.double(np.ascontiguousarray(covariance[np.triu_indices(n)]))


def largest(values):
    """The largest of `values` that is a number (nan where none is)."""
    finite = [v for v in values if not math.isnan(v)]
    return max(finite) if finite else math.nan
