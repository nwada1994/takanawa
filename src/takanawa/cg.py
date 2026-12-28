"""CGLS without the normal matrix (spec D-171, docs/findings/cgls.md): conjugate gradients on the normal equations of a cycle,
where the matrix of the data is never formed: it is multiplied with a vector as the rows g of the reflections (sqrt(w) dI/dp, float32)
times their products with the vector.

The equations are those of the full matrix (native_rows.reduced_equations, refine.py): the data with the scale factor eliminated,
the restraint rows, the rows that fix the origin of a polar space group, the floor of the columns that cannot be identified
(D-50) and the damping of the diagonal.

The products with the matrix of the data are made from rows rounded to 8 bits (16 on the card): R~ for
sqrt(w) g - (sqrt(w) Fc) beta^T (beta = 0 on the card), and the cross term with the scale factor's column from the same rounded
rows, R~^T (sqrt(w) Fc) instead of the exact sum.  The matrix is then (k R~ + sqrt(w) Fc h^T)^T (k R~ + sqrt(w) Fc h^T) with
h = dk/dp + k beta, positive semidefinite whatever the rounding (with the exact cross term it need not be where columns are
nearly parallel to the scale factor's: occupancies refined with it).  beta is about the projection of the columns on the scale
factor's, sum w Fc g / sum w Fc^2: it is taken out before the rounding, which would otherwise be large against what the
elimination of the scale factor leaves of such a column.

The conjugate gradients are preconditioned by the exact blocks of the matrix on clusters of bonded atoms (`CLUSTER` parameters
or fewer each) and stop when Hestenes and Stiefel's estimate of the error of the shift in the norm of the matrix (over the last
`DELAY` iterations) is below `TOLERANCE` of an su (an error e of norm |e|_A moves a parameter by at most
sqrt((A^-1)_ii) |e|_A) or below `FORCING` of the norm of the shift.  The error of an iterate that is cut off is made good by the
next cycle, whose right-hand side is exact: where this refinement and that of the full matrix both converge, they end at the
same place.

The rows of the reflections stay in memory, a chunk of reflections each, as far as the memory that takanawa may take allows; the
chunks beyond that are made again in every iteration.  The result does not depend on the number of threads: each chunk has its own
sum, and the sums are added in the order of the chunks.
"""

from __future__ import annotations

import logging
import queue

import numpy as np

from . import blas, fork_blocks, native_rows, single
from . import origin as origin_restraints

LOG = logging.getLogger("takanawa.cg")


class Breakdown(np.linalg.LinAlgError):
    """The conjugate gradients did not come to the solution (a number that is not finite or not positive where the matrix is
    positive definite, or MAX_ITERATIONS): the cycle is made again with the full matrix in double (Refinement.cycle)."""

CLUSTER = 160           # the most parameters of a cluster of the preconditioner
SPREAD = 30             # a parameter that moves more atoms than this is in no cluster of atoms
TOLERANCE = 0.02        # the estimate of the error of the shift, in su, at which the iterations stop
DELAY = 4               # the iterations that the estimate of the error sums
MIN_ITERATIONS = 4
MAX_ITERATIONS = 500
FORCING = 0.1           # or below this part of the shift, both in the norm of the matrix (inexact Newton: the next cycle corrects)
NOISE = 1e-12           # r.z / r0.z0 at which only rounding is left
STALE = 1.5             # the clusters' blocks of the data are made again where a column's size moved by more than this factor
CHUNKS = 96             # the chunks of reflections aimed at
MIN_CHUNK = 256         # reflections
CHUNK_NUMBERS = 2 ** 25     # the most numbers of the rows of a chunk (128 MB in float32)
BLOCK = 128                 # reflections whose rows are made and packed at once: in the caches, with a scale per column
SAMPLE = 40000              # reflections whose rows the blocks of the preconditioner are made from, at least (all where fewer)
# the chunks of the sample whose rows are held at once (two arrays of chunk x p floats each): as many as SAMPLE_WORK bytes take,
# and SAMPLERS at least, so that -t6 is not held back and many threads do not take a gigabyte each
SAMPLERS = 6
SAMPLE_WORK = 2 ** 30
PROJECTION = 8              # blocks of rows, evenly spread, that give beta where no cycle before gives it


class Solver:
    """What one refinement keeps of its conjugate gradients: the clusters of the preconditioner and whether it is still used."""

    def __init__(self, damping, bonds):
        self.damping = damping          # DAMP damp
        self._bonds = bonds             # () -> pairs (i, j) of bonded atoms
        self._layout = None             # (number of independent parameters, Layout)
        self.off = False                # a cycle was made again with the full matrix: so are all after it
        self.reason = None              # why, until the run has said so (Refinement.cycle)
        self.last = None                # the System of the last solve (diagnostics and tests)
        self.blocks = None              # (blocks of the data's matrix on the clusters, its diagonal then): a preconditioner's
        self.beta = None                # sum w Fc g / sum w Fc^2 of the last cycle (System.reduce)

    def give_up(self, reason):
        """The full matrix from here on (`reason`: a phrase, which the warning of the run says)."""
        if not self.off:
            self.off, self.blocks, self.reason = True, None, reason
            LOG.debug("the full matrix from here on: %s", reason)

    def usable(self, ls):
        """Whether the cycle of the least-squares object `ls` can be solved here: the rows of the C++ kernel and the BLAS's
        ssyrk, more reflections than parameters, and not where the refinement is made in double precision (TAKANAWA_DOUBLE,
        DAMP below 0.7, D-154; `single.Single`)."""
        p = ls.reparametrisation.n_independents
        single_on = getattr(ls, "single", None)
        return (not self.off and single_on is not None and single_on.on and p > 0 and ls.observations.fo_sq.size() > p + 1
                and blas.ssyrk() is not None and native_rows.usable(ls))

    def layout(self, kernel):
        p = kernel.n_rows
        if self._layout is None or self._layout[0] != p:
            owner, spread = owners(kernel)
            self._layout = p, make_layout(owner, spread, self._bonds(), len(kernel.s.order))
        return self._layout[1]


def owners(kernel):
    """(owner, spread) of every independent parameter from the Jacobian of the kernel: the atom of the full parameter with the
    largest entry (-1: none, as EXTI, whose column is not one of the atoms') and the number of atoms that the parameter moves."""
    p, keep = kernel.n_rows, kernel.keep
    order = np.asarray(kernel.s.order)
    atom = np.full(kernel.n_grad, -1, dtype=np.int64)
    for name, width in (("c_site", 3), ("c_uiso", 1), ("c_uaniso", 6), ("c_occ", 1)):
        column = keep[name]
        refined = column >= 0
        for k in range(width):
            atom[column[refined] + k] = order[refined]
    owner, spread = np.full(p, -1, dtype=np.int64), np.zeros(p, dtype=np.int64)
    if "jac_start" not in keep or not len(keep["jac_row"]):
        return owner, spread
    columns = np.repeat(np.arange(kernel.n_grad), np.diff(keep["jac_start"]))
    rows, values, atoms = keep["jac_row"].astype(np.int64), np.abs(keep["jac_value"]), atom[columns]
    kept = atoms >= 0
    rows, values, atoms = rows[kept], values[kept], atoms[kept]
    if not len(rows):
        return owner, spread
    by_size = np.lexsort((values, rows))
    last = np.flatnonzero(np.r_[rows[by_size][1:] != rows[by_size][:-1], True])
    owner[rows[by_size][last]] = atoms[by_size][last]
    n_atoms = len(order)
    pairs = np.unique(rows * n_atoms + atoms)
    spread += np.bincount(pairs // n_atoms, minlength=p)
    return owner, spread


class Layout:
    """The order of the independent parameters in the rows (`order[i]`: the parameter at place i), the clusters as
    the places `edges[c]:edges[c + 1]`, and `place[k]`, the place of parameter k."""

    def __init__(self, order, edges):
        self.order = np.ascontiguousarray(order, dtype=np.int32)
        self.edges = [int(e) for e in edges]
        self.place = np.empty(len(order), dtype=np.int64)
        self.place[self.order] = np.arange(len(order))


def make_layout(owner, spread, bonds, n_atoms, cluster=None):
    """Clusters of bonded atoms, grown breadth first from the atoms in their order, with `cluster` parameters or fewer each;
    small ones side by side are joined.  The parameters of no atom, and those that move many atoms, come first, in
    clusters of their own."""
    cluster = CLUSTER if cluster is None else cluster
    params = [[] for _ in range(n_atoms)]
    loose = []
    for k, (a, s) in enumerate(zip(owner.tolist(), spread.tolist())):
        if a < 0 or s > SPREAD:
            loose.append(k)
        else:
            params[a].append(k)
    neighbours = [[] for _ in range(n_atoms)]
    for i, j in bonds:
        if i != j:
            neighbours[i].append(j)
            neighbours[j].append(i)
    clusters, taken = [], [False] * n_atoms
    for seed in range(n_atoms):
        if taken[seed] or not params[seed]:
            continue
        current, queue, seen, head = [], [seed], {seed}, 0
        while head < len(queue) and len(current) < cluster:
            atom = queue[head]
            head += 1
            if not taken[atom]:
                if current and len(current) + len(params[atom]) > cluster:
                    continue
                current.extend(params[atom])
                taken[atom] = True
            for other in neighbours[atom]:
                if other not in seen and not taken[other]:
                    seen.add(other)
                    queue.append(other)
        clusters.append(current)
    joined = []
    for c in clusters:
        if joined and len(joined[-1]) + len(c) <= cluster:
            joined[-1] = joined[-1] + c
        else:
            joined.append(c)
    joined = [loose[i:i + cluster] for i in range(0, len(loose), cluster)] + joined
    order = [k for c in joined for k in c]
    return Layout(order, np.cumsum([0] + [len(c) for c in joined]))


def chunk_rows(n, p):
    """The reflections of a chunk."""
    return int(min(max(MIN_CHUNK, -(-n // CHUNKS)), max(64, CHUNK_NUMBERS // max(p, 1))))


def kept_chunks(chunks, chunk, p, budget=None):
    """The chunks whose rows (int8) and scales fit in `budget` bytes (None: fork_blocks.memory_limit)."""
    if budget is None:
        budget = fork_blocks.memory_limit()
    return chunks if budget is None else min(chunks, int(budget // (chunk * p + -(-chunk // BLOCK) * p * 4)))


def projection(system):
    """beta, the part of each column of the rows that is along the scale factor's (sum w Fc g / sum w Fc^2), from PROJECTION
    blocks of rows evenly spread over the reflections: about that, which is enough (`System.make_block`)."""
    n, p = system.n, system.p
    count = min(BLOCK, n)
    starts = np.unique(np.linspace(0, n - count, min(PROJECTION, -(-n // count))).astype(int))
    sums, squares = np.zeros((len(starts), p)), np.zeros(len(starts))

    def work(b, state):
        squares[b] = system.make_block(int(starts[b]), count, state, yc=sums[b])
    native_rows.run_blocks(work, len(starts), max(1, min(system.workers, len(starts))))
    total = float(squares.sum())
    beta = sums.sum(axis=0) / total if total > 0 else np.zeros(p)
    return beta if np.isfinite(beta).all() else np.zeros(p)


def collect(solver, layout, p, fo, make_rows, workers, budget=None):
    """The sums of the data of a cycle for the conjugate gradients, and the rows: a System, or None where the rows left
    float's range (the full matrix takes over, which makes such a block in double).  `make_rows(start, end, design, True)` writes
    the rows dI/dp of start:end into the float32 `design` without the correction of the calculated intensity and returns
    (w, c, factor, extras) (native_rows.Correction.parts).  `budget`: the bytes that the rows may take in memory (None:
    fork_blocks.memory_limit).

    The rows that are kept are packed to 8 bits (tk_cg_rows): the products with them, which are bound by the speed of the
    memory, read a quarter of the bytes of float rows.  The sums of the right-hand side are made from the float rows, so the
    rounding of the packed rows cannot move where the refinement ends; that of the cross term of the matrix from the packed
    rows of every chunk, kept or not.

    The blocks of the preconditioner are made from the rows of some of the chunks (SAMPLE); in a later cycle they are those
    of the cycle before (`solver`), scaled by the columns' sizes of this one, until a column has changed by more than STALE,
    and they are made again at once where a column that was 0 is not any more."""
    n = len(fo)
    chunk = chunk_rows(n, p)
    chunks = -(-n // chunk)
    system = System(layout, p, n, chunk, chunks, fo, make_rows, workers, solver)
    system.kept = kept_chunks(chunks, chunk, p, budget)
    try:
        with blas.threads(1):
            system.beta = solver.beta if solver.beta is not None and len(solver.beta) == p else projection(system)
    except native_rows.FloatRange:
        return None
    edges = layout.edges
    sizes = [b - a for a, b in zip(edges, edges[1:])]
    syrk = blas.ssyrk()
    threads = max(1, min(workers, chunks))
    fresh = solver.blocks is None or len(solver.blocks[1]) != p
    step = max(1, n // SAMPLE)          # every step-th chunk for the blocks
    if fresh:
        system.data_blocks = [np.zeros((size, size)) for size in sizes]
    holders = queue.LifoQueue()         # the arrays of the rows of the sampled chunks
    for _ in range(min(threads, max(SAMPLERS, SAMPLE_WORK // (8 * chunk * p)))):
        holders.put({})

    def add(part):
        yo, yc, squares, cross, blocks, sampled = part
        np.add(system.yo, yo, out=system.yo)
        np.add(system.yc, yc, out=system.yc)
        np.add(system.squares, squares, out=system.squares)
        np.add(system.cross, cross, out=system.cross)
        if sampled:
            for total, block in zip(system.data_blocks, blocks):
                total += block

    def make_part():
        return [np.zeros(p), np.zeros(p), np.zeros(p), np.zeros(p),
                [np.zeros((size, size), dtype=np.float32) for size in sizes] if fresh else None, False]
    order = native_rows.InOrder(add, make_part, threads + 2)

    def make_chunk(b, state, part, arrays):
        yo, yc, squares, cross, blocks, sampled = part
        rows_done = [0]
        if sampled and "weighted" not in arrays:
            arrays["weighted"] = np.empty((chunk, p), dtype=np.float32)

        def keep(rows):
            arrays["weighted"][rows_done[0]:rows_done[0] + len(rows)] = rows
            rows_done[0] += len(rows)
        part_of_rows = system.make_packed(b, state, yo, yc, squares, keep if sampled else None, cross)
        if b < system.kept:
            system.stored[b] = part_of_rows
        if sampled:
            # (the clusters' columns side by side, for the BLAS)
            together = system.in_clusters(arrays["weighted"][:rows_done[0]], arrays)
            for first, size, block in zip(edges, sizes, blocks):
                syrk(101, 121, 112, size, len(together), 1.0, together.ctypes.data + first * 4, p, 0.0, block.ctypes.data, size)

    def work(b, state):
        part = order.buffer(b)
        for a in part[:4]:
            a.fill(0.0)
        part[5] = sampled = fresh and b % step == 0
        arrays = holders.get() if sampled else None
        try:
            make_chunk(b, state, part, arrays)
        finally:
            if sampled:
                holders.put(arrays)
        order.put(b, part)
    try:
        with blas.threads(1):
            native_rows.run_blocks(work, chunks, threads, order.stop)
    except native_rows.FloatRange:
        return None
    system.squares = system.squares[layout.order]
    system.cross = system.cross[layout.order]
    if not fresh and lacks_a_column(solver, system.squares):
        solver.blocks = None
        system.release()
        return collect(solver, layout, p, fo, make_rows, workers, budget)         # (the rows again, with the blocks from them)
    if fresh:
        # (the upper triangle only was written: the other is its mirror)
        for block in system.data_blocks:
            block += np.triu(block, 1).T
        if step > 1:
            system.data_blocks = scaled_blocks(edges, system.data_blocks, system.squares)
        if system.finite():         # (else the next cycle would take these blocks, and give a shift of 0)
            solver.blocks = system.data_blocks, system.squares.copy()
    else:
        reuse_blocks(solver, system)
    return system


def scaled_blocks(edges, blocks, squares):
    """The blocks of the data's matrix on the clusters made from the rows of some of the reflections, scaled so that their
    diagonal is the squares of the columns of all the rows (`squares`, stored order): an estimate that a preconditioner can
    take.  A column that the sample does not have (0 in every row of it) gets its square alone."""
    of_sample = np.concatenate([np.diagonal(block) for block in blocks])
    ratio = np.sqrt(np.divide(squares, of_sample, out=np.zeros(len(squares)), where=of_sample > 0))
    out = [block * np.outer(ratio[a:z], ratio[a:z]) for block, a, z in zip(blocks, edges, edges[1:])]
    for block, a, z in zip(out, edges, edges[1:]):
        missed = np.flatnonzero(of_sample[a:z] <= 0)
        block[missed, missed] = squares[a:z][missed]
    return out


def lacks_a_column(solver, squares):
    """Whether the blocks kept from an earlier cycle have nothing of a column that is not 0 now (`squares`, stored order): with
    `FVAR k 0.0` the columns of the coordinates of the atoms of occupancy 0 are 0 in the first cycle, and not after it."""
    then = solver.blocks[1]
    return len(then) == len(squares) and bool(np.any((then <= 0) & (squares > 0)))


def reuse_blocks(solver, system):
    """The blocks of the preconditioner of an earlier cycle, scaled by the columns' sizes of this one; they are made again in the
    next cycle where a column has changed by more than STALE."""
    blocks, then = solver.blocks
    edges = system.layout.edges
    ratio = np.sqrt(np.divide(system.squares, then, out=np.ones(system.p), where=then > 0))
    system.data_blocks = [block * np.outer(ratio[a:z], ratio[a:z]) for block, a, z in zip(blocks, edges, edges[1:])]
    if np.any(ratio > STALE) or np.any((ratio > 0) & (ratio < 1 / STALE)):
        solver.blocks = None


class System:
    """The normal equations of one cycle without their matrix.  Everything is in the order of the layout ("stored order")
    until the solution is taken out."""

    def __init__(self, layout, p, n, chunk, chunks, fo, make_rows, workers, solver):
        self.layout, self.p, self.n, self.chunk, self.chunks = layout, p, n, chunk, chunks
        self.fo, self.make_rows, self.workers, self.solver = fo, make_rows, workers, solver
        self.stored = [None] * chunks               # (rows packed to int8, scales) of each chunk, where there is room
        self.kept = 0                               # the chunks, from the first, that there is room for
        self.yo, self.yc = np.zeros(p), np.zeros(p)             # sum w fo g and sum w fc g, in the order of the parameters
        # what is taken out of the rows that the products are made with before they are rounded (order of the parameters), and
        # sum (sqrt(w) fc) r~ over those rows (stored order once collected)
        self.beta = np.zeros(p)
        self.cross = np.zeros(p)
        self.squares = np.zeros(p)                  # the squares of the columns of the rows (stored order)
        self.data_blocks = None                     # sum of g g^T on the clusters, or a scaled one of an earlier cycle
        self.matrix_data = None                     # (k^2, k, yc2, norm, yc, gk) of `reduce`
        self.iterations, self.ratio, self.bytes = 0, 0.0, 0
        self.regularized = ()
        self.inverses = None

    def finite(self):
        """Whether the sums of the data are numbers (and the blocks of the preconditioner, once they are made)."""
        return all(np.isfinite(a).all() for a in (self.yo, self.yc, self.squares, self.cross, *(self.data_blocks or ())))

    def make_block(self, first, count, state, yo=None, yc=None, squares=None, out=None, scale=None, cross=None):
        """The rows of the reflections first:first + count (BLOCK at most) as the Jacobian gives them, with the correction and
        weighted (tk_cg_rows), in state["design"]; returns sum w fc^2 of them.  Their sums w fo g, w fc g and the squares of
        their columns are added to `yo`, `yc` and `squares`; the rows without `beta` times the scale factor's column, packed to
        int8, go to `out` and the scales of the columns to `scale`, and the sum of the packed rows times sqrt(w) fc is added to
        `cross`."""
        if "design" not in state:
            state["design"] = np.empty((min(BLOCK, self.n), self.p), dtype=np.float32)      # (`projection`: beyond a chunk)
            state["spare"] = tuple(np.zeros(self.p) for _ in range(4))
        spare = state["spare"]
        yo, yc = spare[0] if yo is None else yo, spare[1] if yc is None else yc
        squares, cross = spare[2] if squares is None else squares, spare[3] if cross is None else cross
        if out is None:
            out, scale = np.empty((count, self.p), dtype=np.int8), np.empty(self.p, dtype=np.float32)
        design = state["design"][:count]
        with np.errstate(over="ignore", invalid="ignore"):
            w, c, factor, extras = self.make_rows(first, first + count, design, True)
        columns = np.array([column for column, _ in extras], dtype=np.int64)
        values = np.empty((len(extras), count))
        for row, (_, added) in zip(values, extras):
            row[:] = added
        factor = None if factor is None else np.ascontiguousarray(factor, dtype=float)
        beta = np.ascontiguousarray(self.beta, dtype=float)
        if native_rows.LIB.tk_cg_rows(
                count, self.p, design.ctypes.data, None if factor is None else factor.ctypes.data, len(extras),
                columns.ctypes.data, values.ctypes.data, w.ctypes.data, self.fo[first:first + count].ctypes.data,
                c.ctypes.data, yo.ctypes.data, yc.ctypes.data, out.ctypes.data, scale.ctypes.data, squares.ctypes.data,
                beta.ctypes.data, cross.ctypes.data):
            raise MemoryError("no memory for the rows of %d reflections" % count)
        return float(np.sum(w * c * c))

    def make_packed(self, b, state, yo=None, yc=None, squares=None, each=None, cross=None):
        """(the rows of chunk b packed to int8, the scales of the columns of each BLOCK of them) with the sums of `make_block`;
        `each(rows)` gets the weighted float rows of each block (in the order of the parameters), in an array that the next
        block overwrites."""
        start, end = b * self.chunk, min((b + 1) * self.chunk, self.n)
        packed = np.empty((end - start, self.p), dtype=np.int8)
        scales = np.empty((-(-(end - start) // BLOCK), self.p), dtype=np.float32)
        for k, first in enumerate(range(start, end, BLOCK)):
            count = min(BLOCK, end - first)
            self.make_block(first, count, state, yo, yc, squares, packed[first - start:first - start + count], scales[k], cross)
            if each is not None:
                each(state["design"][:count])
        return packed, scales

    def in_clusters(self, rows, state):
        """`rows` with the columns in the order of the layout (the clusters' side by side), in the thread's own array."""
        if "clusters" not in state or len(state["clusters"]) < len(rows):
            state["clusters"] = np.empty((max(len(rows), min(BLOCK, self.chunk)), self.p), dtype=np.float32)
        out = state["clusters"][:len(rows)]
        native_rows.LIB.tk_cg_order(len(rows), self.p, rows.ctypes.data, self.layout.order.ctypes.data, out.ctypes.data)
        return out

    def make_on_the_host(self):
        """The rows on the host of a cycle whose rows were on a card that failed: those that there is room for are kept, and the
        cross term is made again, from these rows (8 bits, not the card's 16, without `beta` times the scale factor's column) as
        the products are."""
        self.beta = self.solver.beta if self.solver.beta is not None else projection(self)
        sums = np.zeros((self.chunks, self.p))

        def work(b, state):
            part = self.make_packed(b, state, cross=sums[b])
            if b < self.kept:
                self.stored[b] = part
        native_rows.run_blocks(work, self.chunks, max(1, min(self.workers, self.chunks)))
        self.cross = sums.sum(axis=0)[self.layout.order]

    def row_bytes(self):
        """The bytes of the kept rows and their scales."""
        return sum(part[0].nbytes + part[1].nbytes for part in self.stored if part is not None)

    # -- the equations ------------------------------------------------------------------------------------------------------

    def reduce(self, ls):
        """The right-hand side of the data with the scale factor eliminated (as native_rows.reduced_equations, in the order of
        the parameters), and what the products of the data's matrix need; `ls` has the weights and Fc^2 of the build."""
        w, c, o = ls.weights.as_numpy_array(), ls.fc_sq.data().as_numpy_array(), self.fo
        yc2, yoyc = float(np.sum(w * c * c)), float(np.sum(w * o * c))
        k, norm = ls.scale_factor(), ls.sum_w_yo_sq()
        yo, yc = self.yo, self.yc
        self.solver.beta = yc / yc2 if yc2 > 0 and np.isfinite(yc).all() else None        # (of the next cycle's rows)
        ls.scale_cross = (k * yc, yc2)
        grad_k = (yo - 2 * k * yc) / yc2
        rhs = (k * (yo - k * yc) + grad_k * (yoyc - k * yc2)) / norm
        order = self.layout.order
        yc_s, gk_s = yc[order], grad_k[order]
        self.matrix_data = (k * k, k, yc2, norm, yc_s, gk_s)
        data_diagonal = self.squares
        diagonal = (k * k * data_diagonal + 2 * k * yc_s * gk_s + yc2 * gk_s * gk_s) / norm
        # a column that is (nearly) parallel to the scale factor's keeps only the noise of the float rows (single.py)
        single.require_identified(diagonal, k * k * data_diagonal / norm, "after the scale factor was taken out")
        self.diagonal = diagonal
        return rhs

    def finish(self, ls, rhs, restraint_rows, keep=()):
        """The restraint rows, the rows of the origin and the floor of D-50; `rhs` is that of the data (changed in place; both in
        the order of the parameters).  The damping is added when it is known (`damp`).  `keep`: the columns that are not taken
        out for a small diagonal (EXTI's)."""
        order, place = self.layout.order, self.layout.place
        factor = ls.restraint_factor
        self.restraints = []        # (row, column in stored order, value, weight of the row, rows)
        for rows in restraint_rows:
            count = len(rows.delta)
            if not count:
                continue
            counts = np.diff(rows.indptr)
            number = np.repeat(np.arange(count), counts)
            column = place[rows.cols]
            values, weights = np.asarray(rows.vals), factor * np.asarray(rows.weights)
            self.restraints.append((number, column, values, weights, count))
            rhs[:] += factor * np.bincount(rows.cols, weights=values * (rows.weights * rows.delta)[number], minlength=self.p)
            # the diagonal: a row may have a column twice, and the entries add up
            key, inverse = np.unique(number * self.p + column, return_inverse=True)
            summed = np.bincount(inverse, weights=values)
            self.diagonal += np.bincount(key % self.p, weights=weights[key // self.p] * summed * summed, minlength=self.p)
        self.origin = []            # (row in stored order, 1 / strength)
        rows_of_origin = ls.origin_fixing_restraint
        if isinstance(rows_of_origin, origin_restraints.OriginRows):    # (else there are none in the matrix: oop.null)
            diagonal = self.diagonal[place]
            jacobian = ls.reparametrisation.jacobian_transpose_matching_grad_fc()
            if getattr(ls, "block", None) is not None:
                jacobian = ls.block.mask(jacobian)      # (BLOC: blocked.py)
            for row, strength in rows_of_origin.rows(diagonal, jacobian):
                row = row[order]
                self.origin.append((row, 1.0 / strength))
            for row, weight in self.origin:
                self.diagonal += weight * row * row
        affected = np.zeros(self.p, dtype=bool)
        self.floor = 0.0
        largest = float(np.max(self.diagonal)) if self.p else 0.0
        if np.isfinite(largest) and largest > 0:
            self.floor = largest * (np.finfo(float).eps * self.p)
            affected = self.diagonal < self.floor
            for k in keep:
                if self.diagonal[place[k]] > 0:
                    affected[place[k]] = False
        block = getattr(ls, "block", None)
        if block is not None and len(block.fixed) and np.all(np.isfinite(self.diagonal)):    # (else as without BLOC)
            affected[place[block.fixed]] = True         # (the parameters that the block of BLOC does not refine)
            if self.floor <= 0:                         # (the block refines no atom: no diagonal is above 0)
                affected[:] = True
                self.floor = 1.0
        self.affected = affected
        self.diagonal[affected] = self.floor
        rhs[order[affected]] = 0.0
        self.regularized = tuple(sorted(int(order[i]) for i in np.flatnonzero(affected)))
        self.damped = 0.0
        self.added = np.zeros(self.p)

    def damp(self, value):
        """The diagonal becomes (1 + value) times itself (the damping of the iterations)."""
        self.damped = value
        self.added = value * self.diagonal

    def matvec(self, v):
        """The matrix of the equations times v (stored order)."""
        k2, k, yc2, norm, _, gk = self.matrix_data
        inside = np.where(self.affected, 0.0, v)
        product = self.data_product(inside)
        # (of the rows that the product was made with: a card that failed in it changes them)
        cross, h = self.cross, gk + k * self.beta[self.layout.order]
        a, b = float(cross @ inside), float(h @ inside)
        out = (k2 * product + k * (cross * b + h * a) + yc2 * b * h) / norm
        for number, column, values, weights, count in self.restraints:
            t = np.bincount(number, weights=values * inside[column], minlength=count)
            out += np.bincount(column, weights=values * (weights * t)[number], minlength=self.p)
        for row, weight in self.origin:
            out += row * (weight * float(row @ inside))
        out[self.affected] = self.floor * v[self.affected]
        out += self.added * v
        return out

    def data_product(self, v):
        """sum r (r . v) over the packed rows of the data, in float per chunk; `v` and the result in stored order."""
        by_parameter = np.empty(self.p, dtype=np.float32)
        by_parameter[self.layout.order] = v
        v = by_parameter
        sums = np.zeros((self.chunks, self.p), dtype=np.float32)
        lib = native_rows.LIB

        def work(b, state):
            part = self.stored[b]
            if part is None:
                # made again, and packed as the kept ones are: the shift does not depend on the memory there is
                part = self.make_packed(b, state)
                if b < self.kept:           # (a card that failed had the rows: the host keeps them from here on)
                    self.stored[b] = part
            packed, scale = part
            if lib.tk_cg_apply8(len(packed), self.p, BLOCK, packed.ctypes.data, scale.ctypes.data, v.ctypes.data,
                                 sums[b].ctypes.data):
                raise MemoryError("no memory for a product with the rows")
        native_rows.run_blocks(work, self.chunks, max(1, min(self.workers, self.chunks)))
        return sums.sum(axis=0, dtype=np.float64)[self.layout.order]

    # -- the preconditioner and the iterations -------------------------------------------------------------------------------

    def blocks(self):
        """The blocks of the matrix on the clusters."""
        k2, k, yc2, norm, yc, gk = self.matrix_data
        edges = self.layout.edges
        out = []
        for first, last, data in zip(edges, edges[1:], self.data_blocks):
            y, g = yc[first:last], gk[first:last]
            cross = np.outer(y, g)
            block = (k2 * data + k * (cross + cross.T) + yc2 * np.outer(g, g)) / norm
            for number, column, values, weights, count in self.restraints:
                inside = (column >= first) & (column < last)
                if not inside.any():
                    continue
                used, row = np.unique(number[inside], return_inverse=True)
                x = np.zeros((len(used), last - first))
                np.add.at(x, (row, column[inside] - first), values[inside])
                block += (x * weights[used][:, None]).T @ x
            for row, weight in self.origin:
                block += weight * np.outer(row[first:last], row[first:last])
            out_of = self.affected[first:last]
            if out_of.any():
                block[out_of, :] = 0.0
                block[:, out_of] = 0.0
                block[out_of, out_of] = self.floor
            block[np.diag_indices_from(block)] += self.added[first:last]
            out.append(block)
        return out

    def precondition(self):
        """The inverses of the blocks; a block that has no Cholesky factor gets the inverse of its diagonal."""
        self.inverses = []
        with blas.threads(1):
            for block in self.blocks():
                try:
                    np.linalg.cholesky(block)
                    inverse = np.linalg.inv(block)
                    inverse = (inverse + inverse.T) / 2
                except np.linalg.LinAlgError:
                    diagonal = np.diagonal(block)
                    inverse = np.diag(1.0 / np.where(diagonal > 0, diagonal, 1.0))
                self.inverses.append(inverse)

    def apply_preconditioner(self, r):
        z = np.empty(self.p)
        edges = self.layout.edges
        for first, last, inverse in zip(edges, edges[1:], self.inverses):
            z[first:last] = inverse @ r[first:last]
        return z

    def variance(self):
        """An estimate of the diagonal of the inverse of the matrix (in the order of the parameters): that of the blocks'
        inverses, which is not larger."""
        return np.concatenate([np.diagonal(i) for i in self.inverses])[self.layout.place]

    def solve(self, rhs, error_unit):
        """The shift (order of the parameters) for the right-hand side `rhs` (same order).  `error_unit`: the factor that takes
        an error in the norm of the matrix to the largest error of a parameter in its su, sqrt(sum w Fo^4) / GooF."""
        if self.inverses is None:
            self.precondition()
        order = self.layout.order
        r = np.array(rhs, dtype=float)[order]
        x = np.zeros(self.p)
        with blas.threads(1):
            z = self.apply_preconditioner(r)
            direction = z.copy()
            gamma = start = float(r @ z)
            # (r.z is 0 for a right-hand side that is 0, and the shift is 0 then; a preconditioner that is positive definite
            # gives nothing else that is not positive)
            if not (np.isfinite(gamma) and (gamma > 0 or not r.any())):
                raise Breakdown("r.z = %g at the start" % gamma)
            terms = []
            iterations = 0
            while gamma > 0:
                if iterations >= MAX_ITERATIONS:
                    raise Breakdown("not solved in %d iterations" % iterations)
                q = self.matvec(direction)
                curvature = float(direction @ q)
                if not (np.isfinite(curvature) and curvature > 0):
                    raise Breakdown("d.Ad = %g after %d iterations" % (curvature, iterations))
                step = gamma / curvature
                x += step * direction
                r -= step * q
                terms.append(step * gamma)
                iterations += 1
                z = self.apply_preconditioner(r)
                following = float(r @ z)
                if not (np.isfinite(following) and (following >= 0)):
                    raise Breakdown("r.z = %g after %d iterations" % (following, iterations))
                gamma, previous = following, gamma
                if gamma <= NOISE * start:
                    break
                if iterations >= MIN_ITERATIONS:
                    error = np.sqrt(sum(terms[-DELAY:]))
                    if error * error_unit < TOLERANCE or error < FORCING * np.sqrt(sum(terms)):
                        break
                direction = z + (gamma / previous) * direction
        self.iterations = iterations
        self.ratio = float(np.sqrt(max(gamma, 0.0) / start)) if start > 0 else 0.0
        self.bytes = self.row_bytes() + sum(b.nbytes for b in self.inverses) + self.chunks * self.p * 4
        LOG.debug("conjugate gradients: %d iterations, ratio of residuals %.2e, %d bytes, %d of %d chunks of rows kept",
                  iterations, self.ratio, self.bytes, sum(part is not None for part in self.stored), self.chunks)
        out = np.empty(self.p)
        out[order] = x
        return out

    def release(self):
        """Give back the rows and the blocks."""
        self.stored = [None] * self.chunks
        self.data_blocks = self.inverses = self.make_rows = None
        self.restraints = self.origin = ()
