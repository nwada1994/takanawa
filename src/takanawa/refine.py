"""Full-matrix least squares with smtbx, run one SHELXL-like cycle at a time.

Each cycle builds the normal equations, multiplies their diagonal by 1 + damp/1000
(DAMP damp, in SHELXL's units: docs/findings/damp.md), solves, scales the shifts
down if the largest shift/su exceeds limse (DAMP limse), damps the shifts of the
parameters that oscillate, from the second cycle on (`damped_shift`,
docs/findings/convergence-29.md), and applies them.  The statistics of a cycle
are those of the model *before* its shifts, which is also what SHELXL prints for
each cycle.

A hydrogen with U = -T (riding U) is not a refined parameter in SHELXL: its U
is set to T times the Ueq of its atom after every cycle, and it does not
contribute to the derivatives of that atom's U (manual, atom instructions and
NEUT).  smtbx's u_iso_proportional_to_pivot_u_eq would chain those
derivatives in, so here such U are fixed values updated before each cycle;
the smtbx reparametrisation and least-squares objects are rebuilt for every
cycle to take the new values (docs/findings/riding-hydrogens.md).
"""

from __future__ import annotations

import math
import time
from dataclasses import dataclass

import numpy as np
from cctbx import adptbx, uctbx, xray
from cctbx.array_family import flex
from libtbx import object_oriented_patterns as oop
from scitbx.lstbx import normal_eqns_solving
from smtbx.refinement import constraints, least_squares
from smtbx.refinement.constraints.adp import u_iso_proportional_to_pivot_u_eq

from . import adp, blas, blocked, cg, cycle_tables, dwcut, extinction, gpu, gpu_matrix, gpu_solve, inverse, lapack, listing, native_rows, native_tables, origin, reflections
from . import restraints, single
from . import swat as swat_module
from . import extinction as extinction_module
from . import fourier_data as fourier
from . import stats as stats_module
from .normal_eqns import _refuse_unsupported_corrections, data_normal_equations
from .linear_constraints import site_transform, u_transform
from .shelx import bloc as bloc_module
from .shelx import insfile as insfile_module
from .shelx import torsion_axis
from .shelx.constraints import PlainConnectivity, listed_parameters, rigid_rotatable_expandable_group_listed


# shelxl lets a Ueq of -1e-9 through and stops at -1e-8 (a sum of U's that is zero up to rounding
# must not stop)
BAD_UEQ_TOLERANCE = 5e-9


class NegativeOccupancyError(ValueError):
    """An occupancy became negative during refinement."""


def _predicted_negative_occupancies(atoms, occupancy_before, jacobian, shift):
    """(atom, value) of each occupancy that the shift takes below zero.

    atoms: the scatterer of each column of jacobian (Refinement._occupancy_jacobian()).
    The occupancy is linear in the independent parameters (a free variable's
    constraint, a special position's multiplier), so the value is the one before the
    solver plus the change that the shift makes through jacobian.  smtbx's
    apply_shifts() sets a negative independent value to 0.0001 without an error, so
    the value after the solver cannot show that it was negative.  An occupancy that
    the shift takes to 0 is allowed (D63), so a value is negative only beyond the
    rounding of the sum, 16 machine epsilons of the sum of its absolute terms: a
    complement at -21.3 taken exactly to 0 can come out as -2.2e-16.
    """
    before = np.asarray(occupancy_before, dtype=float)[list(atoms)]
    shift = np.asarray(list(shift), dtype=float)
    jacobian = np.asarray(jacobian, dtype=float)
    values = before + shift @ jacobian
    rounding = 16 * np.finfo(float).eps * (np.abs(before) + np.abs(shift) @ np.abs(jacobian))
    return [(int(i), float(value)) for i, value, tol in zip(atoms, values, rounding)
            if value < -tol]


def display_labels(ins):
    """The name of every atom of the .ins as shelxl lists it: with the letter of its part
    (O2B^b for PART 2)."""
    return [listing.display_name(a.name, a.element, a.residue_number, a.part) for a in ins.atoms]


def find_bad_ueq_dependence(ins):
    """The first atom, in the order of the file, whose U is a multiple of the Ueq of an
    atom that has a negative Ueq in the input, as its listed name, or None.  shelxl
    stops there with ' ** BAD Ueq DEPENDENCE FOR H1 **' after it has read the whole input
    (an atom it does not know, an incomplete AFIX group and the like come first), and
    before it sets the model up and empties name.fcf (a Ueq of 0 is let through, and so is
    one of -1e-9; -1e-8 is not), and only at the input: an atom that turns negative during
    the run is not stopped (docs/findings/npd.md).  `ins` is the parsed .ins
    (shelx.insfile.read): the Ueq is that of the U as it is written, before anything is
    raised for the calculation."""
    unit_cell = uctbx.unit_cell(ins.cell)
    ueq = []
    first = None
    for i, atom in enumerate(ins.atoms):
        if atom.is_isotropic:
            factor = atom.riding_u_factor
            if factor is None:
                u = atom.u[0].value(ins.fvar)
            else:
                if first is None and ueq[atom.u_reference] < -BAD_UEQ_TOLERANCE:
                    first = i
                u = factor * ueq[atom.u_reference]
        else:
            u11, u22, u33, u23, u13, u12 = (c.value(ins.fvar) for c in atom.u)
            u = adptbx.u_star_as_u_iso(
                unit_cell, adptbx.u_cif_as_u_star(unit_cell, (u11, u22, u33, u12, u13, u23)))
        ueq.append(u)
    return None if first is None else display_labels(ins)[first]


# smtbx puts an isotropic U that went lower back to the floor, and one that went higher back to
# the cap, when it applies the shifts (shelxl lets it down to -0.001 and up to 2.0)
SMTBX_U_ISO_FLOOR = 0.0001
SMTBX_U_ISO_CAP = 1.0
# the wR2 from which the end of the builds of `evaluate` is made again from another start (Refinement._scale_not_collapsed): where the
# scale factor has fallen towards 0 the calculated intensities hardly correlate with the observed ones, and wR2 is near 1, but not
# always 1 (0.99 and lower were seen), while a model that has found its scale has less, mostly far less.  The end with the smaller
# wR2 of the two is kept, so a model that is bad at its right scale only costs the builds (docs/findings/ls0-and-sigma0.md, section 5)
COLLAPSED_WR2 = 0.8
# ... where it is smaller by this at least: a collapse costs 0.1 and more, and the ends of a bad model that has not collapsed differ by
# less than 0.004, which is no reason to leave the path of the first start
COLLAPSE_GAIN = 0.01


@dataclass
class Cycle:
    number: int
    stats: stats_module.Statistics
    max_shift_over_su: float | None     # over the least-squares parameters
    seconds: float
    # for the listing (listing.py): the shifts of this cycle, as shelxl lists them
    mean_shift_over_su: float | None = None
    max_shift_signed: float | None = None       # the largest |shift/su|, signed
    max_shift_parameter: tuple = ("", "")       # (label, atom) of that parameter
    max_displacement: float | None = None       # largest atom move, Angstrom
    max_displacement_atom: str = ""
    max_du: float | None = None                 # largest change of an atom's Ueq
    max_du_atom: str = ""
    restrained_goof: float | None = None
    n_restraints: int = 0
    display_rows: tuple = ()
    extinction_row: tuple | None = None
    basf_row: tuple | None = None
    basf_rows: tuple = ()
    swat_rows: tuple | None = None
    parameters: tuple = ()          # the parameter table of the cycle (cycle_tables.ListedParameter)
    unverified_dist_atoms: frozenset = frozenset()  # the first H of the AFIX n = 4 groups (see Refinement)
    correlation: object = None      # the largest correlation matrix elements (cycle_tables.Correlation)
    is_last: bool = False           # the cycle that ends the run (set by `run`)
    tables_error: str | None = None     # why the parameter table and the correlations are missing
    sites_at_start: tuple = ()      # the position of every atom the cycle starts from (the riding atoms placed)
    # a cycle of CGLS solved by conjugate gradients (cg.py): its iterations, ratio of residuals and bytes (None: the full matrix)
    cg_iterations: int | None = None
    cg_ratio: float | None = None
    cg_memory: int | None = None
    # why CGLS went over to the full matrix in this cycle, or None (once a run: cg.Solver)
    cg_given_up: str | None = None
    # with BLOC: the parameters that the cycle refines (None: all of them), and whether its block has positions and sof or U
    n_used: int | None = None
    shift_sites: bool = True
    shift_u: bool = True


class _JacobianRows:
    """The rows of the Jacobian of the independent parameters (`jt`: independents x full parameters, sparse) that `_parameter_names` looks
    at, from its non-zero entries: the dense matrix of 6600 x 19000 is a gigabyte, and a pass over a row of it for each of 6600 parameters."""

    def __init__(self, jt):
        self.jt = jt
        self.n = jt.n_rows
        entries = {}
        for j, column in enumerate(jt.cols()):
            for i, value in native_rows.entries(column):
                entries[(i, j)] = value             # (as `native_rows.dense_matrix` assigns them: the last of a place)
        keys = sorted(entries)                      # by row, then column
        self.columns = np.array([j for _, j in keys], dtype=np.int64)
        self.values = np.array([entries[key] for key in keys], dtype=float)
        rows = np.array([i for i, _ in keys], dtype=np.int64)
        self.start = np.searchsorted(rows, np.arange(self.n + 1))
        self._entries, self._dense = entries, None

    def row(self, k):
        """(the columns where the row k is not 0, in order; the values there)."""
        columns, values = self.columns[self.start[k]:self.start[k + 1]], self.values[self.start[k]:self.start[k + 1]]
        nonzero = values != 0
        return columns[nonzero], values[nonzero]

    def largest(self, k):
        """The column of the largest |value| of the row k (the first, where there are several; 0 for a row of zeros)."""
        columns, values = self.row(k)
        return int(columns[int(np.argmax(np.abs(values)))]) if len(values) else 0

    def value(self, k, column):
        return self._entries.get((k, column), 0.0)

    def dense(self):
        if self._dense is None:
            self._dense = native_rows.dense_matrix(self.jt)
        return self._dense


DEFER_TABLES = True        # (a test turns it off to compare)


class _Deferred:
    """The tables of a cycle and what is written of it (`callback(cycle)`), made once by whoever comes first: the thread that waits for the
    card (`gpu.run_idle`) or `Refinement.run`.  An exception is kept in `error` (the card's wait must not see it); what is not one
    (Ctrl-C) is raised where it happens."""

    def __init__(self, work, callback, cycle):
        self.work, self.callback, self.cycle, self.error = work, callback, cycle, None

    def __call__(self):
        work, callback, cycle = self.work, self.callback, self.cycle
        self.work = self.callback = self.cycle = None       # (the matrix of the cycle is let go as soon as its tables are made)
        if work is None:
            return
        try:
            work()
            if callback is not None:
                callback(cycle)
        except Exception as error:      # noqa: BLE001 - `Refinement.run` raises it
            self.error = error


def _inflation(direct, inverse):
    """The largest A_ii (A^-1)_ii = 1 / (1 - R_i^2), from the diagonals of A and of its inverse (R_i: the multiple correlation of the
    parameter i with the others); inf where one is not finite."""
    product = direct * inverse
    return float(np.max(product)) if product.size and np.all(np.isfinite(product)) else float("inf")


def _cholesky_failure(error):
    """Whether a RuntimeError is scitbx's failure to factorise a singular normal matrix."""
    return "cholesky.failure" in str(error)


class _OnceInverted:
    """The least-squares object of one cycle, with its covariance matrix kept:
    smtbx inverts the normal matrix on every call of covariance_matrix() (about
    1.5 s for 1500 parameters), so the solver's shifts/su and the listing share
    one inversion."""

    def __init__(self, ls, scale=1, before_step=None):
        self._ls = ls
        self._scale = scale
        self._covariance = None
        # called with the solver's step (changed in place) after the limse scaling, just before
        # the step is applied: the place of `Refinement._damp_oscillation`
        self._before_step = before_step

    def step_forward(self):
        if self._before_step is not None:
            self._before_step(self._ls.step())
        self._ls.step_forward()

    def covariance_matrix(self):
        if self._covariance is None:
            # (a matrix of its own: scaled where it is, not in a copy; the factor is not asked again: `last`)
            last = {"last": True} if getattr(self._ls, "hands_over_inverse", False) else {}     # (smtbx's own class has no such argument)
            self._covariance = self._ls.covariance_matrix(**last)
            self._covariance *= self._scale**2
        return self._covariance

    def approximate_variances(self):
        return self._ls.approximate_variances(self._scale)

    def __getattr__(self, name):
        return getattr(self._ls, name)


# the part of the shift that is applied in every cycle of BLOC (SHELXL; without BLOC it is so in the first cycle only, which takanawa
# leaves out: spec D-10)
BLOC_SHIFT = 0.75


def _shrink_block_step(step):
    """The shift that is applied in a cycle of BLOC: `step` (a flex array, changed in place) times BLOC_SHIFT."""
    step *= BLOC_SHIFT


def damped_shift(shift, previous):
    """The shift that is applied for the shift `shift` of this cycle (after the limse scaling),
    given the shift `previous` of the last cycle (also before this rule), parameter by parameter.

    shelxl watches the shift of every parameter in each cycle and reduces the multiplier of one that
    tends to oscillate "to a value between 0.5 and 1" (the manual, CGLS; no effect on the su).  The
    value follows the factor clip(0.75 + 0.25 previous/shift, 0.5, 1) that docs/findings/shift-rule.md
    found in shelxl's output (docs/findings/convergence-29.md), i.e. the shift is 0.75 shift + 0.25 previous, kept between half the
    shift and the shift.  A shift of the same sign as the last one and not larger than it stays as it
    is, one that reverses the sign of a shift of the same size is halved, and 0 stays 0.
    `previous` None (the first cycle, or the parameters changed): the shift as it is (spec D-10)."""
    shift = np.asarray(shift, dtype=float)
    if previous is None:
        return shift.copy()
    previous = np.asarray(previous, dtype=float)
    return np.clip(0.75 * shift + 0.25 * previous, np.minimum(0.5 * shift, shift),
                   np.maximum(0.5 * shift, shift))


def _unidentifiable(diagonal):
    """(the columns that `_regularize_unidentifiable_columns` projects out, the floor) for the diagonal of the normal matrix."""
    if not diagonal.size:
        return (), 0.0
    largest = float(np.max(diagonal))
    if not math.isfinite(largest) or largest <= 0:
        return (), 0.0
    floor = largest * (np.finfo(float).eps * diagonal.size)
    return np.flatnonzero(diagonal < floor), floor


def _small_by_units(affected, diagonal, keep):
    """`affected` without the columns of `keep` that have a diagonal above 0.  EXTI's column is small by its units only: at
    the wavelength of electrons (0.02 A) its derivative, which has lambda^3, leaves a diagonal 1e-15 of the largest one,
    and SHELXL refines it (docs/findings/sfac-long.md)."""
    return [j for j in affected if not (j in keep and diagonal[j] > 0)]


def _columns_small_by_units(ls):
    """The columns of the normal matrix of `ls` that `_small_by_units` is to leave (EXTI's)."""
    extinction = ls.reparametrisation.extinction
    if isinstance(extinction, xray.shelx_extinction_correction) and extinction.grad:
        return (int(extinction.grad_index),)
    return ()


def _fixed_by_block(ls):
    """The independent parameters that the block of the cycle of `ls` does not refine."""
    block = getattr(ls, "block", None)
    return () if block is None else block.fixed


def _with_fixed(affected, floor, fixed, diagonal):
    """The columns to take out of the matrix with the diagonal `diagonal` and their diagonal element, with the parameters
    `fixed` by BLOC among them (their rows are zeros already).  A block that refines no atom can leave no diagonal above 0
    (the scale factor is solved apart): then every column is taken out, its element 1.  Where a diagonal element is not a
    number the columns stay, and the cycle fails as without BLOC."""
    if not len(fixed) or not np.all(np.isfinite(diagonal)):
        return affected, floor
    if floor <= 0:
        return np.arange(diagonal.size), 1.0
    return np.union1d(np.asarray(affected, dtype=np.int64), fixed), floor


def _regularize_unidentifiable_columns(packed, right_hand_side, keep=(), fixed=()):
    """Project numerically zero columns out of the step, keeping finite covariance.

    Only N[j,j] < eps64 * n * max(diag(N)) is affected.  The retained block and
    its right-hand side are untouched; removed columns get this positive floor.
    This keeps the parameter count and a finite covariance instead of taking an enormous
    step along a numerically zero derivative.  It does not explore a nonlinear minimum
    away from a symmetric starting point (docs/findings/singular-normal-matrix.md).
    """
    diagonal = np.asarray(packed.matrix_packed_u_diagonal(), dtype=float)
    affected, floor = _unidentifiable(diagonal)
    affected = _small_by_units(affected, diagonal, keep)
    affected, floor = _with_fixed(affected, floor, fixed, diagonal)
    size = diagonal.size
    if len(affected):
        _take_out_columns(packed, size, np.asarray(affected, dtype=np.int64), floor)
    for column in affected:
        right_hand_side[int(column)] = 0
    return tuple(int(i) for i in affected)


def _take_out_columns(packed, size, columns, floor):
    """In the packed upper triangle `packed` of order `size`, zeros in the rows and columns `columns` and `floor` on their
    diagonal.  A row of the matrix at a time: BLOC takes out most of the parameters of a large structure."""
    out = np.zeros(size, dtype=bool)
    out[columns] = True
    mask = np.empty(size * (size + 1) // 2, dtype=bool)
    start = 0
    for row in range(size):
        end = start + size - row
        mask[start:end] = True if out[row] else out[row:]
        start = end
    packed.set_selected(flex.bool(mask), 0.0)
    diagonal = columns * size - columns * (columns - 1) // 2
    packed.set_selected(flex.size_t(diagonal.astype(np.uint64)), float(floor))


def _undetermined_scalars(target_scalars, rows):
    """Numbers of the target-only FVARs that the restraint rows do not fix.

    The rows are the distance, CHIV and SUMP rows: the data do not see these FVARs.  When the
    rows have a rank below the number of FVARs, only a combination of them is fixed, and the
    FVARs with a nonzero component in the null space are the ones left free.
    """
    numbers = list(target_scalars)
    if not numbers:
        return ()
    columns = [target_scalars[n].parameter.index for n in numbers]
    design = np.vstack([r.columns(columns) for r in rows])
    if not design.shape[0]:
        return tuple(numbers)
    if np.linalg.matrix_rank(design) == len(columns):
        return ()
    _, s, vt = np.linalg.svd(design)
    rank = int(np.sum(s > s.max() * max(design.shape) * np.finfo(float).eps))
    null = vt[rank:].T
    return tuple(n for n, row in zip(numbers, null) if np.linalg.norm(row) > 1e-8)


class _NoOrder:
    """The reparametrisation of a least-squares object whose C++ base is made later (`_stable_least_squares`): of order 0 for the
    constructor of the base, which makes two triangles of the normal matrix (350 MB for 6600 parameters, 0.12 s of the first touch of the
    pages), and the reparametrisation itself for everything else."""

    n_independents = 0

    def __init__(self, reparametrisation):
        self.__dict__["_real"] = reparametrisation

    def __getattr__(self, name):
        return getattr(self._real, name)


class _ConjugateGradients:
    """What a CGLS cycle changes of scitbx's solver (put before it in the bases): the damping goes into the system of the conjugate
    gradients, and the limit of the shifts (DAMP's second number) takes the estimate of the su that they allow.  A build that made
    the matrix is solved as usual."""

    def do_damping(self, value):
        if self.non_linear_ls.cg_system is None:
            return super().do_damping(value)
        self.non_linear_ls.cg_system.damp(value)

    def do_scale_shifts(self, limit_shift_over_su):
        if self.non_linear_ls.cg_system is None:
            return super().do_scale_shifts(limit_shift_over_su)
        x = self.non_linear_ls.step()
        ratio = flex.abs(x / flex.sqrt(self.non_linear_ls.approximate_variances()))
        largest = flex.max(ratio)
        if largest > limit_shift_over_su:
            x *= limit_shift_over_su / largest
        return False


class _ConjugateGradientIterations(_ConjugateGradients, normal_eqns_solving.naive_iterations_with_damping_and_shift_limit):
    """scitbx's solver for a CGLS cycle."""


class _ShiftLimitWithoutAtoms(normal_eqns_solving.naive_iterations_with_damping_and_shift_limit):
    """scitbx's solver where no parameter of an atom is refined (OSF with EXTI, BASF or SWAT only): scitbx takes the largest
    shift/su of the atoms' parameters for its test of convergence, and stops with an error on none of them."""

    def do_scale_shifts(self, limit_shift_over_su):
        x = self.non_linear_ls.step()
        esd = self.non_linear_ls.covariance_matrix().matrix_packed_u_diagonal()
        largest = flex.max(flex.abs(x / flex.sqrt(esd)))
        if largest > limit_shift_over_su:
            x *= limit_shift_over_su / largest
        return False


class _ConjugateGradientWithoutAtoms(_ConjugateGradients, _ShiftLimitWithoutAtoms):
    """`_ShiftLimitWithoutAtoms` for a CGLS cycle (the atoms all fixed, EXTI or BASF refined)."""


def _stable_least_squares(*args, defer_base=False, **kwargs):
    """The least-squares object of a cycle.  `defer_base`: its C++ base (the normal matrix, which nothing needs before the sums of the cycle
    are made) is made by `ensure_base`, which `native_rows.build` has the thread that waits for the card do (`gpu.add_idle`) or does itself
    where the sums are not made on the card (`leave`)."""
    # smtbx evaluates the data objective and scale; numpy assembles data and
    # restraint equations, followed by origin fixing and regularization.
    class StableLeastSquares(least_squares.crystallographic_ls_class()):
        _factor = _lapack_step = None       # LAPACK's, of the last `solve`
        base_pending = None                 # the order of the C++ base that is not made yet
        hands_over_inverse = True           # `covariance_matrix(last=True)` hands the inverse of the factor over, without a copy
        restraints_made = None              # the `objective_only` of the build whose restraint rows are made (`evaluate_restraints`)
        single = None                       # single.Single of the refinement (Refinement._setup)
        built_single = False                # the last normal matrix was made in single precision
        for_final_su = False                # the matrix of the final su (single.py)
        final_double = False                # ... made in double on the CPU even where the card could make it
        final_card = False                  # the last matrix of the final su was made on the card (native_rows.final_sums)
        final_scale = None                  # the scale factor of the weights of the matrix of the final su, kept for a second build of it
        final_inflation = None              # the largest D_i (A^-1)_ii of that matrix (`Refinement._final_matrix_is_reliable`)
        final_noise = None                  # the diagonal of that matrix before the scale factor was taken out (native_rows.reduced_equations)
        card_product = None                 # the gpu.Product that made the sum of this matrix on the card (`--gpu`), which may solve it
        card_matrix = None                  # gpu_matrix.CardMatrix: the matrix itself stayed on the card (`--gpu`)

        cg = None                           # cg.Solver of a CGLS refinement (Refinement._setup)
        block = None                        # blocked.CycleBlock of a cycle of BLOC
        cycle_in_double = False             # the matrix of this cycle is made in double: its su are kept (BLOC)
        cg_system = None                    # cg.System of the last build, where conjugate gradients solve it
        cg_rhs = None                       # its right-hand side
        base_order0 = False                 # the base was made of order 0: there is no normal matrix (CGLS, cg.py)

        def ensure_base(self):
            """Make the C++ base of the object if it is not made."""
            n = self.base_pending
            if n is not None:
                self.non_linear_ls_engine.__init__(self, n)
                self.base_pending = None
                self.base_order0 = not n

        def chi_sq(self):
            if self.base_order0:            # (the degrees of freedom of the refinement, not those of the base of order 0)
                degrees = self.n_equations - self.reparametrisation.n_independents
                return 2 * self.objective() * self.sum_w_yo_sq() / degrees
            return super().chi_sq()

        def opposite_of_gradient(self):
            return self.cg_rhs if self.cg_system is not None else super().opposite_of_gradient()

        def is_finalised(self):
            return self.base_pending is None and self.finalised

        def build_up(self, objective_only=False):
            if self.base_pending is not None:
                # CGLS (cg.py) has no normal matrix: the base is of order 0, which holds the sums of the residuals
                order0 = self.cg is not None and not self.for_final_su and self.cg.usable(self)
                self.base_pending = 0 if order0 else self.reparametrisation.n_independents
            if not objective_only:
                self.cg_system = self.cg_rhs = None
            if self.base_pending is not None and (objective_only or not native_rows.usable(self)):
                self.ensure_base()
            self._factor = self._lapack_step = None
            self.restraints_made = None
            if not objective_only:
                self.built_single = False
                self.final_card = False
                self.card_product = None
                self.card_matrix = None
                self.final_noise = None
            correction = self.dw_correction
            if correction is not None:
                if (self.f_mask is not None
                        and self.f_mask is not getattr(self, "_dw_f_mask", None)):
                    raise NotImplementedError("f_mask: external mask with DW correction")
                if not self.is_finalised():
                    self.reparametrisation.linearise()
                    self.reparametrisation.store()
                if self.abin_f is not None:
                    # `Refinement._setup` stops an atom below the floor of the Debye-Waller exponent with ABIN before
                    # this (the sum of the correction and A + iB was not compared with shelxl)
                    raise NotImplementedError("ABIN with the Debye-Waller correction is not verified")
                delta, _ = correction.differences(self.observations.fo_sq.indices())
                self.f_mask = self.observations.fo_sq.array(data=flex.complex_double(delta))
                self._dw_f_mask = self.f_mask
            # The parent otherwise adds manager rows even for objective_only.
            manager = self.restraints_manager
            self.restraints_manager = None
            exti = self.reparametrisation.extinction
            exti_scale = None
            again = getattr(self, "wght_terms", None) is not None       # (smtbx weighs with a and b only)
            if isinstance(exti, xray.shelx_extinction_correction) or self.swat is not None or again:
                # the scale factor the parent weighs this build with (None: its first,
                # sigma-weighted pass finds one)
                exti_scale = (self.scale_factor() if self.is_finalised()
                              else self.initial_scale_factor)
            native = native_rows.usable(self)
            if native and not objective_only:
                _refuse_unsupported_corrections(self)
            try:
                if native:
                    result = native_rows.build(self, objective_only)
                else:
                    result = super().build_up(objective_only=True)
            finally:
                self.restraints_manager = manager
            if not native and isinstance(exti, xray.shelx_extinction_correction):
                self._extinction_weights(exti, exti_scale)
            if not native and self.swat is not None:
                self._swat_objective(exti_scale)
            if not native and again and not isinstance(exti, xray.shelx_extinction_correction) and self.swat is None:
                self._terms_weights(exti_scale)
            diff = self.observations.fo_sq.data() - self.scale_factor() * self.fc_sq.data()
            self.data_Q = flex.sum(self.weights * diff * diff)
            if self.restraints_made is not objective_only:
                self.evaluate_restraints(objective_only)        # (the thread that waited for the card may have made them: `native_rows.build`)
            self.restraint_factor = self.data_Q / self.observations.fo_sq.size() / self.sum_w_yo_sq()
            self.matrix_built = not objective_only
            self.covariance_damped = False
            if not objective_only:
                packed, rhs = native_rows.reduced_equations(self) if native else data_normal_equations(self)
                restraint_rows = (self.native_rows, self.chiv_rows, self.flat_rows, self.sump_rows, self.delu_rows,
                                  self.rigu_rows, self.similar_adp_rows, self.sadi_rows)
                if isinstance(packed, cg.System):
                    values = rhs.as_numpy_array()
                    packed.finish(self, values, restraint_rows, _columns_small_by_units(self))
                    self.cg_system, self.cg_rhs = packed, flex.double(values)
                    self.regularized_columns = packed.regularized
                    return result
                aliased = []
                if self.swat is not None:
                    aliased = swat_module.scale_damping(
                        packed.diagonal() if isinstance(packed, gpu_matrix.CardMatrix)
                        else packed.matrix_packed_u_diagonal().as_numpy_array(),
                        self.scale_cross, self.sum_w_yo_sq(), self.swat.grad_indices, self.swat_damping)
                if isinstance(packed, gpu_matrix.CardMatrix) and aliased:
                    packed.bring_back(self)             # (the few elements that SHELXL's damping adds are added by the host)
                    self._add_to_matrix(aliased)
                elif isinstance(packed, gpu_matrix.CardMatrix):
                    if self._build_on_card(packed, rhs, restraint_rows):
                        return result                   # (else the matrix came back: the host's triangle has the sums)
                else:
                    self.normal_matrix_packed_u().__iadd__(packed)
                    self._add_to_matrix(aliased)
                self.opposite_of_gradient().__iadd__(rhs)
                for rows in restraint_rows:
                    rows.add_to(self.normal_matrix_packed_u(), self.opposite_of_gradient(),
                                self.restraint_factor)
                self.origin_fixing_restraint.add_to(
                    self.step_equations(),
                    blocked.derivative_jacobian(self),
                    self.reparametrisation.asu_scatterer_parameters)
                if not getattr(self, 'linear_transform', None):
                    self.regularized_columns = _regularize_unidentifiable_columns(
                        self.normal_matrix_packed_u(), self.opposite_of_gradient(), _columns_small_by_units(self),
                        _fixed_by_block(self))
            return result

        def _add_to_matrix(self, entries):
            """Add [(i, j, value)], i <= j, to the packed upper triangle of the normal matrix."""
            if entries:
                matrix, n = self.normal_matrix_packed_u(), len(self.opposite_of_gradient())
                for i, j, value in entries:
                    matrix[i * (2 * n - i + 1) // 2 + j - i] += value

        def _build_on_card(self, matrix, rhs, restraint_rows):
            """What `build_up` does to the matrix after the sums, for a matrix that stayed on the card (gpu_matrix.py): the host's
            packed triangle gets the diagonal only.  (Linear constraints are not taken: gpu_matrix.keeper.)  False where the card
            has no memory for the places of the restraints: the matrix has then come back, with nothing added to it."""
            if not matrix.place(restraint_rows):
                matrix.bring_back(self)
                return False
            diagonal = matrix.assemble(self, rhs, restraint_rows)
            affected, floor = _unidentifiable(diagonal)
            affected = _small_by_units(affected, diagonal, _columns_small_by_units(self))
            affected, floor = _with_fixed(affected, floor, _fixed_by_block(self), diagonal)
            if matrix.project(self, affected, floor):
                self.card_matrix = matrix
            else:                                       # (no memory for the projection: the host's, on the matrix as it is)
                matrix.bring_back(self)
                self.regularized_columns = _regularize_unidentifiable_columns(
                    self.normal_matrix_packed_u(), self.opposite_of_gradient(), _columns_small_by_units(self),
                    _fixed_by_block(self))
            return True

        def evaluate_restraints(self, objective_only):
            """The rows of the restraints (`native_rows` ... `sadi_rows`), their number and their sum of squares: they are made from the
            structure and the parameters of the cycle, not from the sums of the reflections, so the thread that waits for the card can make
            them (`try_restraints`)."""
            self.restraints_made = None
            # the rows of the restraints: their derivatives only for a build that goes into the normal equations (and for the
            # FVARs that the rows have to determine, whose check looks at them)
            context = restraints.Context(self.xray_structure, self.reparametrisation,
                                         None if self.block is None else blocked.derivative_jacobian(self))
            derivatives = not objective_only
            variables, gradients = self.variable_values(), self.variable_gradients()
            scalar_derivatives = derivatives or bool(self.target_scalars)
            self.native_rows = restraints.evaluate_distances(
                self.distance_restraints, self.xray_structure, self.reparametrisation,
                variables, gradients, scalar_derivatives, context)
            self.chiv_rows = restraints.evaluate_chiv(
                self.chiv_restraints, self.xray_structure, self.reparametrisation,
                variables, gradients, scalar_derivatives, context)
            self.sump_rows = restraints.evaluate_sump(
                self.sump_restraints, variables, gradients,
                self.reparametrisation.n_independents)
            for number, scalar in self.target_scalars.items():
                column = scalar.parameter.index
                if not (self.native_rows.touches(column) or self.chiv_rows.touches(column) or self.sump_rows.touches(column)):
                    raise ValueError('FVAR %d is used only by inactive or zero-coefficient '
                                     'distance targets; its su is undefined' % number)
            undetermined = _undetermined_scalars(
                self.target_scalars, (self.native_rows, self.chiv_rows, self.sump_rows))
            if undetermined:
                raise ValueError('FVAR %s not determined by the distance, CHIV and SUMP rows, which fix '
                                 'only a combination of them; its su is undefined'
                                 % ', '.join(str(n) for n in undetermined))
            self.delu_rows = restraints.evaluate_delu(
                self.delu_restraints, self.xray_structure, self.reparametrisation, derivatives, context)
            self.rigu_rows = restraints.evaluate_rigu(
                self.rigu_restraints, self.xray_structure, self.reparametrisation, derivatives, context)
            self.similar_adp_rows = restraints.evaluate_similar_adp(
                self.similar_adp_restraints, self.xray_structure, self.reparametrisation, derivatives, context)
            self.flat_rows = restraints.evaluate_flat(
                self.flat_restraints, self.xray_structure, self.reparametrisation, derivatives, context)
            self.sadi_rows = restraints.evaluate_equivalent_distances(
                self.sadi_restraints, self.xray_structure, self.reparametrisation, derivatives, context)
            self.n_restraints = self.native_rows.reported_count + self.chiv_rows.reported_count + self.flat_rows.reported_count + self.sump_rows.reported_count + self.delu_rows.reported_count + self.rigu_rows.reported_count + self.similar_adp_rows.reported_count + self.sadi_rows.reported_count
            self.restraint_R = self.native_rows.sum_z2 + self.chiv_rows.sum_z2 + self.flat_rows.sum_z2 + self.sump_rows.sum_z2 + self.delu_rows.sum_z2 + self.rigu_rows.sum_z2 + self.similar_adp_rows.sum_z2 + self.sadi_rows.sum_z2
            self.restraints_made = objective_only

        def try_restraints(self, objective_only):
            """`evaluate_restraints` for the thread that waits for the card; what goes wrong in it goes wrong again, where it is raised,
            in `build_up`."""
            try:
                self.evaluate_restraints(objective_only)
            except Exception:       # noqa: BLE001
                self.restraints_made = None

        def refuse_not_finite(self, corrected):
            # a negative mixed intensity (a negative BASF) with an EXTI that makes 1 + 0.001 x I lambda^3 / sin 2 theta
            # negative: shelxl itself gives NaN (and stops); not verified
            bad = int(np.flatnonzero(~np.isfinite(corrected))[0])
            raise ValueError("takanawa does not support HKLF 5 data with EXTI when the extinction multiplier of a measurement "
                             "is not a number: the mixed intensity of the measurement at %s is negative enough to make "
                             "1 + 0.001 x I lambda^3 / sin 2 theta not positive; not verified"
                             % (tuple(int(v) for v in self.hklf5.labels[bad]),))

        def _extinction_weights(self, exti, scale):
            """Keep the extinction multipliers m of this build (extinction_multipliers: the
            state of the build, before the shifts of the cycle) and replace the weights smtbx
            made by SHELXL's, where the b term carries m (extinction.py), with the scale factor
            and the objective made from them.  smtbx weighs m I as if it were a plain Fc^2."""
            fo = self.observations.fo_sq
            corrected = self.fc_sq.data().as_numpy_array()
            hklf5 = getattr(self, "hklf5", None)
            indices = fo.indices()
            relabelled = False
            if hklf5 is not None:
                # the multiplier of a measurement is made from its label (the index of its last line that is not
                # systematically absent), where smtbx made it from the index of the observation line (the same index
                # unless the observation is absent): the corrected intensity m I of those measurements is made again
                # (docs/findings/hklf5-abin-twst.md, `T-1c fix`, M1)
                indices = hklf5.labelled().indices()
                moved = hklf5.relabelled()
                relabelled = bool(moved.size)
                if relabelled:
                    unit_cell = self.xray_structure.unit_cell()
                    smtbx_indices = [fo.indices()[int(i)] for i in moved]
                    m_smtbx = extinction.multipliers(exti, unit_cell, self.wavelength, smtbx_indices, corrected[moved])
                    raw = corrected[moved] / m_smtbx
                    m_label = extinction.multipliers_of_intensity(exti, unit_cell, self.wavelength,
                                                                  [indices[int(i)] for i in moved], raw)
                    corrected = corrected.copy()
                    corrected[moved] = m_label * raw
                    self.fc_sq = fo.array(data=flex.double(corrected), sigmas=None).set_observation_type_xray_intensity()
            if hklf5 is not None and not np.all(np.isfinite(corrected)):
                self.refuse_not_finite(corrected)
            m = extinction.multipliers(exti, self.xray_structure.unit_cell(), self.wavelength,
                                       indices, corrected)
            self.extinction_multipliers = m
            weighting = self.weighting_scheme
            if not weighting.b and not relabelled and getattr(self, "wght_terms", None) is None:
                return
            fo_sq = fo.data().as_numpy_array()
            sigmas = fo.sigmas().as_numpy_array()
            if scale is None:
                sigma_weights = 1.0 / sigmas ** 2
                scale = (np.sum(sigma_weights * fo_sq * corrected)
                         / np.sum(sigma_weights * corrected * corrected))
            w = extinction.weights(fo_sq, sigmas, corrected, m, scale, weighting.a, weighting.b,
                                   getattr(self, "wght_terms", None))
            self.reset()
            for yc, yo, wi in zip(corrected, fo_sq, w):
                self.add_residual(float(yc), float(yo), float(wi))
            self.finalise(True)
            self.weights = flex.double(w)
            self.objective_data_only = self.objective()
            self.chi_sq_data_only = self.chi_sq()

        def _terms_weights(self, scale):
            """The weights of WGHT c d e f (extinction.Terms) in place of smtbx's, which has a and b only, and the objective made
            from them; only without the kernel (native_rows.build makes them itself)."""
            fo_sq = self.observations.fo_sq.data().as_numpy_array()
            sigmas = self.observations.fo_sq.sigmas().as_numpy_array()
            corrected = self.fc_sq.data().as_numpy_array()
            if scale is None:
                sigma_weights = 1.0 / sigmas ** 2
                scale = (np.sum(sigma_weights * fo_sq * corrected)
                         / np.sum(sigma_weights * corrected * corrected))
            weighting = self.weighting_scheme
            w = extinction.weights(fo_sq, sigmas, corrected, 1.0, scale, weighting.a, weighting.b, self.wght_terms)
            self.reset()
            for yc, yo, wi in zip(corrected, fo_sq, w):
                self.add_residual(float(yc), float(yo), float(wi))
            self.finalise(True)
            self.weights = flex.double(w)
            self.objective_data_only = self.objective()
            self.chi_sq_data_only = self.chi_sq()

        def _swat_objective(self, scale):
            """The objective of SWAT: the calculated intensity is A^2 |F|^2 (swat.py), so the
            |F|^2 of smtbx's pass is replaced by it, and the weights, the scale factor and the
            objective are made again from it with the scale factor the parent weighed this
            build with (`scale`; None for the first build: the sigma-weighted one).  The
            multipliers and the |F|^2 of this build stay for the rows of the normal equations."""
            fo = self.observations.fo_sq
            raw = np.asarray(self.fc_sq.data().as_numpy_array(), dtype=float)
            # HKLF 5 data: A is that of the label of the measurement (the index of its observation line), and A^2
            # multiplies the mixed intensity (docs/findings/swat.md)
            hklf5 = getattr(self, "hklf5", None)
            s_sq = swat_module.s_squared(self.xray_structure.unit_cell(),
                                         fo.indices() if hklf5 is None else hklf5.labelled().indices(),
                                         self.swat.clamp)
            a, d_g, d_u = swat_module.multipliers(s_sq, self.swat.g, self.swat.u)
            if not np.all(np.isfinite(a)):
                raise ValueError("SWAT: g = %g, U = %g give a multiplier that is not a number; "
                                 "not verified" % self.swat.values)
            corrected = raw * a * a
            fo_sq = fo.data().as_numpy_array()
            sigmas = fo.sigmas().as_numpy_array()
            if scale is None:
                sigma_weights = 1.0 / sigmas ** 2
                scale = (np.sum(sigma_weights * fo_sq * corrected)
                         / np.sum(sigma_weights * corrected * corrected))
            weighting = self.weighting_scheme
            w = swat_module.weights(fo_sq, sigmas, corrected, scale, weighting.a, weighting.b,
                                    getattr(self, "wght_terms", None))
            self.reset()
            for yc, yo, wi in zip(corrected, fo_sq, w):
                self.add_residual(float(yc), float(yo), float(wi))
            self.finalise(True)
            self.fc_sq = fo.array(data=flex.double(corrected), sigmas=None) \
                .set_observation_type_xray_intensity()
            self.weights = flex.double(w)
            self.objective_data_only = self.objective()
            self.chi_sq_data_only = self.chi_sq()
            self.swat_state = (a, d_g, d_u, raw)

        def solve(self):
            """The step, from LAPACK's Cholesky factor; scitbx's where LAPACK is not used or the matrix is not
            positive definite (it raises the failure).  CGLS: the conjugate gradients' (cg.py)."""
            self._lapack_step = None            # (scitbx's step, if LAPACK's factor is not made: not an earlier one of LAPACK's)
            if self.cg_system is not None:
                self._lapack_step = flex.double(
                    self.cg_system.solve(self.cg_rhs.as_numpy_array(), math.sqrt(self.sum_w_yo_sq()) / self.goof()))
                return
            n = self.reparametrisation.n_independents
            solved = None
            matrix = self.card_matrix
            if matrix is not None:
                if not matrix.solved:       # (the matrix on the card: the sweep from it; asked once, and not after a matrix is gone)
                    matrix.solved = True
                    solved = gpu_matrix.solve(self, matrix, n)
                if solved is not None:
                    self._factor, self._lapack_step = solved
                    return
                matrix.bring_back(self)             # the host's matrix, and the CPU's route on it
                self.card_product = None            # (the card was asked)
            if self.card_product is not None and self.built_single and not self.for_final_su and \
                    getattr(self, 'linear_transform', None) is None:
                # `--gpu`: the card, which made the sum of the matrix, makes its inverse (and the host corrects the shift in double)
                solved = gpu_solve.on_card(self, self.card_product, n)
            if solved is not None:
                self._factor, self._lapack_step = solved
                return
            self._factor = lapack.factorise(self.normal_matrix_packed_u(), n)
            if self._factor is None:
                return super().solve()
            self._lapack_step = self._factor.solve(self.opposite_of_gradient())

        def step(self):
            return self._lapack_step if self._lapack_step is not None else super().step()

        def release_factor(self):
            """Give back LAPACK's factor (and the inverse made from it) of a cycle that is done: a covariance matrix asked for later
            makes it again from the normal matrix, which is still here (and the step with it: nothing reads the step of a cycle that is
            done)."""
            self._factor = None

        def covariance_matrix(self, jacobian_transpose=None, normalised_by_goof=True, last=False):
            if getattr(self, 'linear_transform', None) is not None:
                cov = self.linear_covariance(jacobian_transpose, ls=self)
                if normalised_by_goof:
                    cov *= self.data_Q / (self.observations.fo_sq.size() -
                                           self.reparametrisation.n_independents)
                return cov
            # smtbx's covariance_matrix(normalised_by_goof=False) with the inverse of the normal matrix made
            # by LAPACK from the factor of the solver (inverse.py), and kept for the same factor: the
            # covariance matrix and the su of the final structure invert one matrix once
            if self._factor is not None and self._factor.taken:
                self._factor = None             # (its inverse was handed over, to the cycle's covariance matrix: made again from the matrix)
            if self._factor is None and not self.step_equations().solved:
                self.solve()
            if self._factor is not None:
                # `last`: nothing else of this cycle asks the factor for its inverse (`_OnceInverted` keeps what it makes of it)
                cov = self._factor.inverse(take=True) if last else self._factor.inverse()
            else:
                cov = self._kept_inverse(self.step_equations().cholesky_factor_packed_u())
            cov /= self.sum_w_yo_sq()
            if jacobian_transpose is not None:
                cov = jacobian_transpose.self_transpose_times_symmetric_times_self(cov)
            if normalised_by_goof:
                cov *= self.covariance_scale()
            return cov

        def covariance_scale(self):
            """The factor that takes the inverse of the normal matrix to a covariance matrix (before the
            scale of the su, `Refinement.su_scale`).  With no active rows preserve the original
            engine's evaluation, including its handling of underdetermined test data."""
            parameters = self.reparametrisation.n_independents if self.base_order0 else self.n_parameters
            return (self.goof()**2 if not self.n_restraints else
                    self.data_Q / (self.observations.fo_sq.size() - parameters))

        def approximate_variances(self, scale):
            """An estimate of the diagonal of the covariance matrix of a CGLS cycle (times `scale`^2), from the blocks of its
            preconditioner: conjugate gradients give none."""
            return flex.double(self.cg_system.variance() / self.sum_w_yo_sq() * (self.covariance_scale() * scale**2))

    if defer_base:
        observations, reparametrisation, *rest = args
        ls = StableLeastSquares(observations, _NoOrder(reparametrisation), *rest, **kwargs)
        ls.reparametrisation = reparametrisation
        ls.base_pending = reparametrisation.n_independents
    else:
        ls = StableLeastSquares(*args, **kwargs)
    ls._kept_inverse = inverse.KeptInverse()
    ls.dw_correction = None
    ls.abin_f = None
    ls.abin = None
    ls.hklf5 = None
    ls.wavelength = None
    ls.extinction_multipliers = None
    ls.swat = None
    ls.swat_state = None
    ls.distance_restraints = ()
    ls.sadi_restraints = ()
    ls.chiv_restraints = ()
    ls.flat_restraints = ()
    ls.delu_restraints = ()
    ls.rigu_restraints = ()
    ls.similar_adp_restraints = ()
    ls.matrix_built = False
    ls.cg = None
    ls.cg_system = ls.cg_rhs = None
    ls.base_order0 = False
    ls.native = None
    ls.scale_cross = None
    ls.target_scalars = {}
    ls.sump_restraints = ()
    ls.variable_values = lambda: {}
    ls.variable_gradients = lambda: {}
    return ls


class Refinement:
    """`weighting_b` selects how WGHT b enters the weights:

    'smtbx'     w = 1/(s^2 + (aP)^2 + b k P): smtbx's mainstream_shelx_weighting
                as it is, i.e. b on the scale of Fc^2
    'fo-scale'  w = 1/(s^2 + (aP)^2 + b P): b on the scale of Fo^2
    (k: scale factor, Fo^2 ~ k Fc^2; P on the Fo^2 scale.)  Which one SHELXL
    uses is checked against deposited data: docs/findings/weighting.md
    """

    def __init__(self, model, fo_sq, damping=0.7, limse=15.0,
                 weighting_b="smtbx", riding_u="shelxl", may_parallelise=True,
                 extinction=None, twin_components=(), swat=None, hklf5=None, basf=None, abin=None, free=None,
                 twin_law_rows=None):
        self.model = model
        # R_free (rfree.FreeSet): `fo_sq` is the work set, and `free.free` the reflections left out of it
        self.free = free
        self._native = {}       # what native_rows keeps over the builds of this refinement
        self.single = single.Single(damping)    # whether the normal matrices of the cycles are single precision
        self.extinction = extinction
        self.swat = swat
        # HKLF 5 (hklf5.Hklf5Set, step T-1a): `fo_sq` is the set's measurements, whose indices may repeat, so
        # whatever uses it by position works and whatever wants the set of the indices does not (see the
        # findings); `basf` are the starting values of the fractions (None: 1/N of every domain, fixed)
        self.hklf5 = hklf5
        # ABIN (abin.PartialFactors): A + iB added to the structure factor of each reflection before the scale, as the
        # mask of the least squares (the Debye-Waller correction is added through it too); the Fourier and .fcf
        # calculations read it from the structure (fourier_data.structure_factors)
        self.abin = abin
        if abin is not None and (twin_components or hklf5 is not None) and native_rows.LIB is None:
            # the lines of a twin and of the groups of HKLF 5 data take A + iB of their own index in the C++ kernel only
            # (native_rows.build; the rows of normal_eqns have one A + iB for each measurement)
            raise NotImplementedError("ABIN with a TWIN or HKLF 5 data needs takanawa's C++ kernel (scripts/build_native.sh)")
        self.abin_f = abin.at(fo_sq.indices()) if abin is not None else None
        model.xray_structure._takanawa_abin = abin
        self.twin_fractions = tuple(hklf5.twin_fractions(basf)) if hklf5 is not None else ()
        self._hklf5_n_f = None          # su_scale's n_F of the HKLF 5 data
        self._twin_n_f = None           # su_scale's n_F of the data with a TWIN
        # seconds of the rows of name.lst's time profile that the cycles take (listing.py)
        self.timing = {"Structure factors and derivatives": 0.0, "Solve l.s. equations": 0.0}
        self.twin_components = tuple(twin_components)
        # the matrices of the components after the first as the TWIN instruction has them (twin.law_rows); None: those of the components
        self.twin_law_rows = None if twin_law_rows is None else [np.asarray(law) for law in twin_law_rows]
        if self.twin_law_rows and native_rows.LIB is None:
            from . import twin as twin_module
            reason = twin_module.needs_kernel(model.xray_structure.unit_cell(), model.xray_structure.space_group(), self.twin_law_rows)
            if reason:
                raise NotImplementedError("a general TWIN with %s needs takanawa's C++ kernel (scripts/build_native.sh)" % reason)
        self.k_res = None       # osf^2 of an L.S. 0 run that keeps the osf of the input (job.py)
        self._restrained = bool(model.distance_restraints or model.chiv_restraints or model.sump_restraints or model.delu_restraints or model.rigu_restraints or model.similar_adp_restraints or any(len(g.atoms) > 3 for g in model.flat_restraints)) or any(len(g.pairs) > 1 for g in model.sadi_restraints) or any(
            name.endswith('proxies') and proxies is not None and len(proxies)
            for name, proxies in (vars(model.restraints_manager).items()
                                  if model.restraints_manager is not None else ()))
        self.fo_sq = fo_sq
        # nextra, the third number of L.S. or CGLS: SHELXL adds it to p in GooF, Restrained GooF, the su and the WGHT
        # suggestion, and prints the parameters of the cycle lines and the REM line without it (docs/findings/lsx-nextra.md)
        self.n_extra = float(model.ins.nextra) if model.ins is not None else 0.0
        # DAMP damp as the input writes it (SHELXL's default 0.7 when the line is missing)
        self.damping = damping
        self.limse = limse
        self.weighting_b = weighting_b
        self.may_parallelise = may_parallelise
        xs = model.xray_structure
        if xs.scattering_type_registry().last_table() != "it1992":
            xs.scattering_type_registry(table="it1992")
        w = model.weighting
        self.a, self.b = w["a"], w["b"]
        # WGHT c d e f (extinction.Terms), None without them: one value for each reflection of the least squares (HKLF 5 data: at
        # the label of the measurement)
        labelled = fo_sq if hklf5 is None else hklf5.labelled()
        self.wght_terms = extinction_module.terms(w, model.xray_structure.unit_cell(), labelled.indices())
        if riding_u not in ("shelxl", "smtbx"):
            raise ValueError(riding_u)
        self.riding_u = []          # (hydrogen, atom, T): U(H) = T Ueq(atom)
        self.constraints = []
        for c in model.constraints:
            if riding_u == "shelxl" and isinstance(c, u_iso_proportional_to_pivot_u_eq):
                self.riding_u.append(
                    (c.u_iso_scatterer_idx, c.u_eq_scatterer_idx, c.multiplier))
                xs.scatterers()[c.u_iso_scatterer_idx].flags.set_grad_u_iso(False)
            else:
                self.constraints.append(c)
        targeted = {item.target.variable for item in (*model.distance_restraints, *model.chiv_restraints)
                    if item.target.variable is not None}
        summed = {number for item in model.sump_restraints for _, number in item.terms}
        # the number of the first parameter after the free variables (BASF, then EXTI), as SHELXL
        # numbers them: the overall scale factor is number 1 even when the .ins has no FVAR line
        self._first_extra_number = (max(len(model.ins.fvar), 1) + 1
                                    if model.ins is not None else 2)
        self._basf_number = (self._first_extra_number
                             if model.ins is not None and self.basf_fractions and self.basf_fractions[0].grad else None)
        if self._basf_number is not None:
            summed.difference_update(self._basf_number + i for i in range(len(self.basf_fractions)))
        if targeted & summed:
            # the su of such a free variable has no verified meaning (docs/findings/sump.md)
            raise ValueError('FVAR %d is both a SUMP term and a DFIX, DANG or CHIV target; not verified'
                             % min(targeted & summed))
        if model.ins is not None:
            flags = [sc.flags for sc in xs.scatterers()]
            for atom in model.ins.atoms:
                number = atom.sof.free_variable if atom.sof.kind in ("fv", "fv_minus_1") else None
                if number in summed and not flags[atom.index].grad_occupancy():
                    # whether the occupancy is refined depends on which atom a free variable
                    # takes as its reference: an unrefined one among its atoms is not verified
                    raise ValueError('SUMP names FVAR %d, but the occupancy of %s is not refined; '
                                     'not verified' % (number, atom.label))
            # one free variable as the occupancy of a refined atom and of an unrefined one (AFIX 1
            # or 2, say): shelxl and takanawa differ in its fit, and the su is not verified
            occupiers = {}
            for atom in model.ins.atoms:
                if atom.sof.kind in ("fv", "fv_minus_1"):
                    occupiers.setdefault(atom.sof.free_variable, []).append(
                        (atom.label, flags[atom.index].grad_occupancy()))
            for number, pairs in sorted(occupiers.items()):
                refined = [label for label, grad in pairs if grad]
                unrefined = [label for label, grad in pairs if not grad]
                if refined and unrefined:
                    raise ValueError('FVAR %d is the occupancy of %s, refined, and of %s, not refined; '
                                     'not verified' % (number, refined[0], unrefined[0]))
                if number in targeted and unrefined:
                    # its occupancy is not refined, so it has no FreeScalar of its own (it is a
                    # free-variable link) and no parameter: shelxl refines it, takanawa would
                    # count it unused (docs/findings/unused-fvar.md)
                    raise ValueError('FVAR %d is a DFIX, DANG or CHIV target and the occupancy of %s, '
                                     'not refined; not verified' % (number, unrefined[0]))
        u_variables = {code.free_variable for atom in model.ins.atoms for code in atom.u
                       if code.kind == 'fv'} if model.ins is not None else set()
        negative_u_variables = {code.free_variable for atom in model.ins.atoms for code in atom.u
                                if code.kind == 'fv_minus_1'} if model.ins is not None else set()
        if negative_u_variables & (u_variables | targeted | summed | set(model.free_variable_links)):
            raise ValueError('negative U free variable shared with another use is not verified')
        partly_fixed_u = bool(model.ins is not None and any(
            not a.is_isotropic and any(c.kind in ('fixed', 'zero') for c in a.u)
            and any(c.kind not in ('fixed', 'zero') for c in a.u) for a in model.ins.atoms))
        self._has_linear_u = bool(u_variables or negative_u_variables) or partly_fixed_u
        self._has_linear_site = bool(model.ins is not None and any(
            any(c.kind == 'free' for c in a.site)
            and any(c.kind in ('fixed', 'zero') for c in a.site) for a in model.ins.atoms))
        # the coordinate fields written as fixed (10 + p) of the atoms with some coordinates
        # refined, with the value the model holds at the start (a special position's symmetry
        # value if the written one is a little off it, see build): the least squares must not move them
        self._fixed_sites = []
        if self._has_linear_site:
            from .shelx import insfile as shelx_insfile
            start = model.xray_structure.scatterers()
            for a in model.ins.atoms:
                if (any(c.kind == 'free' for c in a.site)
                        and any(c.kind in ('fixed', 'zero') for c in a.site)):
                    for j, c in enumerate(a.site):
                        if c.kind not in ('fixed', 'zero'):
                            continue
                        # checked once, here: build accepts the written value, or the site symmetry's
                        # within the tolerance (build.py); a start further away is an error in takanawa
                        written = c.value(model.ins.fvar)
                        if abs(start[a.index].site[j] - written) > shelx_insfile.FIXED_COORDINATE_TOLERANCE:
                            raise ValueError('Atom %s coordinate %s starts at %.9g, not %.9g as its fixed '
                                             'field gives (more than %.1e away): an internal error, not verified'
                                             % (shelx_insfile.display_name(a), 'xyz'[j],
                                                start[a.index].site[j], written,
                                                shelx_insfile.FIXED_COORDINATE_TOLERANCE))
                        self._fixed_sites.append((a.index, j, start[a.index].site[j]))
        if (partly_fixed_u or self._has_linear_site) and (extinction is not None or swat is not None):
            # not compared with SHELXL (a U tied to a free variable, which is linear too, was)
            raise NotImplementedError("%s with linearly constrained or partly fixed U or coordinates is not verified yet"
                                      % ("EXTI" if extinction is not None else "SWAT"))
        if swat is not None and extinction is not None:
            raise NotImplementedError("SWAT with EXTI is not verified")
        if (self._has_linear_u or self._has_linear_site) and self.basf_fractions:
            # the BASF row of the .lst parameter table and its su come from the plain normal
            # matrix (cycle()), which the linear transform replaces; policy refuses the pair
            what = "TWIN" if self.twin_components else "HKLF 5 data"
            raise NotImplementedError("%s with linearly constrained or partly fixed U or "
                                      "coordinates is not verified yet" % what)
        # BLOC: the blocks of the cycles, the su that they keep, and what the last run of cycles is expected to be
        self.bloc = None if model.ins is None else model.ins.bloc
        if self.bloc is not None and (self._has_linear_u or self._has_linear_site):
            raise NotImplementedError("BLOC with linearly constrained or partly fixed U or coordinates is not verified yet")
        self._cycle_su = blocked.CycleSu() if self.bloc is not None else None
        self._planned_cycles = None
        self._block = None              # blocked.CycleBlock of the cycle that runs
        self._block_tables = None       # what the parameter table of a cycle of BLOC is made from
        for number in sorted((u_variables | negative_u_variables) & set(occupiers if model.ins is not None else ())):
            unrefined = [label for label, grad in occupiers[number] if not grad]
            if unrefined:
                raise ValueError('FVAR %d is used by U and the unrefined occupancy of %s; not verified'
                                 % (number, unrefined[0]))
        used = targeted | summed | u_variables
        self.target_scalars = {
            n: restraints.FreeScalar(n, model.free_variables[n-1]) for n in sorted(used)
            if n not in model.free_variable_links}
        self._restraint_scalars = targeted | summed
        self.constraints.extend(self.target_scalars.values())
        if swat is not None:
            self.constraints.append(swat)
        self.connectivity = model.connectivity_table()
        self._plain_connectivity = PlainConnectivity(self.connectivity)
        # The scale factor that the weights of the first build are made with: osf^2 of the input, as SHELXL starts from the
        # FVAR it reads.  An osf that is 1.0 in single precision (or none) is where SHELXL estimates one from the data; the
        # first build then finds a scale by itself (None: the least squares with weights 1/sigma^2, see `evaluate`).  It is the first
        # build of `evaluate` only: the builds go on until the scale factor stops changing, and the first matrix of the cycles is
        # made with that one (job.py calls `evaluate` first), not with osf^2.
        self.osf_start = self._osf_of_input()
        self.scale = None if self.osf_start is None else self.osf_start ** 2
        self.cycle_scale = None
        self._covariance_ls = None
        self.cycles = []
        # CGLS is solved by conjugate gradients without the normal matrix (cg.py); with linearly constrained parameters it is
        # solved with the matrix, as L.S. is
        from . import listing_values
        self._cg = (cg.Solver(damping, self._bonded_pairs)
                    if model.ins is not None and listing_values.conjugate_gradient(model.ins)
                    and not (self._has_linear_u or self._has_linear_site) else None)
        # (what the parameters are, the shift of the last cycle before damped_shift) of this
        # refinement, see _damp_oscillation()
        self._shift_history = None
        self._origin_was_applied = False
        self._names = None          # see _parameter_names()
        self._parameter_owner = None    # the owner of each independent parameter, set with the names
        self._lever_arm = {}            # independent parameter of a torsion or of a riding group's distance -> the factor to SHELXL's
        self._linear_tables = None  # see _linear_step()
        self._last_cycle = None     # (least-squares object, Jacobian, su scale) of the last cycle (full_covariance)
        self._start_of_cycle = None     # the parameters at the start of the last cycle, while its matrix is single precision
        self._last_cycle_double = None  # `_last_cycle` with the matrix made again in double (`_last_cycle_in_double`)
        self.covariance_of_last_cycle = False   # the esds of the listing are those of the last cycle (full_covariance)
        self._osf_listed = None     # the OSF of the last cycle, as the parameter table lists it (cycle_tables.py)
        self._defer_tables = False  # `run` with `--gpu`: the tables of a cycle are made while the card makes the next sum
        self._tables_job = None     # ... and `_cycle` leaves what makes them here
        self._iso_parameter = None  # {atom: its place among the independent parameters}
        self._labels = None         # see _display_labels()
        self.unverified_dist_atoms = frozenset()    # the first H of each AFIX n = 4 group (dist not verified)
        # (a model of the iotbx route, in the parity tests, has no parsed .ins)
        self.bad_ueq_dependence = (None if model.ins is None
                                   else find_bad_ueq_dependence(model.ins))
        # atom -> the U it is stored with (the u_star tuple of an anisotropic atom, the u_iso of
        # an isotropic one), where that is not the one calculated with (see _raise_input)
        self._held = {}
        self._kept_factors = fourier.KeptFactors()    # F0 at the observed indices of one structure (fourier_data.py)
        self._fourier_kept = None       # (key, FourierData) of the last _fourier_data_at_scale of a plain refinement
        self._bijvoet_pairs = None      # (the merged reflections, their number of Friedel pairs): _bijvoet_pairs_of
        self._u_floor = adp.U_FLOOR
        if model.ins is not None:
            from .shelx import restraints as shelx_restraints
            for instruction in shelx_restraints.read_instructions(model.ins):
                if instruction.keyword == "XNPD":
                    self._u_floor = instruction.parameters[0]
        # (HKLF 5 and a general twin: every line is calculated at its own index, so the floor is that of the highest resolution of all of
        # them, the components' too)
        d_min = fo_sq.d_min() if hklf5 is None else min(fo_sq.d_min(), hklf5.d_min())
        if self.twin_law_rows:
            # (a general twin: the lines of the components too, whose d is smaller where the matrix does not keep the metric of the lattice)
            from . import twin as twin_module
            d_min = min(d_min, twin_module.component_d_min(model.xray_structure.unit_cell(), fo_sq.space_group(), fo_sq, self.twin_law_rows))
        self._calc_floor = adp.calc_floor(d_min)
        self._raise_input()
        self._setup()

    def stored_ueq(self, atom):
        """The Ueq of an atom as it is stored (the one of the .res), not the one calculated
        with: a riding U follows that of shelxl's .res, whatever the calculation raised
        (spec §8.7 4)."""
        xs = self.model.xray_structure
        held = self._held.get(atom)
        if held is None:
            return xs.scatterers()[atom].u_iso_or_equiv(xs.unit_cell())
        if isinstance(held, tuple):
            return adptbx.u_star_as_u_iso(xs.unit_cell(), held)
        return held

    def _update_riding_u(self):
        """U(H) = T Ueq(atom) for every riding U, from the Ueq the atom is stored with.  That
        product is the U the hydrogen is stored with (the one of the listing); the one it is
        calculated with is that unless it is below the floor (`adp.calc_floor`), as for any
        other isotropic U (`_raise_input`).  The Ueq of an atom on a special position can
        be negative after a cycle (its negative principal value is kept, adp.py), and then so is
        the U of its hydrogens, as in shelxl: the listing has 'C6 -0.4500 ... NPD' for 1.5 times
        a Ueq of -0.3.  The U a hydrogen is held at is dropped as soon as the product is above the
        floor again."""
        scatterers = self.model.xray_structure.scatterers()
        for h, atom, factor in self.riding_u:
            u = factor * self.stored_ueq(atom)
            if u < self._calc_floor:
                self._held[h] = u
                u = self._calc_floor
            else:
                self._held.pop(h, None)
            scatterers[h].u_iso = u

    def _setup(self):
        """Fresh smtbx objects for the current model."""
        self._covariance_ls = None
        self._full_covariance = None
        self._update_riding_u()
        # Fourier also evaluates Fc outside this class, using the same structure.
        self.model.xray_structure._takanawa_dw_held = self._held
        # smtbx's model.least_squares() does not pass the temperature on, so
        # riding X-H distances would be the room-temperature ones.
        self.reparametrisation = torsion_axis.Reparametrisation(
            self.model.xray_structure, self.constraints, self._plain_connectivity, turning=self.model.turning,
            temperature=self.model.temperature, extinction=self.extinction,
            twin_fractions=self.basf_fractions)
        observations = (self.hklf5.as_xray_observations(self.twin_fractions) if self.twin_fractions
                        else self.fo_sq.as_xray_observations(twin_components=self.twin_components))
        if self.hklf5 is not None and observations.fo_sq.size() != len(self.hklf5.scale_index):
            raise ValueError("HKLF 5 data: the observations of the least squares (%d) are not the measurements of the "
                             "set (%d)" % (observations.fo_sq.size(), len(self.hklf5.scale_index)))
        self.ls = _stable_least_squares(
            observations, self.reparametrisation,
            **({"defer_base": True} if self._cg is not None or self._defer_base() else {}),
            restraints_manager=self.model.restraints_manager,
            weighting_scheme=least_squares.mainstream_shelx_weighting(self.a, self.b),
            initial_scale_factor=self.scale,
            may_parallelise=self.may_parallelise,
            origin_fixing_restraints_type=(origin.rows_for(self.reparametrisation.structure)
                                           if self.origin_rows_in_matrix else oop.null()))
        self.ls.wavelength = self.model.wavelength
        self.ls.native = self._native
        self.ls.single = self.single
        self.ls.cg = self._cg
        self.ls.wght_terms = self.wght_terms
        self.ls.cg_system = None            # (also of an object that is not the StableLeastSquares)
        if self.abin_f is not None:
            self.ls.abin_f = self.abin_f
            self.ls.abin = self.abin
            self.ls.f_mask = observations.fo_sq.array(data=flex.complex_double(self.abin_f))
            self.ls._dw_f_mask = self.ls.f_mask
        # HKLF 5: the set that the rows of the measurements take the lines of their components from
        # (normal_eqns.hklf5_rows); its measurements are the observations of the least squares
        self.ls.hklf5 = self.hklf5
        self.ls.twin_laws = self.twin_law_rows
        self.ls.swat = self.swat
        self.ls.swat_damping = self.damping / 1000      # (swat.scale_damping)
        self.ls.distance_restraints = self.model.distance_restraints
        self.ls.sadi_restraints = self.model.sadi_restraints
        self.ls.chiv_restraints = self.model.chiv_restraints
        self.ls.flat_restraints = self.model.flat_restraints
        self.ls.sump_restraints = self.model.sump_restraints
        self.ls.delu_restraints = self.model.delu_restraints
        self.ls.rigu_restraints = self.model.rigu_restraints
        self.ls.similar_adp_restraints = self.model.similar_adp_restraints
        self.ls.target_scalars = {n: s for n, s in self.target_scalars.items()
                                  if n in self._restraint_scalars and n not in {
                                      c.free_variable for a in self.model.ins.atoms for c in a.u
                                      if c.kind in ('fv', 'fv_minus_1')}} if self.model.ins is not None else self.target_scalars
        self.ls.variable_values = self.restraint_variables
        self.ls.variable_gradients = self.restraint_variable_gradients
        self._linear_transform = None
        self._linear_keep = None
        if self._has_linear_u or self._has_linear_site:
            self.reparametrisation.linearise()
            owner, jac = self._independent_jacobian()
            if self._has_linear_u:
                self._linear_transform, self._linear_keep = u_transform(
                    self.model.ins, self.model.xray_structure.unit_cell(), owner, jac,
                    self.free_variable_gradients())
            if self._has_linear_site:
                self._linear_transform, self._linear_keep = site_transform(
                    self.model.ins, owner, jac, self._linear_transform, self._linear_keep)
        self.ls.linear_transform = self._linear_transform
        if self._linear_transform is not None:
            self.ls.linear_covariance = self._linear_covariance
        if self._held:
            if self.twin_components:
                # an atom whose U is below the floor (in the input, or after the last cycle) takes the Debye-Waller correction (dwcut),
                # which the lines of a twin do not carry (the BLAS-3 rows of normal_eqns refuse it, and at L.S. 0 the statistics would
                # silently come from smtbx's own route, which makes other components than SHELXL does: a general twin with a matrix whose
                # numbers are not integers, a centred lattice, a matrix that does not keep the point group).  `_setup` runs at the input
                # and at the start of every cycle and of the final statistics
                labels = [self.model.xray_structure.scatterers()[i].label for i in sorted(self._held)]
                raise ValueError("TWIN with an atom whose U is below the floor of the Debye-Waller "
                                 "exponent (%s%s, %s) is not verified yet"
                                 % (labels[0], " and %d more" % (len(labels) - 1) if len(labels) > 1 else "",
                                    "in the input" if not self.cycles else "after cycle %d" % len(self.cycles)))
            if self.twin_fractions:
                # the correction is made at the index of the measurement; the components of an HKLF 5 group have
                # their own indices (the rows of step T-1a carry no such correction)
                labels = [self.model.xray_structure.scatterers()[i].label for i in sorted(self._held)]
                raise NotImplementedError("HKLF 5 with an atom whose U is below the floor of the Debye-Waller "
                                          "exponent (%s) is not verified yet" % labels[0])
            if self.abin_f is not None:
                # the correction (dwcut) and A + iB of ABIN would both be added to F; that sum was not compared with
                # shelxl (docs/findings/hklf5-abin-twst.md, T-3 fix, M2), so it is refused as the HKLF 5 form is.  `_setup` runs at the input and at the start of every cycle and of the final
                # statistics, so an atom that falls below the floor in a cycle stops the run there.
                labels = [self.model.xray_structure.scatterers()[i].label for i in sorted(self._held)]
                raise NotImplementedError("ABIN with an atom whose U is below the floor of the Debye-Waller "
                                          "exponent (%s) is not verified yet" % labels[0])
            self.ls.dw_correction = dwcut.Correction(self.model.xray_structure, self._held)
        if self.twin_law_rows and not native_rows.usable(self.ls):
            # a general twin that the kernel does not take (a weighting that is not SHELXL's, a mask, extinction of another program) falls to
            # smtbx's own route, which has the components of the measured index and the number of the centring translations for an index
            # that the lattice extinguishes: it is SHELXL's only where the matrices are integers that keep the metric and the point group,
            # in a lattice with no centring
            from . import twin as twin_module
            reason = twin_module.needs_kernel(self.model.xray_structure.unit_cell(), self.model.xray_structure.space_group(),
                                              self.twin_law_rows)
            if reason:
                raise NotImplementedError("a general TWIN with %s is calculated on takanawa's C++ kernel only, which this refinement "
                                          "does not use" % reason)

    def _bonded_pairs(self):
        """The pairs of atoms (i, j) of the bond table, for the clusters of the conjugate gradients."""
        table = self.connectivity.pair_asu_table.table()
        return [(i, j) for i in range(len(table)) for j in table[i]]

    def _defer_base(self):
        """Whether the C++ base of the least-squares object that `_setup` makes is made later, by the thread that waits for the card: in the
        cycles of a `--gpu` run whose rows the card makes (`run` says so with `_defer_tables`; the first cycle has no rows on the card yet)."""
        return bool(self._defer_tables and self.single.on and gpu.PLAN.on_card and self._native.get("gpu_rows") is not None
                    and not (self._has_linear_u or self._has_linear_site))

    def _osf_of_input(self):
        """The osf (the first FVAR) of the input, or None where it is not positive or is 1.0 in single precision: SHELXL
        estimates an osf there (docs/findings/ls0-and-sigma0.md, 2.4), which is not reproduced."""
        from .shelx import policy
        free = self.model.free_variables
        osf = free[0] if free else 1.0
        return float(osf) if osf > 0 and not policy.is_osf_one(osf) else None

    @property
    def basf_fractions(self):
        """The fractions that BASF names (xray.twin_component of an HKLF 4 twin, xray.twin_fraction of the batches
        of HKLF 5 data, whose value and grad_index are used alike); empty with neither."""
        return self.twin_components or self.twin_fractions

    @property
    def n_parameters(self):
        """Refined parameters including the scale factor and the parameters that nothing moves (as SHELXL counts; D64)."""
        n = (self.reparametrisation.n_independents if self._linear_transform is None
             else self._linear_transform.matrix.shape[1])
        return n + 1 + self.n_idle_parameters

    @property
    def n_idle_parameters(self):
        """The parameters that SHELXL counts and lists that have no independent parameter here, with a shift of 0: the free variables
        that carry no parameter, and the torsion angles of the AFIX 7 and 8 on a parent without a bond."""
        return self.n_unused_free_variables + len(self.model.idle_torsions)

    @property
    def n_parameters_counted(self):
        """The p of GooF, Restrained GooF, the su and the WGHT suggestion: n_parameters and nextra (L.S. n 0 nextra)."""
        return self.n_parameters + self.n_extra

    def extra_parameters_refusal(self):
        """The words of a refusal when nextra or R_free leave one reflection or less to GooF (n - p - nextra <= 1) or to the su
        (n_F - p - nextra <= 1), or None.  SHELXL runs on there with GooF 99.999 and Restrained GooF 100.000 and, in the su, a bound
        of its own that the calculation here does not follow (docs/findings/lsx-nextra.md); with no reflection left in the
        refinement (`L.S. 4 -1` with every measurement of a negative batch number) it writes `wR2 = 99.9999 before cycle 1 for
        0 data`, GooF 99.999 and ` ** REFINEMENT UNSTABLE - CANNOT INVERT L.S. MATRIX **` (docs/findings/rfree.md).  Without nextra
        and R_free nothing is refused here."""
        if not self.n_extra and self.free is None:
            return None
        n = self.fo_sq.size()
        n_f = self._n_f_of_su()
        p = self.n_parameters
        for what, count in (("n", n), ("n_F", n_f)):
            left = count - p - self.n_extra
            if left <= 1:
                counted = "" if what == "n" else " (n_F = %d, the reflections the su counts)" % n_f
                if not self.n_extra:
                    return ("takanawa does not support L.S./CGLS nrf < 0 (R_free) with %d reflections in the refinement%s and %d "
                            "parameters: %s - p = %d is not more than 1 (SHELXL prints GooF 99.999 there%s)"
                            % (n, counted, p, what, left,
                               ", and stops with REFINEMENT UNSTABLE - CANNOT INVERT L.S. MATRIX when no reflection is left"
                               if not n else ""))
                return ("takanawa does not support L.S./CGLS nextra = %s with %d reflections%s and %d parameters: %s - p - "
                        "nextra = %s is not more than 1 (shelxl prints GooF 99.999 there)"
                        % (("%g" % self.n_extra), n, counted, p, what, ("%g" % left)))
        return None

    @property
    def carried_free_variables(self):
        """The FVAR numbers that an independent parameter carries: a refined occupancy takes
        them, or a DFIX, DANG, CHIV or SUMP target names them (a target's FVAR that is also the
        occupancy of an unrefined atom is an error when the refinement is set up, so it is never
        left with no parameter)."""
        pm = self.model.xray_structure.parameter_map()
        carried = set(self.target_scalars)
        carried.update(n for n, link in self.model.free_variable_links.items()
                       if pm[link.scatterer].occupancy >= 0)
        return carried

    @property
    def n_unused_free_variables(self):
        """FVARs 2, 3, ... that no independent parameter carries (not carried_free_variables):
        `free_variable_gradients` gives them a zero derivative.  SHELXL counts each of them as a
        parameter anyway, with a shift of 0 and a su of 9.99999 (docs/findings/unused-fvar.md).
        The value of FVAR 1 is the scale factor, not a free variable."""
        carried = self.carried_free_variables
        return sum(1 for n in range(2, len(self.model.free_variables or ()) + 1)
                   if n not in carried)

    def _set_weighting(self):
        if self.weighting_b == "smtbx":
            return
        if self.weighting_b != "fo-scale":
            raise ValueError(self.weighting_b)
        if getattr(self.ls, "base_pending", None) is not None:
            self.ls.ensure_base()
        if not self.ls.finalised:
            # first build: let smtbx find a scale factor first
            self.ls.build_up(objective_only=True)
        k = self.ls.scale_factor()
        self.ls.weighting_scheme = least_squares.mainstream_shelx_weighting(
            self.a, self.b / k)

    def _statistics(self):
        fo_sq = self.ls.observations.fo_sq
        result = stats_module.compute(
            fo_sq.data(), fo_sq.sigmas(), self.ls.fc_sq.data(), self.ls.weights,
            n_parameters=self.n_parameters, scale=self.ls.scale_factor(), n_extra=self.n_extra)
        if self.extinction is not None:
            result.r1_gt, result.r1_all = self._extinction_r1(result.r1_scale)
        return result

    def _extinction_r1(self, scale):
        """R1 with Fo^2/m: from the last build, so that it is the state before the shifts of
        the cycle (the structure and EXTI have moved by now)."""
        fo = self.ls.observations.fo_sq
        m = self.ls.extinction_multipliers
        raw = np.asarray(self.ls.fc_sq.data().as_numpy_array(), dtype=float) / m
        y = np.asarray(fo.data().as_numpy_array(), dtype=float)
        sig = np.asarray(fo.sigmas().as_numpy_array(), dtype=float)
        f_obs = np.sqrt(np.maximum(y / m, 0))
        f_calc = np.sqrt(np.maximum(scale * raw, 0))        # |Fc| of a negative Fc^2 is 0 (a twin's BASF < 0)
        gt = (y - 2 * sig) > 1e-9 * np.abs(y)
        def r1(mask):
            return float(np.sum(np.abs(f_obs[mask] - f_calc[mask])) / np.sum(f_obs[mask]))
        return r1(gt), r1(np.ones(len(y), dtype=bool))

    def evaluate(self, max_builds=10, tolerance=1e-7):
        """Statistics of the current model, without changing it.

        The weights of a build use the scale factor of the previous build (on
        the very first build, osf^2 of the input, or, with no osf of the input
        that SHELXL would not estimate, one found with sigma weights), so the
        residuals are rebuilt until the scale factor no longer changes.  Only
        the objective is built: no normal matrix is needed for the statistics.
        """
        if self.swat is not None:
            # the calculation after the cycles limits the spacing (swat.py)
            self.swat.clamp = True
        self._setup()
        start = self.scale
        self._scale_fixed_point(max_builds, tolerance)
        stats = self._statistics()
        if stats.wr2 >= COLLAPSED_WR2:
            stats = self._scale_not_collapsed(stats, start, max_builds, tolerance)
        return stats

    def _scale_fixed_point(self, max_builds, tolerance):
        """The builds of `evaluate`: each makes its weights with the scale factor of the one before it (the first with `self.scale`,
        or, where that is None, with the one that the first pass finds), until the scale factor stops changing."""
        k = None
        for _ in range(max_builds):
            self._set_weighting()
            self.ls.build_up(objective_only=True)
            k_new = self.ls.scale_factor()
            if k is not None and abs(k_new - k) <= tolerance * abs(k):
                break
            k = k_new
        self.scale = self.ls.scale_factor()

    def _scale_not_collapsed(self, stats, start, max_builds, tolerance):
        """The builds of `evaluate` ended at a scale factor near 0 (wR2 near 1).  Where the calculated intensities at low angles are far
        above the observed ones, the weights 1/sigma^2 of the first pass (an input with no osf, or an osf that is 1.0: SHELXL estimates
        one) find a scale factor that is a thousandth of the right one, and the builds stay at the scale factor of 0, which is a fixed
        point of the weights and of the scale too.  They are made again from sum(Fo^2) / sum(Fc^2), and the end with the smaller wR2 is
        kept (docs/findings/ls0-and-sigma0.md, section 5).  `start` is the scale factor that the first builds started from: where the
        second ends are not better by COLLAPSE_GAIN, they are made again from it, so that nothing is different from the builds alone."""
        fo = np.asarray(self.ls.observations.fo_sq.data().as_numpy_array(), dtype=float)
        fc = np.asarray(self.ls.fc_sq.data().as_numpy_array(), dtype=float)
        ratio = float(np.sum(fo) / np.sum(fc)) if np.sum(fc) > 0 else 0.0
        if not (ratio > 0 and math.isfinite(ratio)):
            return stats
        self.scale = ratio
        self._setup()
        self._scale_fixed_point(max_builds, tolerance)
        again = self._statistics()
        if again.wr2 < stats.wr2 - COLLAPSE_GAIN:
            return again
        self.scale = start
        self._setup()
        self._scale_fixed_point(max_builds, tolerance)
        return self._statistics()

    def fcf_scale(self):
        """The scale K of the .fcf and of the Fo' of the Fourier calculations: the scale of the
        least squares, or, at L.S. 0 with an osf of the input that is kept (`k_res`: job.py sets it at L.S. 0
        when the osf is not 1.0, and after the cycles of a SWAT run), that of one least-squares pass at osf^2
        (fourier.one_pass_scale), as SHELXL's is.  The two are the same where the model fits the data; where it does
        not (a model that lacks an atom, an osf far from the scale of the least squares) the .fcf of SHELXL has the
        scale of the pass (docs/findings/hklf5-abin-twst.md, T-1b and its section of the fix)."""
        if self.k_res is not None:
            from . import fourier as fourier_map
            return fourier_map.one_pass_scale(self, self.k_res)
        return self.ls.scale_factor()

    def statistics_at_osf(self, k_res):
        """The statistics SHELXL prints at L.S. 0 when the osf of the input is not 1.0
        (docs/findings/ls0-and-sigma0.md), for k_res = that osf squared.

        The weights are taken at k_res.  K is the scale of one least-squares pass with
        those weights (it is also the scale of the .fcf, which is not changed here):
        Fc^2 in wR2 and GooF is on the scale K.  R1 uses k_res for Fc, and GooF is
        multiplied by k_res / K.  At convergence k_res = K and this is `evaluate()`.
        """
        fo = self.ls.observations.fo_sq
        fo2 = np.asarray(fo.data().as_numpy_array(), dtype=float)
        sig = np.asarray(fo.sigmas().as_numpy_array(), dtype=float)
        fc2 = np.asarray(self.ls.fc_sq.data().as_numpy_array(), dtype=float)
        w = extinction.weights(fo2, sig, fc2, extinction.b_multipliers(self), k_res, self.a, self.b, self.wght_terms)
        k = np.sum(w * fo2 * fc2) / np.sum(w * fc2 * fc2)
        n = fo2.size
        d2 = (fo2 - k * fc2) ** 2
        wr2 = math.sqrt(np.sum(w * d2) / np.sum(w * fo2 ** 2))
        goof = math.sqrt(np.sum(w * d2) / (n - self.n_parameters_counted)) * k_res / k
        gt = (fo2 - 2 * sig) > 1e-9 * np.abs(fo2)
        fo_amp = np.sqrt(np.maximum(fo2, 0))
        fc_amp = np.sqrt(np.maximum(k_res * fc2, 0))
        r1_all = np.sum(np.abs(fo_amp - fc_amp)) / np.sum(fo_amp)
        r1_gt = np.sum(np.abs(fo_amp[gt] - fc_amp[gt])) / np.sum(fo_amp[gt])
        if self.extinction is not None:
            r1_gt, r1_all = self._extinction_r1(k_res)
        wr2_gt = math.sqrt(np.sum((w * d2)[gt]) / np.sum((w * fo2 ** 2)[gt]))
        return stats_module.Statistics(
            r1_gt=float(r1_gt), n_gt=int(gt.sum()), r1_all=float(r1_all), n_all=n,
            wr2=float(wr2), wr2_gt=float(wr2_gt), goof=float(goof),
            n_parameters=self.n_parameters, scale=float(k), r1_scale=float(k_res), n_extra=self.n_extra)

    def free_statistics(self, scale):
        """R1(Free) and the sums of Nfree (rfree.FreeStatistics) of the free reflections for the current model at the scale
        `scale` (that of R1: Statistics.r1_scale), None when no reflection is left out.  Fc^2 is calculated as the .fcf's
        is (fcf.calculated_intensities): twin components, SWAT and the Debye-Waller correction are in it, and the extinction
        enters as in R1 (Fo^2/m against the uncorrected Fc^2)."""
        from . import fcf, rfree
        free = self.free
        if free is None:
            return None
        if not free.n_free:
            return rfree.statistics([], [], [], scale)
        _, intensity, multiplier, _, _ = fcf.calculated_intensities(self, free.free, abin=False)
        return rfree.statistics(free.free.data().as_numpy_array(), free.free.sigmas().as_numpy_array(), intensity, scale,
                                multiplier)

    def sigma_a(self):
        """SHELXL's Sigma-A of R_free: (reference, working), the values of rfree.sigma_a for the reflections of the refinement
        and the free ones as the .fcf has them (Fo^2 over the extinction multiplier, Fc^2 before the extinction correction, the
        free reflections without the A + iB of ABIN), None when no reflection is left out."""
        from . import fcf, rfree
        free = self.free
        if free is None or not free.n_free:
            return None
        fo_sq, fc_sq, d, flags = [], [], [], []
        for observations, is_free in ((self.ls.observations.fo_sq, False), (free.free, True)):
            _, intensity, multiplier, _, _ = fcf.calculated_intensities(self, observations, abin=not is_free)
            fo_sq.append(np.asarray(observations.data().as_numpy_array(), dtype=float) / multiplier)
            fc_sq.append(intensity)
            d.append(np.asarray(observations.d_spacings().data().as_numpy_array(), dtype=float))
            flags.append(np.full(observations.size(), is_free))
        return rfree.sigma_a(*(np.concatenate(part) for part in (fo_sq, fc_sq, d, flags)))

    DISPLAYED = ("native_rows", "sadi_rows", "chiv_rows", "sump_rows", "flat_rows", "delu_rows", "rigu_rows", "similar_adp_rows")

    def display_rows(self):
        return self._rows_of(self._display_holders())

    def _display_holders(self):
        """The objects of the cycle that hold the rows of the restraint tables (what `display_rows` makes the rows from, later if need be)."""
        return tuple(getattr(self.ls, name, None) for name in self.DISPLAYED)

    @staticmethod
    def _rows_of(holders):
        return tuple(row for holder in holders for row in getattr(holder, "display_rows", ()))

    def _tables_deferred(self):
        """Whether the tables of the cycle that is made are made while the card makes the next sum (`run`; not with linear constraints,
        nor after the run went on in double precision, where no card is waited for)."""
        return bool(self._defer_tables and self.single.on and self._linear_transform is None and gpu.PLAN.on_card
                    and getattr(self.ls, "cg_system", None) is None
                    and getattr(self.ls, "native", None) and self.ls.native.get("gpu_rows") is not None)

    def cycle(self):
        """One cycle.  When the normal matrix of a cycle was made in single precision and has no Cholesky factor, or has a
        column that kept too little of its diagonal (single.LostColumn), the cycle is made again in double, and so are the
        cycles after it (single.py); when double fails too, the run stops as it always did.  A cycle of CGLS whose conjugate
        gradients do not come to a solution is made again in the same way, with the full matrix."""
        made = self._cycle_or_again()
        if self._cg is not None and self._cg.reason is not None:
            made.cg_given_up, self._cg.reason = self._cg.reason, None
        return made

    def _cycle_or_again(self):
        # the state that the matrix of the last cycle can be made again from, in double, if the su have to come from it
        # (and what was made from the one of the cycle before is not the last cycle's any more)
        self._last_cycle_double = None
        self._start_of_cycle = self._parameters() if self.single.on else None
        try:
            try:
                return self._cycle()
            except gpu_matrix.CardLost as error:
                # the matrix of the cycle was on a card that failed, which is given up by now: the cycle is made again, once, by the
                # CPU (nothing of the model has moved: the failure is in the matrix or in its solution, before the shifts)
                gpu.LOG.debug("the cycle is made again: %s", error)
                return self._cycle()
        except (RuntimeError, np.linalg.LinAlgError, single.LostColumn) as error:
            if not (self.single.on and getattr(self.ls, "built_single", False)):
                raise
            why = "no solution by conjugate gradients: %s" % (error if isinstance(error, (cg.Breakdown, single.LostColumn))
                                                              else "no Cholesky factor")
            if isinstance(error, single.LostColumn):
                reason = "cycle %d, %s" % (len(self.cycles) + 1, error)
            elif isinstance(error, cg.Breakdown):
                reason = "conjugate gradients of cycle %d: %s" % (len(self.cycles) + 1, error)
            elif _cholesky_failure(error) or isinstance(error, np.linalg.LinAlgError):
                reason = "no Cholesky factor of the normal matrix of cycle %d" % (len(self.cycles) + 1)
            else:
                raise
        by_cg = self._cg is not None and self._cg.usable(self.ls)       # (before `single.give_up`, which ends it)
        self.single.give_up(reason)
        if by_cg:
            self._cg.give_up(why)
        elif self._cg is not None:
            self._cg.off, self._cg.blocks = True, None
        system = getattr(self.ls, "cg_system", None)
        if system is not None:
            system.release()        # (the rows go before the full matrix is made)
        self._start_of_cycle = None
        return self._cycle()

    def _parameters(self):
        """What a cycle changes and the next one's matrix is made from: the scatterers, the U held back, the scale factor, EXTI,
        BASF, SWAT and the free variables that only restraints use (`_put_back` returns to it)."""
        return {"scatterers": self.model.xray_structure.scatterers().deep_copy(), "held": dict(self._held),
                "scale": self.scale, "cycle_scale": self.cycle_scale,
                "extinction": None if self.extinction is None else self.extinction.value,
                "basf": [component.value for component in self.basf_fractions],
                "swat": None if self.swat is None else self.swat.values,
                "scalars": {n: scalar.value for n, scalar in self.target_scalars.items()}}

    def _put_back(self, state):
        """The parameters of `_parameters`.  What SWAT and the free variables hold of the reparametrisation (its parameters)
        is the caller's to bind again."""
        live = self.model.xray_structure.scatterers()
        for i, scatterer in enumerate(state["scatterers"]):
            live[i] = scatterer
        self._held.clear()
        self._held.update(state["held"])
        self.scale, self.cycle_scale = state["scale"], state["cycle_scale"]
        if self.extinction is not None:
            self.extinction.value = state["extinction"]
        for component, value in zip(self.basf_fractions, state["basf"]):
            component.value = value
        if self.swat is not None:
            self.swat.initial, self.swat.parameters, self.swat.override = state["swat"], [None, None], None
        for n, scalar in self.target_scalars.items():
            scalar.initial, scalar.parameter = state["scalars"][n], None

    def _last_cycle_in_double(self):
        """`_last_cycle` (least-squares object, Jacobian, su scale) with the normal matrix in double.  The su of the last
        cycle (where the matrix of the final structure has no factor) must not come from a single-precision matrix
        (single.py): when the cycle was single, its matrix is made again, in double, for the parameters at its start, and
        the parameters, the least-squares objects and the reparametrisation are put back as they were."""
        ls, jacobian, scale = self._last_cycle
        if not getattr(ls, "built_single", False) or self._start_of_cycle is None:
            return self._last_cycle
        if self._last_cycle_double is None:
            after = self._parameters()
            kept = {name: getattr(self, name) for name in ("ls", "reparametrisation", "_covariance_ls", "_full_covariance",
                                                           "_linear_transform", "_linear_keep")}
            bound = (None if self.swat is None else self.swat.parameters, self.swat is not None and self.swat.clamp,
                     {n: scalar.parameter for n, scalar in self.target_scalars.items()},
                     None if self.swat is None else self.swat.override)
            single.LOG.debug("the matrix of the last cycle is made again in double for its su")
            try:
                self._put_back(self._start_of_cycle)
                if self.swat is not None:
                    self.swat.clamp = False
                self._setup()
                self._set_weighting()
                self._build_covariance_of(self.ls)
                self._last_cycle_double = (self.ls, jacobian, scale)
            finally:
                self._put_back(after)
                for name, value in kept.items():
                    setattr(self, name, value)
                if self.swat is not None:
                    self.swat.parameters, self.swat.clamp, self.swat.override = bound[0], bound[1], bound[3]
                for n, scalar in self.target_scalars.items():
                    scalar.parameter = bound[2][n]
        return self._last_cycle_double

    def _cycle(self):
        t0 = time.perf_counter()
        if self.swat is not None:
            self.swat.clamp = False
            swat_g_at_start = self.swat.g
        before = self._atoms()
        u_before = [tuple(scatterer.u_star) for scatterer in self.model.xray_structure.scatterers()]
        self._u_iso_before = [scatterer.u_iso for scatterer in self.model.xray_structure.scatterers()]
        setup_started = time.perf_counter()
        self._setup()
        block = self._block = None if self.bloc is None else self._block_of_cycle(len(self.cycles) + 1)
        self.timing["Structure factors and derivatives"] += time.perf_counter() - setup_started
        sites_at_start = tuple(tuple(site) for site, _ in self._atoms())
        # (an atom whose U is below the floor stops a TWIN in `_setup`, which has run above)
        self._set_weighting()
        # the solver's shifts and the listing use one covariance matrix
        self._origin_was_applied = True
        # the cycle's own matrix and Jacobian, kept for the esds of the table of the atoms when the final
        # structure's matrix cannot be built (`full_covariance`)
        self._last_cycle = (self.ls, self.reparametrisation.jacobian_transpose_matching_grad_fc(),
                            self.su_scale())
        if self._names is None:
            # the names, and the lever arms of the torsions, on the structure the first cycle starts from
            self.reparametrisation.linearise()
            self._parameter_names()
        # (SHELXL damps the oscillation of the shifts only where BLOC is not used (the public manual, CGLS): with BLOC it takes
        # BLOC_SHIFT of the shifts of every cycle instead, without which a U or a free variable that two blocks share can oscillate
        # and diverge: docs/findings/bloc.md)
        ls = _OnceInverted(self.ls, self.su_scale() if self._restrained else 1,
                           before_step=_shrink_block_step if block is not None
                           else lambda step: self._damp_oscillation(step, ("independent",)))
        # the occupancies before the solver, and their Jacobian with the independent
        # parameters, which the solver's Jacobian is built for (see _occupancy_jacobian)
        occ_before = [scatterer.occupancy for scatterer in self.model.xray_structure.scatterers()]
        occ_atoms, occ_jacobian = self._occupancy_jacobian()
        # scitbx adds damping_value times the diagonal, so the diagonal becomes
        # (1 + damp/1000) times itself, as SHELXL does it (docs/findings/damp.md)
        reduced_summary = None
        solve_started = time.perf_counter()
        if self._linear_transform is None and not self.reparametrisation.n_independents:
            # OSF alone: nothing to solve for (the scale factor is found in the build), and scitbx's solver cannot do it
            ls.build_up()
            ls.solve()
            full_step = ls.step()
        elif self._linear_transform is None:
            if self.ls.cg is None:
                solver = (normal_eqns_solving.naive_iterations_with_damping_and_shift_limit
                          if self._last_cycle[1].n_cols else _ShiftLimitWithoutAtoms)
            else:
                solver = _ConjugateGradientIterations if self._last_cycle[1].n_cols else _ConjugateGradientWithoutAtoms
            iterations = solver(ls, n_max_iterations=1, damping_value=self.damping / 1000, max_shift_over_esd=self.limse)
            # (the journal of the iterations and the iterations refer to each other: a cycle that would keep `ls`, with its normal matrix
            # (175 MB for 6600 parameters), until the cyclic collector comes by)
            if hasattr(iterations, "non_linear_ls"):
                iterations.non_linear_ls = None
            full_step = ls.step()
        else:
            full_step, reduced_summary = self._linear_step()
        self.timing["Solve l.s. equations"] += time.perf_counter() - solve_started
        if block is not None:
            self._hold_unnamed(block, before)
        labels = self._display_labels()
        for label, scatterer in zip(labels, self.model.xray_structure.scatterers()):
            if scatterer.occupancy < 0:
                raise NegativeOccupancyError(
                    "Atom %s has occupancy %.9g after cycle %d; refinement stopped "
                    "because the behavior for negative occupancies during refinement "
                    "has not yet been verified"
                    % (label, scatterer.occupancy, len(self.cycles) + 1))
        # smtbx's apply_shifts() sets a negative independent occupancy to 0.0001 without
        # an error, so every occupancy's value before that replacement is predicted from
        # the shift
        for i, value in _predicted_negative_occupancies(occ_atoms, occ_before, occ_jacobian, full_step):
            raise NegativeOccupancyError(
                "Atom %s occupancy would have become %.9g after cycle %d before the solver's "
                "replacement of negative independent occupancies; refinement stopped because "
                "the behavior for negative occupancies during refinement has not yet been verified"
                % (labels[i], value, len(self.cycles) + 1))
        self.ls.covariance_damped = True
        if self.swat is not None:
            self.swat.after_cycle(len(self.cycles) + 1)
            self.swat.note_columns(getattr(self.ls, "regularized_columns", ()), swat_g_at_start)
            self.cycle_scale = self.ls.scale_factor()
            # the columns that the data did not see (U where g is 0) are listed with SHELXL's su of them; not in the first
            # cycle, which listed them as smtbx has them before the stops at the ends of the range were taken out
            dropped = getattr(self.ls, "regularized_columns", ()) if self.cycles else ()
            self.ls.swat_unseen = tuple(i for i in self.swat.grad_indices if i in dropped)
        stats = self._statistics()
        if self.osf_start is not None and not self.cycles:
            # SHELXL's statistics of the first cycle are those of its start, with the weights and Fc at the osf of the input
            # (the one pass of statistics_at_osf, as at L.S. 0: docs/findings/ls0-and-sigma0.md)
            stats = self.statistics_at_osf(self.osf_start ** 2)
        # the conjugate gradients of CGLS give no covariance matrix (the rows of EXTI, SWAT and BASF with su are L.S.'s only)
        system = self.ls.cg_system

        def su_and_ratio(index):
            """The su and the shift / su of the independent parameter `index` of the rows of EXTI and SWAT.  Where linear
            constraints (a U tied to a free variable, fixed coordinates) have made the matrix smaller, the parameter is one that
            they keep, and the numbers are those of the tables of the cycle."""
            if self._linear_transform is None:
                variance = ls.covariance_matrix().matrix_packed_u_diagonal()[index]
                su = math.sqrt(max(variance, 0)) * self.su_scale() / ls._scale
                return su, (full_step[index] / su if su else 0.0)
            covariance, step, keep = self._linear_tables[:3]
            reduced = keep.index(index)
            su = math.sqrt(max(covariance[reduced, reduced], 0))
            return su, (step[reduced] / su if su else 0.0)

        extinction_row = None
        if self.extinction is not None and system is None:
            su, ratio = su_and_ratio(self.extinction.grad_index)
            extinction_row = (self._first_extra_number + sum(c.grad for c in self.basf_fractions), self.extinction.value,
                              su, ratio)
        swat_rows = None
        if self.swat is not None and system is None:
            swat_rows = []
            for k, (index, value) in enumerate(zip(self.swat.grad_indices, self.swat.values)):
                su, ratio = su_and_ratio(index)
                unseen = index in self.ls.swat_unseen
                if unseen:
                    su, ratio = swat_module.NO_SU, 0.0
                # (numbered after the BASF, as SHELXL does)
                swat_rows.append((self._first_extra_number + sum(c.grad for c in self.basf_fractions) + k, value, su,
                                  ratio, k + 1))
            swat_rows = tuple(swat_rows)
        basf_rows = []
        if self._linear_transform is None and system is None:
            for offset, component in enumerate(self.basf_fractions):
                if not component.grad:
                    continue
                index = component.grad_index
                variance = ls.covariance_matrix().matrix_packed_u_diagonal()[index]
                su = math.sqrt(max(variance, 0)) * self.su_scale() / ls._scale
                basf_rows.append((self._first_extra_number + offset,
                                  component.value, su, full_step[index] / su if su else 0.0))
        basf_row = basf_rows[0] if basf_rows else None
        self._block_tables = None
        if block is not None:
            self._keep_cycle(block, ls, full_step)
        summary = self._shift_summary(ls) if reduced_summary is None else reduced_summary
        terms = summary.pop("terms", 0)
        defer = self._tables_deferred() and block is None
        holders = self._display_holders() if defer else ()
        cycle = Cycle(
            number=len(self.cycles) + 1,
            sites_at_start=sites_at_start,
            stats=stats,
            seconds=time.perf_counter() - t0,
            restrained_goof=self.listed_restrained_goof(stats),
            n_restraints=self.n_restraints,
            display_rows=() if defer else self.display_rows(),
            unverified_dist_atoms=self.unverified_dist_atoms,
            extinction_row=extinction_row,
            basf_row=basf_row,
            basf_rows=tuple(basf_rows),
            swat_rows=swat_rows,
            cg_iterations=None if system is None else system.iterations,
            cg_ratio=None if system is None else system.ratio,
            cg_memory=None if system is None else system.bytes,
            n_used=None if block is None else (len(block.free) + 1 + self.n_unused_free_variables
                                               + len(self._idle_torsions_of_cycle())),
            shift_sites=block is None or block.has_positions,
            shift_u=block is None or block.has_adps,
            **summary,
            **self._moves(before))
        self._limit_adps(u_before, full_step)
        self._verify_parameter_relations(cycle.number)
        # the tables list the values after the bounds of U (what the .res holds), made after `_limit_adps`
        self._tables_job = None
        if defer:
            # `--gpu`, the card made this cycle's sum and makes the next one's: the tables (and the listing of the cycle, `run`) are made while
            # the card works on that, from the state of the cycle as it is now
            try:
                state, solved, step = cycle_tables.State(self), cycle_tables.Solved(ls), np.array(full_step)
            except Exception as error:      # noqa: BLE001 - tables of the listing only, as in `_make_cycle_tables`
                cycle.tables_error = "%s: %s" % (type(error).__name__, error)
                cycle.display_rows = self._rows_of(holders)
            else:
                def work():
                    cycle.display_rows = self._rows_of(holders)
                    self._make_cycle_tables(cycle, solved, step, terms, state)
                self._tables_job = work
        else:
            # (the tables of the cycle before first, where this cycle did not wait for the card: the OSF of these is listed from theirs)
            gpu.run_idle()
            self._make_cycle_tables(cycle, ls, full_step, terms)
        self.scale = self.ls.scale_factor()
        self.cycles.append(cycle)
        self._block = None
        release = getattr(self.ls, "release_factor", None)      # (smtbx's own least-squares class has none)
        if release is not None:
            release()
        if system is not None:
            self._cg.last = system
            system.release()        # (the rows of the reflections: the next cycle makes its own)
        return cycle

    def bloc_warnings(self, n_cycles):
        """The warnings of the forms of BLOC that do not do what they say (shelx/bloc.py, departures), for a run of
        `n_cycles` cycles: one for each kind, naming its first atoms."""
        riding = [tuple(g.atoms) for g in self.model.afix_groups if g.kind in ("riding", "riding_h", "rotating")]
        found = {}
        for number in range(1, min(n_cycles, self.bloc.period) + 1):
            for kind, names in bloc_module.departures(self.model.ins, self.bloc.block(number), riding):
                found.setdefault(kind, {}).setdefault(names, None)
        differs = "SHELXL 2025/1 adds its derivatives to wrong parameters there, takanawa does not, so their values differ"
        messages = []
        for kind, cases in found.items():
            atom, other = next(iter(cases))
            more = "" if len(cases) == 1 else " (and %d more such cases)" % (len(cases) - 1)
            if kind == "riding":
                what = "BLOC refines %s, which rides on %s, in a cycle without %s%s: %s" % (atom, other, other, more,
                                                                                            differs)
            elif kind == "unnamed":
                what = ("BLOC refines %s without %s, which rides on it%s: %s is not moved with it, as in SHELXL, and may no "
                        "longer fit %s; name them in the same block" % (atom, other, more, other, atom))
            elif kind == "rigid":
                what = ("BLOC refines %s without %s of the same rigid group%s: %s is not moved with it, as in SHELXL, and the "
                        "group may lose its shape; name them in the same block" % (atom, other, more, other))
            elif kind == "eadp":
                what = ("BLOC refines the U of %s, tied by EADP to %s, in a cycle without the x y z of %s%s: %s"
                        % (atom, other, other, more, differs))
            else:
                what = ("BLOC refines the U of %s without that of %s, which EADP ties to it%s: their U is not determined "
                        "from all its atoms; name them in the same block" % (atom, other, more))
            messages.append("Warning: " + what)
        if self.n_origin_fixing and self.origin_rows_in_matrix and self._blocks_split_the_coordinates(n_cycles):
            messages.append("Warning: BLOC refines the coordinates of only some of the atoms in a cycle of a polar space group: "
                            "SHELXL 2025/1, which fixes the origin in each block, can hold the block's heavy atoms where they "
                            "are along the polar axis, takanawa does not, so the coordinates along it can differ")
        return messages

    def _blocks_split_the_coordinates(self, n_cycles):
        """Whether a block of the first `n_cycles` cycles names, with a positive number, some but not all of the atoms
        that have coordinates of their own to refine (riding hydrogen atoms, and the atoms of an EXYZ group after the
        first, move with others; those that AFIX 1 or 10 + p fix stay)."""
        riding = {i for g in self.model.afix_groups if g.kind in ("riding", "riding_h", "rotating") for i in g.atoms}
        tied = {i for group in self.model.ins.shared_sites for i in group[1:]}
        moving = set(range(len(self.model.ins.atoms))) - riding - tied - bloc_module.fixed_coordinates(self.model.ins)
        return any(0 < len(moving & self.bloc.block(number).positions) < len(moving)
                   for number in range(1, min(n_cycles, self.bloc.period) + 1))

    def _block_of_cycle(self, number):
        """The block of cycle `number` (blocked.CycleBlock), put on the least-squares object of the cycle, which is made
        in double where its su are the ones that are kept (the last cycles of the run); stops where SHELXL does."""
        ins = self.model.ins
        if self._names is None:
            self.reparametrisation.linearise()
            self._parameter_names()
        block = self.bloc.block(number)
        riding = [tuple(g.atoms) for g in self.model.afix_groups if g.kind in ("riding", "riding_h", "rotating")]
        rigid = [tuple(g.atoms) for g in self.model.afix_groups if g.kind == "rigid"]
        message = bloc_module.cycle_error(ins, block, rigid, riding)
        if message is not None:
            raise insfile_module.ShelxError(self.bloc.records[0][2], message)
        made = blocked.CycleBlock(ins, block, self.model.xray_structure, self._parameter_names(), self._parameter_owner,
                                  self.reparametrisation.n_independents)
        self.ls.block = made
        self.ls.cycle_in_double = self._planned_cycles is None or number > self._planned_cycles - self.bloc.period
        return made

    def _hold_unnamed(self, block, before):
        """An atom that the block of the cycle does not name stays where it was (`before`, as `_atoms` gives) if it is in a
        rigid group or in a riding group with m = 0, whose hydrogen atoms SHELXL does not place anew: the group's parameters and
        the atom it rides on move the named atoms only.  (With another m SHELXL places them from their neighbours each cycle, and
        they move whether named or not.)"""
        scatterers = self.model.xray_structure.scatterers()
        for group in self.model.afix_groups:
            if group.kind in ("rigid", "riding", "riding_h", "rotating"):
                for i in group.atoms:
                    if i not in block.block.positions:
                        scatterers[i].site = before[i][0]

    def _keep_cycle(self, block, ls, full_step):
        """Keep what a cycle of BLOC gives: the covariance of the parameters that it determined (for the su of the
        end of the run) and what its parameter table is made from.  CGLS gives no covariance."""
        if self.ls.cg_system is not None:
            return
        number = len(self.cycles) + 1
        names = self._parameter_names()
        keep = block.free
        # the parameters of the block that its atoms do not determine (a free variable that none of them carries, say):
        # SHELXL lists them with the su 9.99999, and their su stays that of the cycle that last determined them
        undetermined = np.isin(keep, np.asarray(tuple(getattr(self.ls, "regularized_columns", ())), dtype=np.int64))
        covariance = blocked.packed_block(ls.covariance_matrix(), self.reparametrisation.n_independents, keep)
        covariance *= (self.su_scale() / ls._scale) ** 2
        covariance[undetermined, :] = 0
        covariance[:, undetermined] = 0
        determined = ~undetermined
        self._cycle_su.add(number, block.key, [names[k] for k in keep[determined]],
                           covariance[np.ix_(determined, determined)],
                           self.model.xray_structure.sites_frac().deep_copy(),
                           [blocked.positional(names[k], self._parameter_owner[k]) for k in keep[determined]])
        self._full_covariance = None
        step = np.where(undetermined, 0.0, np.asarray(full_step)[keep])
        self._block_tables = (covariance, step, tuple(int(k) for k in keep), None,
                              ls.covariance_scale() * self.su_scale() ** 2)

    def _make_cycle_tables(self, cycle, ls, full_step, terms, state=None):
        """The parameter table and the correlations of the cycle just solved (cycle_tables.py), and OSF in the
        mean and the largest of the shifts/su that the listing shows: SHELXL's mean is over the rows of its table
        (OSF, the free variables with those that no parameter carries, BASF, EXTI, SWAT and the atoms'
        parameters) and its largest is the largest |shift/esd| of any of them, OSF too.  `terms` is the number of
        the shifts the mean was made of.  Display only: the shifts that were applied stay as they are."""
        try:
            if getattr(self.ls, "cg_system", None) is not None:
                cycle.parameters = cycle_tables.cgls_parameters(self, ls, np.asarray(full_step))
                return
            if state is not None:
                state._osf_listed = self._osf_listed        # (the tables of the cycle before are made: `run`)
                try:
                    parameters, correlation = cycle_tables.cycle_tables(state, ls, np.asarray(full_step))
                finally:
                    self._osf_listed = state._osf_listed
            elif self._block_tables is not None:
                parameters, correlation = cycle_tables.cycle_tables(self, ls, None, linear=self._block_tables)
            elif self._linear_transform is None:
                parameters, correlation = cycle_tables.cycle_tables(self, ls, np.asarray(full_step))
            else:
                parameters, correlation = cycle_tables.cycle_tables(self, self.ls, None,
                                                                    linear=self._linear_tables)
        except Exception as error:      # noqa: BLE001 - tables of the listing only
            cycle.tables_error = "%s: %s" % (type(error).__name__, error)
            return
        cycle.parameters, cycle.correlation = parameters, correlation
        osf = next((p for p in parameters if p.label == "OSF"), None)
        if osf is None:
            return
        # (no mean and no largest shift where OSF is the only parameter: they are OSF's)
        cycle.mean_shift_over_su = ((cycle.mean_shift_over_su or 0) * terms + abs(osf.shift)) / (terms + 1)
        if cycle.max_shift_over_su is None or abs(osf.shift) > cycle.max_shift_over_su:
            cycle.max_shift_over_su = abs(osf.shift)
            cycle.max_shift_signed = osf.shift
            cycle.max_shift_parameter = ("OSF", "")

    def _damp_oscillation(self, step, what):
        """Replace the shift `step` of this cycle (after the limse scaling; a flex array of the
        independent parameters, or the numpy array of the reduced ones of a linear constraint) by
        the shift to apply, `damped_shift` of it and the shift of the last cycle, and remember
        `step` as that last shift.  `what` names the parameters (their number is part of it): a
        cycle whose parameters are not those of the last one starts again, as a first cycle."""
        is_flex = not isinstance(step, np.ndarray)
        shift = np.array(step.as_numpy_array() if is_flex else step, dtype=float)
        what = (what, shift.size)
        previous = (self._shift_history[1]
                    if self._shift_history is not None and self._shift_history[0] == what else None)
        self._shift_history = (what, shift)
        if previous is None:
            return
        applied = damped_shift(shift, previous)
        if is_flex:
            nonzero = shift != 0
            step *= flex.double(np.where(nonzero, applied / np.where(nonzero, shift, 1.0), 1.0))
        else:
            step[:] = applied

    def _verify_parameter_relations(self, number):
        """After a cycle (its bounds applied): the atoms of an EADP group have one U and those of
        an EXYZ group one site, every U written as a free-variable code or a fixed value
        holds that value, and so does every coordinate written as a fixed value on an atom whose
        other coordinates are refined.  The relations are built into the parameters, so a failure means
        that a step (a bound, a lift of a principal value, the transform) broke one: stop with
        the atom, the cycle and the field instead of going on with parameters that are no
        longer SHELXL's."""
        ins = self.model.ins
        if ins is None:
            return
        xs = self.model.xray_structure
        uc = xs.unit_cell()
        atoms = ins.atoms
        labels = self._display_labels()
        scatterers = xs.scatterers()

        def stored(i):
            held = self._held.get(i)
            if held is not None:
                return held
            s = scatterers[i]
            return tuple(s.u_star) if s.flags.use_u_aniso() else s.u_iso

        def close(a, b):
            return math.isclose(a, b, rel_tol=1e-8, abs_tol=1e-9)

        for group in ins.shared_u:
            first = stored(group[0])
            for i in group[1:]:
                other = stored(i)
                a = first if isinstance(first, tuple) else (first,)
                b = other if isinstance(other, tuple) else (other,)
                if not all(close(x, y) for x, y in zip(a, b)):
                    raise ValueError('EADP group: %s and %s have different U after cycle %d '
                                     '(%s, %s); not verified' % (labels[group[0]], labels[i],
                                                                 number, a, b))
        for group in ins.shared_sites:
            first = tuple(scatterers[group[0]].site)
            for i in group[1:]:
                other = tuple(scatterers[i].site)
                if not all(close(x, y) for x, y in zip(first, other)):
                    raise ValueError('EXYZ group: %s and %s have different coordinates after '
                                     'cycle %d (%s, %s); not verified'
                                     % (labels[group[0]], labels[i], number, first, other))
        for i, j, expected in self._fixed_sites:
            actual = scatterers[i].site[j]
            if not close(actual, expected):
                raise ValueError('Atom %s cycle %d coordinate %s is %.9g, not %.9g as its fixed '
                                 'field gives; not verified'
                                 % (labels[i], number, 'xyz'[j], actual, expected))
        coded = [a for a in atoms if any(c.kind in ('fv', 'fv_minus_1', 'fixed', 'zero')
                                         for c in a.u)]
        if not coded:
            return
        variables = self.free_variables()
        for atom in coded:
            u = stored(atom.index)
            if atom.is_isotropic:
                actual = (u,)
            else:
                cif = adptbx.u_star_as_u_cif(uc, u)
                actual = tuple(cif[k] for k in adp.SHELXL_ORDER)
            for j, code in enumerate(atom.u):
                if code.kind == 'fv':
                    expected = code.p * variables[code.free_variable]
                elif code.kind in ('fv_minus_1', 'fixed', 'zero'):
                    # a U written with a negative free variable is a fixed value (the free
                    # variable does not move; docs/findings/linear-constraints.md)
                    expected = code.value(ins.fvar)
                else:
                    continue
                if not close(actual[j], expected):
                    raise ValueError('Atom %s cycle %d U%s is %.9g, not %.9g as its %s code '
                                     'gives; not verified' % (
                                         labels[atom.index], number,
                                         ('' if atom.is_isotropic else
                                          ('11', '22', '33', '23', '13', '12')[j]),
                                         actual[j], expected, code.kind))

    def _linear_normal(self, damped, ls=None):
        ls = self.ls if ls is None else ls
        packed = ls.normal_matrix_packed_u()
        normal = np.asarray(packed.matrix_packed_u_as_symmetric().as_numpy_array())
        rhs = np.asarray(ls.opposite_of_gradient().as_numpy_array())
        built_single = getattr(ls, "built_single", False)
        if built_single:
            # the diagonal after the constraints against what the float noise of the columns that they add up is
            # (single.require_identified)
            roots = np.sqrt(np.maximum(np.diag(normal), 0))
            noise = (np.abs(self._linear_transform.matrix).T @ roots) ** 2
        normal, rhs = self._linear_transform.normal_equations(normal, rhs)
        diagonal = np.diag(normal)
        if built_single:
            single.require_identified(diagonal, noise, "after the linear constraints")
        if diagonal.size and np.max(diagonal) > 0:
            floor = np.max(diagonal) * np.finfo(float).eps * diagonal.size
            for i in np.flatnonzero(diagonal < floor):
                normal[i, :] = normal[:, i] = 0
                normal[i, i] = floor
                rhs[i] = 0
        if damped:
            normal[np.diag_indices_from(normal)] *= 1 + self.damping / 1000
        return normal, rhs

    def _linear_covariance(self, jacobian_transpose=None, ls=None):
        # (`ls`: the object asked, which with SWAT is the one of the matrix of the final su, not self.ls)
        ls = self.ls if ls is None else ls
        normal, _ = self._linear_normal(ls.covariance_damped, ls)
        with blas.threads(1):       # the same bits with any -t
            covariance = self._linear_transform.covariance(np.linalg.inv(normal))
        covariance /= ls.sum_w_yo_sq()
        if jacobian_transpose is not None:
            jac = native_rows.dense_matrix(jacobian_transpose)
            covariance = jac.T @ covariance @ jac
        dense = flex.double(covariance.ravel())
        dense.reshape(flex.grid(*covariance.shape))
        return dense.matrix_symmetric_as_packed_u()

    def _linear_step(self):
        self.ls.build_up()
        normal, rhs = self._linear_normal(True)
        with blas.threads(1):
            covariance = np.linalg.inv(normal)
            step = covariance @ rhs
        variance = np.diag(covariance) / self.ls.sum_w_yo_sq()
        variance *= self.ls.data_Q / (self.fo_sq.size() - self.reparametrisation.n_independents)
        scale = self.su_scale() if self._restrained else 1.0
        ratio = step / (np.sqrt(variance) * scale)
        tables_covariance = covariance / self.ls.sum_w_yo_sq() * (self.ls.data_Q / (
            self.fo_sq.size() - self.reparametrisation.n_independents)) * self.su_scale() ** 2
        tables_scale = self.ls.data_Q / (self.fo_sq.size() - self.reparametrisation.n_independents) * self.su_scale() ** 2
        maximum = float(np.max(np.abs(ratio))) if ratio.size else 0
        if maximum > self.limse:
            step *= self.limse / maximum
        self._damp_oscillation(step, ("linear", self._linear_keep))
        # what the listing's parameter table needs, in the reduced parameters (cycle_tables.py): the covariance
        # matrix as the su are taken from it, the step that was applied (after the limse scaling and the damping of
        # the oscillation: the one of the summary below), the independent parameters kept
        self._linear_tables = (tables_covariance, step.copy(), self._linear_keep, self._linear_transform.matrix,
                               tables_scale)
        original = self._linear_transform.shifts(step)
        self.reparametrisation.apply_shifts(flex.double(original))
        self.reparametrisation.linearise()
        self.reparametrisation.store()
        actual_ratio = step / (np.sqrt(variance) * self.su_scale())
        names = self._parameter_names()
        index = int(np.argmax(np.abs(actual_ratio))) if actual_ratio.size else 0
        summary = {'terms': len(actual_ratio) + self.n_idle_parameters,
                   'mean_shift_over_su': float(np.sum(np.abs(actual_ratio)) /
                    (len(actual_ratio) + self.n_idle_parameters)),
                   'max_shift_over_su': float(abs(actual_ratio[index])),
                   'max_shift_signed': float(actual_ratio[index]) * cycle_tables.display_sign(
                       names[self._linear_keep[index]][0]),
                   'max_shift_parameter': names[self._linear_keep[index]]}
        return flex.double(original), summary

    def _raise_input(self):
        """An atom of the input whose U is below the floor (`adp.calc_floor`: the principal value
        at which the Debye-Waller exponent reaches 1 for the highest-resolution reflection),
        a negative isotropic U too, gets a safe U raised to the floor as an
        overflow guard. dwcut replaces its contribution with the exponent clipped
        at 1 for each reflection and symmetry operation (spec D-54).  The input is kept for the .res
        (`stored_structure`) and for a riding U (`stored_ueq`) until a cycle shifts it.  It is
        done before the first structure factors: smtbx stops at an exponent of 50, which a
        negative isotropic U of -0.45 reaches at d = 0.4 A."""
        xs = self.model.xray_structure
        uc = xs.unit_cell()
        riding = {h for h, _, _ in self.riding_u}      # their U comes from `_update_riding_u`
        for i, scatterer in enumerate(xs.scatterers()):
            if i in riding:
                continue
            if scatterer.flags.use_u_aniso():
                up = adp.raised(uc, scatterer.u_star, self._calc_floor)
                if up is not None:
                    self._held[i] = tuple(scatterer.u_star)
                    scatterer.u_star = up
            elif scatterer.u_iso < self._calc_floor:
                self._held[i] = scatterer.u_iso
                scatterer.u_iso = self._calc_floor

    def _limit_adps(self, u_before, step):
        """Keep the U of the refined atoms in the bounds shelxl keeps after every cycle,
        and so out of the non-positive definite values that make smtbx's structure
        factors overflow (adp.py, spec §8.7).  After the move is measured: shelxl's
        'Max. dU' is that of the shifts before the bounds.  `u_before`: the u_star of every
        atom when the cycle started; `step`: the shifts applied.

        smtbx itself puts an isotropic U that went below 0.0001 back to 0.0001, and one that
        went above 1.0 back to 1.0, when it applies the shifts; shelxl lets it go down to
        -0.001 (and calls it NPD) and up to 2.0, so such a U is taken again from the shift that
        was applied."""
        xs = self.model.xray_structure
        uc = xs.unit_cell()
        sites = xs.site_symmetry_table()
        self._parameter_names()         # fills _iso_parameter
        iso = self._iso_parameter
        scatterers = xs.scatterers()
        # an atom of an EADP group has the parameters of the first atom, so its bounds are those of that
        # atom's site (docs/findings/eadp-special.md)
        leader = {i: group[0] for group in getattr(self.model.ins, 'shared_u', ()) for i in group[1:]}
        for i, scatterer in enumerate(scatterers):
            flags = scatterer.flags
            if flags.use_u_aniso():
                if not flags.grad_u_aniso():
                    continue
            elif flags.use_u_iso() and flags.grad_u_iso():
                if i in iso and len(step):
                    u = scatterer.u_iso
                    expected = self._u_iso_before[i] + step[iso[i]]
                    if (u <= SMTBX_U_ISO_FLOOR * (1 + 1e-9) and expected < u
                            or u >= SMTBX_U_ISO_CAP * (1 - 1e-9) and expected > u):
                        scatterer.u_iso = expected
            else:
                continue
            held_before = self._held.get(i)
            if flags.use_u_aniso():
                current = tuple(scatterer.u_star)
                physical_before = (tuple(h + c - b for h, c, b in zip(held_before, current, u_before[i]))
                                   if held_before is not None else current)
                original_cif = adptbx.u_star_as_u_cif(uc, physical_before)
            else:
                physical_before = (held_before + scatterer.u_iso - self._u_iso_before[i]
                                   if held_before is not None else scatterer.u_iso)
            stored = adp.limit(scatterer, uc, sites.get(leader.get(i, i)),
                               before=u_before[i] if flags.use_u_aniso() else self._u_iso_before[i],
                               held=self._held.pop(i, None), calc=self._calc_floor,
                               floor=self._u_floor)
            atom = self.model.ins.atoms[i] if self.model.ins is not None else None
            if atom is not None and any(code.kind in ('fv', 'fv_minus_1', 'fixed', 'zero')
                                        for code in atom.u) and (not atom.is_isotropic or
                                        atom.u[0].kind in ('fv', 'fv_minus_1')):
                after = stored if stored is not None else (tuple(scatterer.u_star)
                                                           if flags.use_u_aniso() else scatterer.u_iso)
                if flags.use_u_aniso():
                    after_cif = list(adptbx.u_star_as_u_cif(uc, after))
                    for j, k in enumerate(adp.SHELXL_ORDER):
                        code = atom.u[j]
                        if code.kind in ('fv', 'fv_minus_1') and not math.isclose(
                                original_cif[k], after_cif[k], rel_tol=1e-10, abs_tol=1e-12):
                            raise ValueError('Atom %s cycle %d U%s: ADP limit changes a free-variable field; not verified'
                                             % (atom.label, len(self.cycles) + 1,
                                                ('11', '22', '33', '23', '13', '12')[j]))
                        if code.kind in ('fixed', 'zero'):
                            after_cif[k] = original_cif[k]
                    after = adptbx.u_cif_as_u_star(uc, tuple(after_cif))
                    safe = adp.raised(uc, after, self._calc_floor)
                    scatterer.u_star = after if safe is None else safe
                    stored = None if safe is None else tuple(after)
                elif atom.u[0].kind in ('fv', 'fv_minus_1') and not math.isclose(
                        physical_before, after, rel_tol=1e-10, abs_tol=1e-12):
                    raise ValueError('Atom %s cycle %d U: ADP limit changes a free-variable field; not verified'
                                     % (atom.label, len(self.cycles) + 1))
            if stored is not None:
                self._held[i] = stored

    def stored_structure(self):
        """The structure to write out: the one refined, except that an atom whose principal
        value shelxl does not raise in its output has its stored U (adp.py)."""
        xs = self.model.xray_structure
        if not self._held:
            return xs
        stored = xs.deep_copy_scatterers()
        for i, u in self._held.items():
            if isinstance(u, tuple):
                stored.scatterers()[i].u_star = u
            else:
                stored.scatterers()[i].u_iso = u
        return stored

    def principal_displacements(self):
        """The rows of the table of principal mean square displacements of the
        listing, from the current model: (label, values, may_be_split)."""
        return adp.principal_table(self.stored_structure(), self._display_labels())

    def _atoms(self):
        """Position and Ueq of every atom, to measure what a cycle moves."""
        xs = self.model.xray_structure
        uc = xs.unit_cell()
        return [(tuple(s.site), s.u_iso_or_equiv(uc)) for s in xs.scatterers()]

    def _display_labels(self):
        """The atom names as shelxl lists them: an atom of a PART carries the
        letter of its part (O2B^b for PART 2)."""
        if self._labels is None:
            self._labels = display_labels(self.model.ins)
        return self._labels

    def idle_torsion_rows(self):
        """(atom, its name as listed) of the torsion angles that nothing moves (`ShelxModel.idle_torsions`), of the cycle
        that runs."""
        return [(i, self._display_labels()[i]) for i in self._idle_torsions_of_cycle()]

    def _idle_torsions_of_cycle(self):
        """`model.idle_torsions`; with BLOC, those whose hydrogen atom the block names with a positive number (SHELXL lists and
        counts them in those cycles only)."""
        if self._block is None:
            return self.model.idle_torsions
        return [i for i in self.model.idle_torsions if i in self._block.block.positions]

    def _moves(self, before):
        """Largest move of an atom (Angstrom) and largest change of its Ueq
        since `before` (listing: 'Max. shift', 'Max. dU').  A riding H has no
        U of its own to list, so it is left out of 'Max. dU'."""
        xs = self.model.xray_structure
        uc = xs.unit_cell()
        scatterers = xs.scatterers()
        labels = self._display_labels()
        riding = {h for h, _, _ in self.riding_u}
        move, move_atom = 0.0, labels[0]
        du, du_atom = 0.0, labels[0]
        for i, (s, (site0, ueq0)) in enumerate(zip(scatterers, before)):
            d = uc.orthogonalize(tuple(a - b for a, b in zip(s.site, site0)))
            length = math.sqrt(sum(c * c for c in d))
            if length > move:
                move, move_atom = length, labels[i]
            if i in riding:
                continue
            change = s.u_iso_or_equiv(uc) - ueq0
            if abs(change) > abs(du):
                du, du_atom = change, labels[i]
        if not self._last_cycle[1].n_cols:
            du = None           # (nothing of an atom is refined: SHELXL writes no 'Max. dU')
        return {"max_displacement": move, "max_displacement_atom": move_atom,
                "max_du": du, "max_du_atom": du_atom}

    def _shift_summary(self, ls):
        """Mean and largest |shift/su| over the least-squares parameters of the
        cycle just solved, with the su as shelxl prints them (su_scale).  OSF is
        not among them: smtbx solves the scale apart; `_make_cycle_tables` adds it for the listing."""
        x = ls.step()
        free = None
        if self._block is not None:
            free = self._block.free
            x = x.select(flex.size_t(free.tolist()))
        idle = self.n_unused_free_variables + len(self._idle_torsions_of_cycle())
        if x.size() == 0:
            return {"terms": idle, "mean_shift_over_su": None, "max_shift_over_su": None,
                    "max_shift_signed": None, "max_shift_parameter": ("", "")}
        esd = (ls.approximate_variances() if self.ls.cg_system is not None      # (no listing line of CGLS has it)
               else ls.covariance_matrix().matrix_packed_u_diagonal())
        if free is not None:
            esd = esd.select(flex.size_t(free.tolist()))
        ratio = x / (flex.sqrt(esd) * self.su_scale() / ls._scale)
        absolute = flex.abs(ratio)
        i = flex.max_index(absolute)
        # SHELXL's mean also divides by the unused free variables and the other parameters that nothing moves, whose shift is 0
        # (docs/findings/unused-fvar.md)
        return {"terms": absolute.size() + idle,
                "mean_shift_over_su": flex.sum(absolute) / (absolute.size() + idle),
                "max_shift_over_su": absolute[i],
                "max_shift_signed": ratio[i] * cycle_tables.display_sign(
                    self._parameter_names()[i if free is None else free[i]][0]),
                "max_shift_parameter": self._parameter_names()[i if free is None else free[i]]}

    def _independent_jacobian(self):
        """(owner, dense): the full parameter set and the independent parameters' Jacobian.

        owner maps a full parameter index (a column of dense) to (atom index, its
        kind: 'x', 'uiso', 'occ', ...), from smtbx's parameter map; dense[k] is the
        Jacobian row of independent parameter k, so the shift of k moves full
        parameter j by dense[k, j] times the shift.
        """
        owner = self._independent_owner()
        jt = self.reparametrisation.jacobian_transpose_matching_grad_fc()
        return owner, native_rows.dense_matrix(jt)

    def _independent_owner(self):
        """{the index of a full parameter: (atom index, its kind: 'x', 'uiso', 'occ', ...)}, from smtbx's parameter map."""
        pm = self.model.xray_structure.parameter_map()
        owner = {}
        for i in range(len(self._display_labels())):
            e = pm[i]
            if e.site >= 0:
                owner.update({e.site + k: (i, c) for k, c in enumerate(("x", "y", "z"))})
            if e.u_iso >= 0:
                owner[e.u_iso] = (i, "uiso")
            if e.u_aniso >= 0:
                owner.update({e.u_aniso + k: (i, c) for k, c in enumerate(
                    ("u11", "u22", "u33", "u12", "u13", "u23"))})
            if e.occupancy >= 0:
                owner[e.occupancy] = (i, "occ")
        return owner

    def _occupancy_jacobian(self):
        """(atoms, jacobian): each scatterer whose occupancy the solver refines (the base
        or the complement of a free variable, or any other occupancy with a parameter),
        and the Jacobian of those occupancies.  jacobian[k, c] is how much the shift of
        independent parameter k moves the occupancy of atoms[c].
        """
        # the columns of the occupancies only, each from the sparse Jacobian (as `free_variable_gradients`
        # takes them), not from the dense matrix of all its columns, which is 2441 x 3057 for 435 atoms
        pm = self.model.xray_structure.parameter_map()
        owner = {}
        for i in range(len(self._display_labels())):
            if pm[i].occupancy >= 0:
                owner[pm[i].occupancy] = i
        columns = sorted(owner.items())
        atoms = [i for _, i in columns]
        jt = self.reparametrisation.jacobian_transpose_matching_grad_fc()
        jacobian = np.zeros((jt.n_rows, len(columns)))
        for k, (column, _) in enumerate(columns):
            # (the product of the sparse matrix with a unit vector, which is the column: the non-zero entries, not a pass over all
            # of the matrix for each of thousands of columns)
            for row, value in native_rows.entries(jt.col(column)):
                jacobian[row, k] = value
        return atoms, jacobian

    def _parameter_names(self):
        """(label, atom) of each least-squares parameter, as shelxl lists them.

        An independent parameter is named after the parameter of the full set
        that dominates its direction (the Jacobian row).  The torsion of a
        riding group is 'tors' with the group's first H; the occupancy of a
        free variable is 'FVAR n'.
        """
        if self._names is not None:
            return self._names
        owner = self._independent_owner()
        dense = _JacobianRows(self.reparametrisation.jacobian_transpose_matching_grad_fc())
        labels = self._display_labels()
        torsion_of = {}
        first_atom = {}         # an atom of a rotating group -> the first atom of the group
        for c in self.constraints:
            # a rotating tetrahedral group (AFIX 137, 147, 8 with n = 7 or 8):
            # its torsion is the parameter that shelxl calls 'tors'
            sites = getattr(c, "constrained_site_indices", None)
            if sites is not None and getattr(c, "rotating", False) \
                    and "tetrahedral" in type(c).__name__:
                for i in sites:
                    torsion_of[i] = labels[list(sites)[0]]
                    first_atom[i] = list(sites)[0]
        # the independent parameters that turn or size a group (AFIX 6, 9 and AFIX 7, 8 with m = 0): SHELXL's rotX,
        # rotY, rotZ, size and tors, named with the first atom of the group
        group_parameters = {}
        for c in self.constraints:
            listed = listed_parameters(c)
            if listed:
                first = c.pivot if isinstance(c, rigid_rotatable_expandable_group_listed) else c.indices[0]
                for name, parameter in listed.items():
                    if parameter.index >= 0:
                        group_parameters[parameter.index] = (name, first)
        # the parameter that refines the X-H distance of a riding group (AFIX n = 4, 8) is SHELXL's `dist`, named with
        # the group's first H: the independent parameter that only moves the group's H atoms and moves the first of
        # them along its bond (the torsion moves it across the bond)
        distance_parameters = {}
        unverified_dist = set()
        afix_n = {frozenset(g.atoms): g.n for g in getattr(self.model, "afix_groups", ())}   # the n of AFIX mn by group
        site_atoms = {}
        for j, (i, kind) in owner.items():
            if kind in ("x", "y", "z"):
                site_atoms.setdefault(i, {})["xyz".index(kind)] = j
        unit_cell = self.model.xray_structure.unit_cell()
        scatterers = self.model.xray_structure.scatterers()
        for c in self.constraints:
            sites = getattr(c, "constrained_site_indices", None)
            if sites is None or not getattr(c, "stretching", False):
                continue
            sites = list(sites)
            columns = [j for i in sites for j in site_atoms.get(i, {}).values()]
            first = sites[0]
            if len(site_atoms.get(first, {})) != 3 or not columns:
                continue
            dense_rows = dense.dense()          # (the one use of the whole matrix: a riding group whose distance is refined)
            support = np.abs(dense_rows).sum(axis=1)
            inside = np.abs(dense_rows[:, columns]).sum(axis=1)
            bond = np.array(unit_cell.orthogonalize(tuple(a - b for a, b in zip(scatterers[first].site,
                                                                                  scatterers[c.pivot].site))))
            for k in np.flatnonzero((support > 0) & np.isclose(inside, support)):
                move = np.array(unit_cell.orthogonalize(tuple(float(dense_rows[k, site_atoms[first][a]])
                                                              for a in range(3))))
                length = np.linalg.norm(move) * np.linalg.norm(bond)
                if length > 0 and abs(move @ bond) / length > 0.7:
                    distance_parameters[int(k)] = (first, float(np.linalg.norm(bond)))
                    if afix_n.get(frozenset(sites)) == 4:
                        unverified_dist.add(labels[first])
        self.unverified_dist_atoms = frozenset(unverified_dist)
        # SHELXL lists the torsion of a rotating group as the length of the path of the group's first atom (Angstrom):
        # the angle (what smtbx's parameter is, in radians) times the distance of that atom from the axis
        self._lever_arm = {}        # the factor from smtbx's torsion and riding distance to the parameter SHELXL lists
        site_columns = {}
        for j, (i, kind) in owner.items():
            if kind in ("x", "y", "z"):
                site_columns.setdefault(i, {})["xyz".index(kind)] = j

        def lever_arm(k, atom):
            columns = site_columns.get(atom, {})
            if len(columns) != 3:
                return 1.0
            move = unit_cell.orthogonalize(tuple(float(dense.value(k, columns[a])) for a in range(3)))
            return math.sqrt(sum(m * m for m in move)) or 1.0
        free_of = {link.scatterer: n for n, link in self.model.free_variable_links.items()}
        for c in self.constraints:
            indices = getattr(c, "scatterer_indices", None)
            if indices is not None:
                linked = [free_of[i] for i in indices if i in free_of]
                for i in indices:
                    if linked:
                        free_of.setdefault(i, linked[0])
        names = []
        owners = []         # (atom index, kind of its parameter), or None, of each independent parameter
        self._iso_parameter = {}
        scalar_names = {s.parameter.index: n for n, s in self.target_scalars.items()}
        for k in range(dense.n):
            twin_number = next((i for i, c in enumerate(self.basf_fractions, 1)
                                if c.grad and c.grad_index == k), None)
            if twin_number is not None:
                names.append(("BASF", str(twin_number)))
                owners.append(None)
                continue
            if self.extinction is not None and self.extinction.grad and k == self.extinction.grad_index:
                names.append(("EXTI", ""))
                owners.append(None)
                continue
            if self.swat is not None and k in self.swat.grad_indices:
                names.append(("SWAT", str(self.swat.grad_indices.index(k) + 1)))
                owners.append(None)
                continue
            if k in scalar_names:
                names.append(("FVAR", str(scalar_names[k])))
                owners.append(None)
                continue
            if k in distance_parameters:
                i, length = distance_parameters[k]
                names.append(("dist", labels[i]))
                owners.append((i, "dist"))
                self._lever_arm[k] = 1.0 / length       # SHELXL's `dist` is the change of the distance relative to it
                continue
            if k in group_parameters:
                name, i = group_parameters[k]
                names.append((name, labels[i]))
                owners.append((i, name))
                if name == "tors":
                    self._lever_arm[k] = lever_arm(k, i)
                continue
            j = dense.largest(k)
            i, param = owner[j]
            owners.append((i, param))
            columns, values = dense.row(k)
            if param == "uiso" and all(owner[int(c)][1] == "uiso" for c in columns) \
                    and np.allclose(values, 1.0):
                # an isotropic U that only this parameter sets, or the shared U of an EADP
                # group: every atom of it moves by this parameter's shift (see _limit_adps)
                for c in columns:
                    self._iso_parameter[owner[int(c)][0]] = k
            if i in torsion_of:
                name = ("tors", torsion_of[i])
                self._lever_arm[k] = lever_arm(k, first_atom[i])
                owners[-1] = (first_atom[i], "tors")        # the table puts it ahead of the group's first atom
            elif param in ("x", "y", "z"):
                name = (param, labels[i])
            elif param == "occ" and i in free_of:
                name = ("FVAR", str(free_of[i]))
            elif param == "occ":
                name = ("occ", labels[i])
            elif param == "uiso":
                name = ("U", labels[i])
            else:
                name = ("U" + param[1:], labels[i])
            names.append(name)
        self._names = names
        self._parameter_owner = owners
        return names

    def listed_restrained_goof(self, stats):
        """One statistics state shared by the listing, terminal and .res REM."""
        return self.restrained_goof(stats)

    def most_disagreeable(self, n=50, with_free_flag=False):
        """The n reflections with the largest Error/esd, as shelxl's table
        gives them: (hkl, Fo^2, Fc^2, Error/esd, Fc/Fc(max), d), with Fo^2
        on the Fc scale (divided by the scale factor) and Fc^2 unscaled.
        Error/esd = sqrt(w D^2 / <w D^2>), D = Fo^2 - Fc^2 on the Fc scale,
        the mean over all reflections.  With EXTI the table is on the scale of the
        uncorrected Fc: Fo^2 is divided by K m as well, Fc^2 and Fc(max) are those
        before the extinction correction (docs/findings/exti.md).

        With R_free (`self.free`) the free reflections are in the table too: their weights are those of the weight
        formula at the scale K, the mean of the weighted squared residuals is that of the refinement's reflections
        alone, and Fc(max) is the largest over both (docs/findings/rfree.md).  `with_free_flag` adds to each row
        whether the reflection is a free one (the rows are (hkl, Fo^2, Fc^2, Error/esd, Fc/Fc(max), d, free))."""
        ls = self.ls
        fo = ls.observations.fo_sq
        k = ls.scale_factor()
        fo_sq = fo.data()
        fc_sq = ls.fc_sq.data()
        w = ls.weights
        diff = fo_sq - k * fc_sq
        wd2 = w * diff * diff
        mean = flex.sum(wd2) / wd2.size()
        err = np.sqrt(np.asarray(wd2.as_numpy_array()) / mean)
        fc_sq_np = np.asarray(fc_sq.as_numpy_array())
        fo_scaled = np.asarray(fo_sq.as_numpy_array()) / k
        if self.extinction is not None:
            m = extinction.multipliers(self.extinction, self.model.xray_structure.unit_cell(),
                                       self.model.wavelength, self.extinction_indices(), fc_sq_np)
            fc_sq_np = fc_sq_np / m
            fo_scaled = fo_scaled / m
        # a negative Fc^2 (a twin with BASF < 0) is written as |Fc^2|, Fc/Fc(max) from |Fc^2|, and
        # starred, as SHELXL does (job.py; docs/findings/differential-stage34-fixes.md)
        d = np.asarray(fo.d_spacings().data().as_numpy_array())
        indices = fo.indices()
        if getattr(self, "twin_law_rows", None) is not None:
            # a general twin: the index of the .fcf, which is that of a component for a measurement whose first component is absent
            # (the table is written under it: fcf.written_indices)
            from . import fcf
            group = self.model.xray_structure.space_group()
            own = np.array(list(fo.indices()), dtype=np.int64).reshape(-1, 3)
            reps = [tuple(int(v) for v in h) for h in reflections.representatives(own, group, not fo.anomalous_flag())]
            indices = fcf.written_indices(self, reps)[0]
        if getattr(self, "hklf5", None) is not None:
            # a measurement is shown under its label (hklf5.Hklf5Set.labels), whose d is that of the label
            labels = self.hklf5.labels
            indices = [tuple(int(v) for v in h) for h in labels]
            cell = fo.unit_cell()
            d = np.array([cell.d(h) for h in indices])
        is_free = np.zeros(len(err), dtype=bool)
        free = getattr(self, "free", None)
        if free is not None and free.n_free and getattr(self, "hklf5", None) is None:
            from . import fcf
            reps, intensity, m_free, _, _ = fcf.calculated_intensities(self, free.free, abin=False)
            reps = fcf.written_indices(self, reps)[0]
            fo_free = np.asarray(free.free.data().as_numpy_array(), dtype=float)
            sigma_free = np.asarray(free.free.sigmas().as_numpy_array(), dtype=float)
            corrected = m_free * intensity
            extra = extinction_module.terms(self.model.weighting, self.model.xray_structure.unit_cell(), free.free.indices())
            w_free = extinction.weights(fo_free, sigma_free, corrected, m_free, k, self.a, self.b, extra)
            err_free = np.sqrt(w_free * (fo_free - k * corrected) ** 2 / mean)
            err = np.concatenate([err, err_free])
            fo_scaled = np.concatenate([fo_scaled, fo_free / (k * m_free)])
            fc_sq_np = np.concatenate([fc_sq_np, intensity])
            d = np.concatenate([d, np.asarray(free.free.d_spacings().data().as_numpy_array())])
            indices = [tuple(h) for h in indices] + [tuple(r) for r in reps]
            is_free = np.concatenate([is_free, np.ones(len(err_free), dtype=bool)])
        fc = np.sqrt(np.abs(fc_sq_np))
        fc_max = math.sqrt(max(float(fc_sq_np.max()), 0.0))
        rows = []
        for i in np.argsort(-err, kind="stable")[:n]:
            i = int(i)
            row = (tuple(indices[i]), float(fo_scaled[i]), float(fc_sq_np[i]),
                   float(err[i]), float(fc[i] / fc_max), float(d[i]))
            rows.append(row + (bool(is_free[i]),) if with_free_flag else row)
        return rows

    def extinction_indices(self):
        """The indices that the extinction multiplier of each measurement is made from: those of the observations, or, with HKLF
        5 data, the labels (the index of the last line of a group that is not systematically absent, which is the observation
        line's own unless the observation is absent)."""
        return self.hklf5.labelled().indices() if self.hklf5 is not None else self.ls.observations.fo_sq.indices()

    def variance_arrays(self):
        """The arrays of the analysis of variance (variance.py), on the scale of the table of the most
        disagreeable reflections: Fo^2 divided by the scale (and by m with EXTI), the uncorrected Fc^2,
        the weighted squared residual of the least squares (on the scale of Fo^2), the amplitudes |Fo| and
        |Fc| of R1 (as stats.compute has them) and d."""
        ls = self.ls
        fo = ls.observations.fo_sq
        k = ls.scale_factor()
        fo_sq = np.asarray(fo.data().as_numpy_array(), dtype=float)
        fc_sq = np.asarray(ls.fc_sq.data().as_numpy_array(), dtype=float)
        w = np.asarray(ls.weights.as_numpy_array(), dtype=float)
        wd2 = w * (fo_sq - k * fc_sq) ** 2
        # (a negative Fo^2 is |Fo| = sqrt(|Fo^2|) in the R1 of the groups of the analysis; the R1 of the refinement has 0 for it)
        fo_amp = np.sqrt(np.abs(fo_sq))
        fc_amp = np.sqrt(np.maximum(k * fc_sq, 0.0))
        fo_scaled = fo_sq / k
        fc_shown = fc_sq
        if self.extinction is not None:
            m = extinction.multipliers(self.extinction, self.model.xray_structure.unit_cell(),
                                       self.model.wavelength, self.extinction_indices(), fc_sq)
            fc_shown = fc_sq / m
            fo_scaled = fo_scaled / m
        # (a measurement of HKLF 5 data is in the group of the resolution of its label, as SHELXL has it)
        d = np.asarray((fo if self.hklf5 is None else self.hklf5.labelled()).d_spacings().data().as_numpy_array(), dtype=float)
        return dict(fo_scaled=fo_scaled, fc_sq=fc_shown, wd2=wd2, fo_amp=fo_amp, fc_amp=fc_amp, d=d)

    def fourier_data(self):
        """The data of the Fourier calculation for the current model
        (fourier_data.py): Fo' with the anomalous part taken out, per Friedel
        class.  With SWAT, Fc is A |F0| in the .fcf and in the difference map alike
        (docs/findings/swat.md)."""
        return self._fourier_data_at_scale(self.fcf_scale())

    def fourier_observations(self):
        """The observations that the Fourier data are made of: the merged reflections, or, with HKLF 5 data, the
        measurements under their labels (the index of a measurement may repeat)."""
        return self.hklf5.labelled() if self.hklf5 is not None else self.ls.observations.fo_sq

    def written_rows(self):
        """(written, own, moved) of the Fourier observations of a general twin: the index each is written under (fcf.written_indices), the
        index of the measurement (`own`, as in the merged data), and where the two differ (`moved`: the measurement's first component is a
        systematic absence and the index is that of a component that is present); None without a general twin."""
        if self.twin_law_rows is None:
            return None
        from . import fcf
        fo = self.fourier_observations()
        group = self.model.xray_structure.space_group()
        own = np.array(list(fo.indices()), dtype=np.int64).reshape(-1, 3)
        reps = reflections.representatives(own, group, not fo.anomalous_flag())
        written = np.array(fcf.written_indices(self, [tuple(h) for h in reps])[0], dtype=np.int64).reshape(-1, 3)
        return written, own, np.any(written != reps, axis=1)

    def fourier_indices(self):
        """The indices that the Fourier data are classed and calculated at, for the observations of `fourier_observations`: their own,
        and, in a general twin, for a measurement whose own index is a systematic absence, the index that the matrix of the first
        component that is present makes of it (fcf.written_indices; the .fcf writes it under that index and shelxl takes it into the class
        of that index)."""
        rows = self.written_rows()
        if rows is None:
            return self.fourier_observations().indices()
        return flex.miller_index([tuple(int(v) for v in h) for h in rows[0]])

    def fourier_rank(self):
        """The place of each Fourier observation of a general twin in the order of the .fcf (the largest (l, k, h) of the class of its own
        index first); None without a general twin."""
        rows = self.written_rows()
        if rows is None:
            return None
        fo = self.fourier_observations()
        reps = reflections.representatives(rows[1], self.model.xray_structure.space_group(), not fo.anomalous_flag())
        rank = np.empty(len(reps), dtype=np.int64)
        rank[np.lexsort((reps[:, 0], reps[:, 1], reps[:, 2]))] = np.arange(len(reps))
        return rank

    def line_f0(self, indices, own, lines=False):
        """F0 (f'' set to zero) of the lines of a general twin at `indices` (n x 3) whose measurements have the indices `own`: the form
        factors and the isotropic Debye-Waller factor at the measurement's own index, the anisotropic one and the phase at the line's (the
        lines of the least squares, fourier_data.component_factors), with the A + iB of ABIN of the line (`lines`: at the line's own index,
        as the lines of a component have it; else as a measurement at that index has it)."""
        xs = self.model.xray_structure
        cs = xs.crystal_symmetry()
        zero = fourier.component_factors(indices, own, cs, xs, held=self._held, abin=False,
                                         absent=np.zeros(len(indices), dtype=bool), zero_fdp=True)
        partial = getattr(xs, "_takanawa_abin", None)
        if partial is not None:
            added = np.asarray(partial.at(indices, lines=lines), dtype=complex)
            zero = zero + (np.real(added) if partial.centric else added)
        return zero

    def fourier_f0(self, fo, indices):
        """|F0| of the Fourier observations `fo` at `indices` (fourier_indices): at the index of each, and, for a measurement of a general
        twin that is written under the index of a component, F0 of that component's line (line_f0); with SWAT, |A F0| with A of the
        measurement's own index, which is what SHELXL has where the matrix does not keep the metric (docs/findings/swat.md)."""
        xs = self.model.xray_structure
        f0 = fourier.f0_amplitudes(fo, xs, held=self._held, swat=self.swat, kept=self._kept_factors, indices=indices)
        rows = self.written_rows()
        if rows is None or not rows[2].any():
            return f0
        written, own, moved = rows
        f0 = np.array(f0, dtype=float)
        line = np.abs(self.line_f0(written[moved], own[moved], lines=True))
        if self.swat is not None:
            line = line * np.abs(self._swat_multipliers_after_cycles(own[moved]))
        f0[moved] = line
        return f0

    def _swat_multipliers_after_cycles(self, indices):
        """A of SWAT (signed) at `indices` as the calculation after the cycles has it (the spacing limited, swat.py)."""
        s_sq = swat_module.s_squared(self.model.xray_structure.unit_cell(), indices, True)
        return swat_module.multipliers(s_sq, *self.swat.values)[0]

    def class_multipliers(self, data, indices):
        """A of SWAT (signed) of the classes of the Fourier data `data` at `indices` (as class_f0 takes them): that of the class's index,
        except where the class's last member is a measurement of a general twin that is written under the index of a component, which
        gives A of its own index (SHELXL's Fc of LIST 6 and of the difference map, docs/findings/swat.md)."""
        indices = np.array([tuple(h) for h in indices], dtype=np.int64).reshape(-1, 3)
        rows = self.written_rows()
        if rows is not None and data.last is not None:
            _, own, moved = rows
            pick = moved[data.last]
            indices[pick] = own[data.last[pick]]
        return self._swat_multipliers_after_cycles(indices)

    def class_f0(self, data, indices):
        """F0 (complex, f'' set to zero) of the classes of the Fourier data `data` at `indices` (n x 3, the class's index or the one
        written): that of the structure at the index, except where the class's last member is a measurement of a general twin that is
        written under the index of a component, which gives its line's F0 there (line_f0; the .fcf has its Fc and phase)."""
        xs = self.model.xray_structure
        indices = np.asarray(indices, dtype=np.int64).reshape(-1, 3)
        zero = np.array(fourier.structure_factors(indices, xs.crystal_symmetry(), xs, held=self._held, parts="F0")[1], dtype=complex)
        rows = self.written_rows()
        if rows is None or data.last is None:
            return zero
        _, own, moved = rows
        pick = moved[data.last]
        if pick.any():
            zero[pick] = self.line_f0(indices[pick], own[data.last[pick]])
        return zero

    def _fourier_key(self, scale, fo, indices):
        """What the Fourier data of a plain refinement (no twin, no HKLF 5, no EXTI, no SWAT, no ABIN) are made of: the scale, the
        calculated intensities, the structure (what KeptFactors tells the structure by) and the observations; None for the others,
        whose data are made again each time."""
        xs = self.model.xray_structure
        if (self.twin_law_rows is not None or self.hklf5 is not None or self.extinction is not None or self.swat is not None
                or self.twin_fractions or getattr(xs, "_takanawa_abin", None) is not None):
            return None
        import hashlib
        arrays = (self.ls.fc_sq.data(), fo.data(), fo.sigmas())
        digest = hashlib.blake2b(b"".join(a.as_numpy_array().tobytes() for a in arrays), digest_size=16).digest()
        return (scale, digest, self._kept_factors._state_of(indices, fo.crystal_symmetry(), xs, self._held))

    def _fourier_data_at_scale(self, scale):
        ls = self.ls
        fo = self.fourier_observations()
        xs = self.model.xray_structure
        indices = self.fourier_indices()
        key = self._fourier_key(scale, fo, indices)
        if key is not None and self._fourier_kept is not None and self._fourier_kept[0] == key:
            # (the difference map, the .fcf and the R1 after merging take the same data of the final structure)
            return self._fourier_kept[1]
        data = self._fourier_data_made_at_scale(scale, ls, fo, xs, indices)
        self._fourier_kept = None if key is None else (key, data)
        return data

    def _fourier_data_made_at_scale(self, scale, ls, fo, xs, indices):
        f0 = self.fourier_f0(fo, indices)
        if self.extinction is None:
            return fourier.build(indices, fo.crystal_symmetry(), fo.data(), fo.sigmas(),
                                 ls.fc_sq.data(), f0, scale, skip_unusable=self.hklf5 is not None or self.twin_law_rows is not None,
                                 last_rank=self.fourier_rank())
        if self.basf_fractions:
            raw = np.asarray(ls.fc_sq.data(), dtype=float) / ls.extinction_multipliers
        else:
            full = self._kept_factors.get("F", fo.indices(), fo.crystal_symmetry(), xs, held=self._held)
            raw = np.abs(full) ** 2
        multipliers = [self.extinction.compute(h, float(value), False)[0]
                       for h, value in zip(fo.indices(), raw)]
        return fourier.build(indices, fo.crystal_symmetry(), fo.data(), fo.sigmas(),
                             raw, f0, scale, extinction_multipliers=multipliers, skip_unusable=self.hklf5 is not None or self.twin_law_rows is not None,
                             last_rank=self.fourier_rank())

    def r1_after_friedel_merging(self):
        """(R1, n) over the Friedel classes of the Fourier data, as the listing
        gives it after merging Friedel opposites (spec §9.2)."""
        return self.fourier_data().r1()

    def delayed_anis(self):
        """The atoms that ANIS makes anisotropic only after the first nrf cycles (L.S. n nrf, nrf > 0; insfile.Atom.anis_delayed),
        while they are still isotropic."""
        ins = self.model.ins
        return [] if ins is None else [a for a in ins.atoms if a.anis_delayed]

    def apply_delayed_anis(self):
        """ANIS acts: the delayed atoms become anisotropic, round, with the U they have now (the refined one: SHELXL turns the
        isotropic U of the cycles into the six Uij of a round atom at the start of the cycle after the nrf-th, docs/findings/rfree.md);
        the parameters change from here on, so the names of the parameters and the shifts of the last cycle are forgotten."""
        from .shelx import hfix
        from .shelx.insfile import Coded
        xs = self.model.xray_structure
        unit_cell = xs.unit_cell()
        for atom in self.delayed_anis():
            scatterer = xs.scatterers()[atom.index]
            u = hfix.iso_to_cif_u(scatterer.u_iso, tuple(unit_cell.parameters()))
            scatterer.u_star = adptbx.u_cif_as_u_star(unit_cell, (u[0], u[1], u[2], u[5], u[4], u[3]))
            flags = scatterer.flags
            flags.set_use_u_iso(False)
            flags.set_use_u_aniso(True)
            flags.set_grad_u_iso(False)
            flags.set_grad_u_aniso(True)
            atom.u = tuple(Coded(float(v)) for v in u)
            atom.anis_delayed = False
        self._names = None
        self._parameter_owner = None
        self._iso_parameter = None
        self._lever_arm = {}
        self._shift_history = None

    def _anis_due(self, cycles_done):
        """Whether ANIS acts for the cycle after `cycles_done` cycles (the final calculation counts as one): the cycle
        number is above the nrf of `L.S. n nrf`."""
        return bool(self.delayed_anis()) and cycles_done + 1 > self.model.ins.nrf

    def run(self, n_cycles, callback=None, should_stop=None):
        """n_cycles least-squares cycles; callback(cycle) after each, and
        should_stop() after each (True ends the run after that cycle, as name.fin
        does for shelxl: docs/findings/stop-fin.md).  With ANIS and `L.S. n nrf` (nrf > 0) the atoms are made anisotropic
        before the cycle number nrf + 1, or before the final calculation if the cycles end first."""
        # With `--gpu` the tables of a cycle and what is written of it are made while the card makes the next sum (`gpu.run_idle`): `pending`
        # is that work.  It is run, in the order of the cycles, before anything else is written (`gpu._say`), where the next cycle does
        # not wait for the card (before that cycle's own tables are made: `_cycle`), when that cycle stops with an error, and before the
        # run ends.
        pending = None
        self._defer_tables = DEFER_TABLES and gpu.wanted()
        self._planned_cycles = len(self.cycles) + n_cycles

        def finish(job):
            """Make what `job` holds (once); what it raised is raised here, where the cycle it belongs to would have raised it."""
            gpu.set_idle(None)
            if job is not None:
                job()
                if job.error is not None:
                    raise job.error
        try:
            for number in range(1, n_cycles + 1):
                if self._anis_due(len(self.cycles)):
                    finish(pending)
                    pending = None
                    self.apply_delayed_anis()
                gpu.set_idle(pending)
                try:
                    c = self.cycle()
                except BaseException:
                    # (what the cycle before wrote comes before what stops this one)
                    try:
                        finish(pending)
                    finally:
                        pending = None
                    raise
                job, pending = pending, None
                finish(job)
                gpu.cycle_made(getattr(self.ls, "built_single", False))     # (`--gpu`: the .lst says it before the cycle's own lines)
                # the last cycle of the plan (a name.fin that stops the run earlier is not known yet)
                c.is_last = number == n_cycles
                work, self._tables_job = self._tables_job, None
                if work is not None:
                    pending = _Deferred(work, callback, c)
                elif callback is not None:
                    callback(c)
                try:
                    stop = should_stop is not None and should_stop()
                except BaseException:
                    try:
                        job, pending = pending, None
                        finish(job)             # (the cycle is written before what stops the run is raised, as it was)
                    finally:
                        pending = None
                    raise
                if pending is not None and (stop or number == n_cycles):
                    job, pending = pending, None
                    finish(job)
                if stop:
                    break
        finally:
            gpu.set_idle(None)
            self._defer_tables, self._tables_job = False, None
        gpu.end_cycles(self.single.reason)
        if self._anis_due(len(self.cycles)):
            self.apply_delayed_anis()
        return self.cycles

    def free_variables(self):
        """Current values of the free variables tied to occupancies."""
        scatterers = self.model.xray_structure.scatterers()
        values = {n: link.value_from(scatterers[link.scatterer].occupancy)
                  for n, link in sorted(self.model.free_variable_links.items())}
        values.update({n: scalar.value for n, scalar in self.target_scalars.items()})
        return values

    def free_variable_gradients(self):
        """Derivatives of FVARs, sharing occupancy parameters where present."""
        rp = self.reparametrisation
        jac = rp.jacobian_transpose_matching_grad_fc()
        pm = self.model.xray_structure.parameter_map()
        gradients = {}
        for n, link in self.model.free_variable_links.items():
            column = pm[link.scatterer].occupancy
            if column < 0:
                gradients[n] = np.zeros(rp.n_independents)
            else:
                unit = flex.double(jac.n_cols, 0)
                unit[column] = 1 / link.a
                gradients[n] = (jac * unit).as_numpy_array().copy()
        for n, scalar in self.target_scalars.items():
            row = np.zeros(rp.n_independents)
            row[scalar.parameter.index] = 1
            gradients[n] = row
        return gradients

    def restraint_variables(self):
        values = self.free_variables()
        if self._basf_number is not None:
            for i, component in enumerate(self.basf_fractions):
                values[self._basf_number + i] = component.value
        return values

    def restraint_variable_gradients(self):
        gradients = self.free_variable_gradients()
        if self._basf_number is not None:
            for i, component in enumerate(self.basf_fractions):
                row = np.zeros(self.reparametrisation.n_independents)
                row[component.grad_index] = 1
                gradients[self._basf_number + i] = row
        return gradients

    def build_covariance(self):
        """Build the final matrix with the damping of the cycles (DAMP), as SHELXL's final su are made, with
        restraints or without (before step R-4 only an input with restraints was damped: spec I-22).  With SWAT the matrix
        is the one of the cycles of the least squares (without the spacing limit of the
        calculation after them, swat.py); it is built on an object of its own (covariance_ls),
        so that self.ls keeps the state of that calculation.
        """
        if self._cycle_su:
            return          # BLOC: the su are those of the cycles (full_covariance)
        if getattr(self.ls, "base_order0", False):
            # the last object has no normal matrix (CGLS, cg.py): a new one for the same structure
            self._setup()
            self._set_weighting()
        if self.swat is not None:
            # Fragile by design (review O3 of step 27b): `_setup()` below replaces
            # `self.reparametrisation` and `self.ls` by the objects of the cycles' form, and the
            # `finally` puts `self.ls` back; `self.reparametrisation` stays the one `_setup()`
            # made, which is the one the covariance matrix is read with.  A caller that wants
            # the matrix must read it from `covariance_ls()`; `self.ls` is the state of the
            # calculation after the cycles (the spacing limit), without the normal matrix.
            if self._covariance_ls is None:
                final_ls, clamp = self.ls, self.swat.clamp
                self.swat.clamp = False
                try:
                    self._setup()
                    self._build_covariance_of(self.ls)
                    covariance_ls = self.ls
                finally:
                    self.swat.clamp = clamp
                    self.ls = final_ls
                self._covariance_ls = covariance_ls
            return
        self._build_covariance_of(self.ls)

    def full_covariance(self):
        """The covariance matrix of all the parameters of the atoms of the structure as it is now (packed,
        upper), after the constraints and with SHELXL's scale of the su: the one the BOND tables and the table of
        the atoms take their esds from.  Built once for a state of the structure (`_setup` forgets it).  When the
        normal matrix of the final structure is singular (an atom with a negative principal U, say; the Cholesky
        factorisation of scitbx fails) the matrix of the last cycle is taken, as SHELXL's esds are those of its
        last cycle, and `covariance_of_last_cycle` is set (the listing names it)."""
        if self._full_covariance is None and self._cycle_su:
            self._full_covariance = self._covariance_of_the_cycles()
        if self._full_covariance is None:
            try:
                self.build_covariance()
                jac = self.reparametrisation.jacobian_transpose_matching_grad_fc()
                covariance = self.covariance_ls().covariance_matrix(jacobian_transpose=jac)
                covariance *= self.su_scale() ** 2              # (in place: the matrix is a new one)
                self._full_covariance = covariance
                # the matrix of the final structure has a factor: the last cycle's, kept for where it has none, is not asked for
                # again (its normal matrix is two triangles of memory)
                self._last_cycle = self._last_cycle_double = None
            except RuntimeError as error:
                if not _cholesky_failure(error) or self._last_cycle is None or self._linear_transform is not None:
                    raise
                ls, jac, scale = self._last_cycle_in_double()
                covariance = ls.covariance_matrix(jacobian_transpose=jac)
                covariance *= scale ** 2
                self._full_covariance = covariance
                self.covariance_of_last_cycle = True
        return self._full_covariance

    def _covariance_of_the_cycles(self):
        """full_covariance of a run with BLOC: of each parameter from the last cycle that determined it."""
        self.reparametrisation.linearise()
        jac = self.reparametrisation.jacobian_transpose_matching_grad_fc()
        matrix = self._cycle_su.composite(self._parameter_names())
        dense = flex.double(np.ascontiguousarray(matrix))
        dense.reshape(flex.grid(*matrix.shape))
        return jac.self_transpose_times_symmetric_times_self(dense.matrix_symmetric_as_packed_u())

    def block_sites(self):
        """The covariance of sites that each kept cycle of BLOC gives (blocked.BlockSites), [] without BLOC: the su of
        a distance, an angle, a torsion angle or a plane is the largest that one of them gives."""
        if not self._cycle_su:
            return []
        self.reparametrisation.linearise()
        jac = self.reparametrisation.jacobian_transpose_matching_grad_fc()
        jac.compact()
        return [blocked.BlockSites(rows, matrix, sites, jac, self.model.xray_structure)
                for rows, matrix, sites in self._cycle_su.blocks(self._parameter_names())]

    def covariance_ls(self):
        """The least-squares object that build_covariance() built the matrix on."""
        return self._covariance_ls if self.swat is not None and self._covariance_ls is not None \
            else self.ls

    def _build_covariance_of(self, ls):
        if not getattr(ls, "matrix_built", False) or getattr(ls, "built_single", False):
            ls.for_final_su = True      # its rows and product: the card's where the cycles were (`--gpu`), else double (single.py)
            ls.final_double = self._linear_transform is not None        # (the matrix after linear constraints is made in double)
            # the weights of the matrix are made with the scale factor of the last build; a second build of it (in double, where the
            # card's was not good enough) is made with the same one, not with that of the first
            ls.final_scale = None
            try:
                try:
                    ls.build_up()
                    self._damp_covariance(ls)
                    on_card = getattr(ls, "final_card", False)
                    if on_card and not self._final_matrix_is_reliable(ls):
                        on_card = False
                except single.LostColumn as error:        # (a column of the matrix made on the card is float noise after the scale factor)
                    single.LOG.debug("the matrix of the final su made on the card is made again in double: %s", error)
                    on_card = False
                if getattr(ls, "final_card", False) and not on_card:
                    ls.final_double = True
                    ls.build_up()
            finally:
                ls.final_scale = None       # (an error in a build must not leave it: the next build of this object takes the scale of its own)
            gpu.final_done(on_card)
        self._damp_covariance(ls)

    def _damp_covariance(self, ls):
        if not getattr(ls, "covariance_damped", False):
            if self._linear_transform is None:
                packed = ls.normal_matrix_packed_u()
                packed.matrix_packed_u_diagonal_add_in_place(
                    self.damping / 1000 * packed.matrix_packed_u_diagonal())
            ls.covariance_damped = True

    def final_diagonal(self, ls, direct):
        """The diagonal that the error of the card's matrix of the final su is proportional to, in the units of `direct` (the diagonal
        A_ii of the matrix as it is, after the scale factor was taken out, the restraints and DAMP were added): the card's product
        is wrong by about 8e-9 sqrt(d_i d_j) (docs/findings/gpu.md), d_i the diagonal of the sums *before* the scale factor was
        taken out, which `native_rows.reduced_equations` keeps as k^2 d_i / norm (the units of the reduced matrix) in `ls.final_noise`
        and which DAMP makes (1 + DAMP/1000) times larger as it does the diagonal.  The elimination makes a column that is nearly
        parallel to the scale factor's, or to a few columns that are parallel to it, much smaller than d_i (`single.MIN_KEPT` is
        the line of a column that is lost), where the error is not: it is a larger part of what is left.  The restraints and DAMP
        make a column larger, where `direct` is the larger of the two."""
        noise = ls.final_noise
        if noise is None or noise.size != direct.size:
            return direct
        return np.maximum(direct, noise * (1 + self.damping / 1000))

    def _final_matrix_is_reliable(self, ls):
        """Whether the matrix of the final su that the card made (float rows, a product with short float chains: D-158, single.py) is
        good enough for its su: it has a Cholesky factor and its inverse is finite, and the largest of D_i (A^-1)_ii is at most
        `single.MAX_FINAL_VIF`, D_i = the larger of A_ii and the diagonal before the scale factor was taken out (`final_diagonal`;
        D_i (A^-1)_ii = A_ii (A^-1)_ii = 1 / (1 - R_i^2), R_i the multiple correlation of the parameter i with the others, where nothing
        was taken out of the column).  The error that the rows and the product put into the matrix is multiplied by that number in the
        su (docs/findings/gpu.md).  The inverse that this makes is the one that the su are made from (kept by the factor).  Where it is
        not reliable the matrix is made again in double."""
        packed = ls.normal_matrix_packed_u()
        order = inverse.packed_size_to_n(packed.size())
        if order < lapack.MIN_ORDER or native_rows.LIB is None or lapack.functions() is None:
            # scitbx's factorisation overwrites the matrix (the su are made from that factor later), so the guard has its own of a copy
            dense = inverse.unpack_upper(packed, order)
            dense = np.triu(dense) + np.triu(dense, 1).T
            try:
                np.linalg.cholesky(dense)
                worst = _inflation(self.final_diagonal(ls, np.diag(dense).copy()), np.diag(np.linalg.inv(dense)))
            except np.linalg.LinAlgError:
                worst = float("inf")
            if not np.isfinite(worst):
                single.LOG.debug("the matrix of the final su made on the card has no Cholesky factor: made again in double")
                return False
        else:
            direct = packed.matrix_packed_u_diagonal().as_numpy_array().copy()
            try:
                covariance = ls.covariance_matrix(normalised_by_goof=False)      # (the factor and the inverse that the su are made from)
            except RuntimeError as error:
                if not _cholesky_failure(error):
                    raise
                single.LOG.debug("the matrix of the final su made on the card has no Cholesky factor: made again in double")
                return False
            worst = _inflation(self.final_diagonal(ls, direct), covariance.matrix_packed_u_diagonal().as_numpy_array() * ls.sum_w_yo_sq())
        ls.final_inflation = worst
        if not worst <= single.MAX_FINAL_VIF:
            single.LOG.debug("the matrix of the final su made on the card has D_i (A^-1)_ii up to %.3g (the line is %g): made again "
                             "in double", worst, single.MAX_FINAL_VIF)
            return False
        single.LOG.debug("the matrix of the final su made on the card: D_i (A^-1)_ii up to %.3g", worst)
        return True

    def free_variable_su(self):
        """Current FVAR su, including scalars with no scattering contribution.  When the normal matrix of the
        final structure is singular the matrix of the last cycle is taken with the last cycle's su scale, as
        `full_covariance` takes it (the scale of the matrix and of its su are those of one cycle)."""
        if not self.model.free_variable_links and not self.target_scalars:
            return {}           # no FVAR: nothing to invert
        if self._cycle_su:
            matrix = self._cycle_su.composite(self._parameter_names())
            return {number: math.sqrt(max(float(row @ matrix @ row), 0))
                    for number, row in self.free_variable_gradients().items()}
        self.build_covariance()
        scale = self.su_scale()
        try:
            packed = self.covariance_ls().covariance_matrix()
        except RuntimeError as error:
            if not _cholesky_failure(error) or self._last_cycle is None or self._linear_transform is not None:
                raise
            ls, _, scale = self._last_cycle_in_double()
            packed = ls.covariance_matrix()
            self.covariance_of_last_cycle = True
        size = packed.size()
        order = (math.isqrt(8 * size + 1) - 1) // 2
        if native_tables.available() and order * (order + 1) // 2 == size:
            # the packed triangle is read where it is (the dense matrix of 6611 parameters is 350 MB); the product with a
            # vector differs from the BLAS's in the order of the additions only
            values = packed.as_numpy_array()
            return {number: math.sqrt(max(float(native_tables.symmetric_product(values, order, 1.0, row) @ row), 0)) * scale
                    for number, row in self.free_variable_gradients().items()}
        cov = packed.matrix_packed_u_as_symmetric().as_numpy_array()
        return {number: math.sqrt(max(float(row @ cov @ row), 0)) * scale
                for number, row in self.free_variable_gradients().items()}

    def fvar(self):
        """The FVAR values to write: the overall scale factor osf (Fo^2 = osf^2
        Fc^2, so osf = sqrt(k)) and the free variables, refined or as read."""
        values = list(self.model.free_variables) or [1.0]
        # with SWAT the osf is that of the last cycle: the calculation after it limits the
        # spacing (swat.py) and its scale is not the one the cycle solved for
        scale = self.cycle_scale if self.swat is not None and self.cycle_scale else self.ls.scale_factor()
        values[0] = scale ** 0.5
        for n, v in self.free_variables().items():
            while len(values) < n:
                values.append(0.0)
            values[n - 1] = v
        return values

    @property
    def n_origin_fixing(self):
        """Origin-fixing restraints, one per polar direction: SHELXL counts
        them as restraints (P1: 3, Pc: 2, P2(1), Pca2(1): 1), except where it generates none
        (`origin_restraints_counted`)."""
        from cctbx import sgtbx
        group = self.model.xray_structure.space_group()
        shifts = sgtbx.structure_seminvariants(group).select(discrete=False)
        return len(shifts.vectors_and_moduli())

    @property
    def origin_rows_in_matrix(self):
        """True when the origin-fixing rows of the polar directions go into the normal equations.  An atom with
        all three coordinates fixed holds the origin of every polar direction by itself, and SHELXL then
        generates no origin-fixing restraint (listing_values.fixes_origin; step L-6o)."""
        from . import listing_values
        ins = self.model.ins
        return ins is None or not listing_values.fixes_origin(ins)

    @property
    def origin_restraints_counted(self):
        """True when the origin-fixing restraints count among the restraints (the number of the restrained GooF
        and of the REM of the .res).  SHELXL generates none with CGLS and none with an atom with all three
        coordinates fixed (listing_values.origin_restraints_generated).  With CGLS the rows stay in the normal
        equations, which are singular in the polar directions without them, and are not counted."""
        from . import listing_values
        ins = self.model.ins
        return ins is None or listing_values.origin_restraints_generated(ins)

    @property
    def n_restraints(self):
        """Restraints as SHELXL counts them, origin fixing included where SHELXL generates it."""
        origin = self.n_origin_fixing if self._origin_was_applied and self.origin_restraints_counted else 0
        if self._block is not None and not self._block.has_positions:
            origin = 0          # (SHELXL counts none in a cycle of BLOC that refines no position)
        return (self.ls.n_restraints or 0) + origin

    def restrained_goof(self, stats):
        """Use the current rows and data Q, with applied origin rows counted.

        Expressing Q via stats.goof also preserves the L.S. 0 OSF convention.
        """
        n, p = stats.n_all, stats.n_parameters + stats.n_extra
        return stats.goof * math.sqrt(
            (n - p) * (1 + getattr(self.ls, "restraint_R", 0) / n) / (n + self.n_restraints - p))

    def su_scale(self):
        """Factor on smtbx's su to give SHELXL's.  Without merged Friedel
        opposites, SHELXL counts a Friedel pair as one observation for the
        su: su^2 = (normal matrix)^-1 sum w D^2 / (n_F - p), n_F the number
        of reflections after merging Friedel opposites (n_F = n otherwise;
        docs/findings/cod-comparison.md).  smtbx divides by
        n - n_independents: its count leaves out the scale factor and the
        free variables that carry no parameter (n_unused_free_variables,
        D64), which SHELXL does count.  p is n_parameters.

        n_F of data with twin components is the number of the unique reflections of the Laue group that `Reflection
        statistics` counts (T-2, docs/findings/hklf5-abin-twst.md): those of the one component that TWST names (the first
        without TWST), or of all of them (TWST 0; a negative n; no BASF, whatever the TWST).

        With nextra (the third number of L.S. or CGLS) the p of the divisor is n_parameters + nextra: n_F - p - nextra
        (docs/findings/lsx-nextra.md)."""
        n = self.fo_sq.size()
        n_f = self._n_f_of_su()
        p = self.n_parameters_counted
        ratio = (n - self.reparametrisation.n_independents) / (n_f - p) if n_f > p else -1.0
        # a negative nextra with fewer reflections than parameters would give the root of a negative number
        if ratio < 0:
            return float("nan")
        return ratio ** 0.5

    def _bijvoet_pairs_of(self, fo_sq):
        """The number of Friedel pairs among the merged reflections `fo_sq` (a search that takes 3 ms for 120000 reflections, and the
        su are asked for 5 times in a cycle): made once for each set."""
        kept = self._bijvoet_pairs
        if kept is None or kept[0] is not fo_sq:
            kept = self._bijvoet_pairs = (fo_sq, fo_sq.n_bijvoet_pairs())
        return kept[1]

    def _friedel_classes_of(self, fo_sq):
        """The number of Friedel classes of the measurements `fo_sq` of data that are not merged, made once for each set."""
        kept = self._bijvoet_pairs
        if kept is None or kept[0] is not fo_sq:
            kept = self._bijvoet_pairs = (fo_sq, reflections.friedel_classes(fo_sq))
        return kept[1]

    def _n_f_of_su(self):
        """n_F of `su_scale`: the number of the reflections that the su counts.  With R_free these are all the merged
        reflections, the free ones too (docs/findings/rfree.md)."""
        fo_sq = self.fo_sq if self.free is None else self.free.all
        n = fo_sq.size()
        ins = self.model.ins
        if self.hklf5 is not None:
            # HKLF 5: the measurements are not merged and their indices may repeat; the count is that of the unique
            # indices of the lines of the statistics (hklf5.n_f)
            # (made once: it takes 0.1 s of a 64000 line data set, and the su is asked for several times in a cycle)
            if self._hklf5_n_f is None:
                refined = bool(self.twin_fractions and self.twin_fractions[0].grad)
                component = (reflections.twst_selection(ins, self.hklf5.n_domains if refined else None)
                             if ins is not None else (1 if refined else None))
                from . import hklf5 as hklf5_module         # (only HKLF 5 data come here: an ordinary run does not load it)
                self._hklf5_n_f = hklf5_module.n_f(self.hklf5, fo_sq.crystal_symmetry(), component)
            n_f = self._hklf5_n_f
        elif ins is not None and ins.merg < 2:
            n_f = self._friedel_classes_of(fo_sq)       # MERG 0 and 1: the measurements are not merged
        else:
            n_f = n - self._bijvoet_pairs_of(fo_sq) if fo_sq.anomalous_flag() else n
            if self.twin_components and ins is not None and reflections.twin_laws(ins) is not None:
                if self._twin_n_f is None:
                    component, stop = reflections.hklf4_twst(ins)
                    component = None if stop else component
                    # (the set of the statistics has the systematic absences of the component left out: the data of a twin keep the
                    # reflection that another component makes present, which is no point of the count)
                    self._twin_n_f = (n_f if component == 1 and not self.twin_law_rows else reflections.laue_count(
                        reflections.twin_statistics_set(fo_sq, ins, component)))
                n_f = self._twin_n_f
        return n_f
