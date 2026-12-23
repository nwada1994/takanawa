"""The data of shelxl's Fourier calculation, and the R1 after merging Friedel
opposites that the listing gives (spec §8.6, §9.2; docs/findings/listing.md).

shelxl takes the observed intensities with the anomalous dispersion taken out
of the structure factor (I-22):

    Fo'^2 = Fo^2 / k * |F0|^2 / |F|^2

with k the scale factor (Fo^2 ~ k |F|^2), F the structure factor with f' and
f'' and F0 the one with f'' set to 0.  Friedel opposites (classes that
inversion makes equal) are averaged with the weights of SHELX's merging
(Fo^2 / sigma^2 when Fo^2 > 3 sigma, else 3 / sigma), with sigma' =
(sum 1 / sigma^2)^(-1/2).  A negative Fo'^2 after averaging counts as zero.
Everything here is on the Fc scale (divided by k), as the .fcf will be (1-2).
A class whose structure factors all vanish (|F| < ZERO_F) is left out, as shelxl
leaves it out of the Fourier data and of LIST 6.
"""

from __future__ import annotations

import hashlib
from dataclasses import dataclass

import numpy as np
from cctbx import miller
from cctbx.array_family import flex

from . import dwcut
from .reflections import index_array, miller_indices


# shelxl leaves a Friedel class out of the Fourier data (and of LIST 6) when its
# structure factors vanish: all of its |F| below this.  The divisor |F|^2 of
# Fo' makes such a class meaningless.  Seen with shelxl: |F| of 9e-5 left out,
# 1.05e-4 kept (docs/findings/fcf.md); the exact zeros of a model are left out too
ZERO_F = 1e-4


@dataclass
class FourierData:
    indices: np.ndarray     # the asymmetric-unit index of each class, (n, 3)
    fo_sq: np.ndarray       # Fo'^2 of each class, on the Fc scale
    sigma: np.ndarray       # sigma' of each class, on the Fc scale
    f0: np.ndarray          # |F0| of each class
    last: np.ndarray = None  # a general twin: the observation that is last in each class (its |F0| and phase are the class's), see `build`

    @property
    def n(self):
        return len(self.fo_sq)

    def r1(self):
        """(R1, number of classes) with Fo' = sqrt(Fo'^2) against |F0|."""
        fo = np.sqrt(self.fo_sq)
        return float(np.sum(np.abs(fo - self.f0)) / np.sum(fo)), self.n


def structure_factors(indices, symmetry, xs, held=None, parts="both", abin=True):
    """(F, F0) at the miller indices: F with f' and f'', and F0 with f'' set to
    zero (a copy of xs), as complex arrays in the order of the indices.  `parts` "F" or "F0"
    calculates only that one (the direct sum is the cost) and gives None for the other.  `abin` False leaves out the
    A + iB of ABIN (the free reflections of R_free have none in SHELXL: docs/findings/rfree.md)."""
    if not isinstance(indices, flex.miller_index):
        indices = miller_indices(indices)
    if held is None:
        held = getattr(xs, "_takanawa_dw_held", None)
    ms = miller.set(symmetry, indices, anomalous_flag=True)
    full = zero = None
    # ABIN: the structure factor of the least squares is F + A + iB, and F0 of LIST 6 and of the map is F0 + A for a group with a
    # centre (the real part of A + iB only: shelxl's F0 of a centrosymmetric group is real, the phase of its LIST 6 is 0 or 180
    # degrees whatever the B of the .fab; docs/findings/hklf5-abin-twst.md, T-3) and F0 + A + iB for one without.  The structure
    # carries the A + iB (Refinement)
    partial = getattr(xs, "_takanawa_abin", None) if abin else None
    added = partial.at(index_array(indices)) if partial is not None else None
    if parts in ("both", "F"):
        full = np.array(dwcut.structure_factors(ms, xs, held).data(), dtype=complex)
        if added is not None:
            full = full + added
    if parts in ("both", "F0"):
        xs0 = xs.deep_copy_scatterers()
        for scatterer in xs0.scatterers():
            scatterer.fdp = 0.0
        zero = np.array(dwcut.structure_factors(ms, xs0, held).data(), dtype=complex)
        if added is not None:
            # (a group with no centre: F0 of the .fcf and of the map is F0 + A + iB, B included: the phases of its LIST 6 are
            # not 0 or 180 degrees, sponge-combinations.md, B)
            zero = zero + (np.real(added) if partial.centric else added)
    return full, zero


def component_factors(indices, scalar_indices, symmetry, xs, held=None, abin=True, absent=None, zero_fdp=False):
    """F of the lines that a twin law makes of measured reflections: `indices` are the indices of the lines and `scalar_indices`
    those of the measurements.  The form factors and the isotropic Debye-Waller factor are those of the measured index and the
    anisotropic one and the phases those of the line's own index, and an index that the centring extinguishes has F = 0
    (shelxl's rule for the components of a twin: docs/findings/twin.md, 0.4.0).  Without the C++ kernel, or with atoms held at
    a floor of the Debye-Waller exponent, the form factors are those of the line's index (the same where the twin law keeps
    the metric of the lattice).  `absent`: a boolean array of the lines that the symmetry extinguishes (tested on the index before
    it was rounded: twin.absent_real); None tests the indices.  `zero_fdp`: F0 (f'' set to zero) instead of F."""
    from . import native_rows, twin

    indices = np.array([tuple(h) for h in indices], dtype=np.int64).reshape(-1, 3)
    if absent is None:
        absent = twin.absent_real(xs.space_group(), indices)
    if native_rows.LIB is not None and not held:
        scalar = [tuple(int(v) for v in h) for h in scalar_indices]
        lines = flex.miller_index([tuple(int(v) for v in h) for h in indices])
        calculated = xs
        if zero_fdp:
            calculated = xs.deep_copy_scatterers()
            for scatterer in calculated.scatterers():
                scatterer.fdp = 0.0
        kernel = native_rows.Kernel(native_rows.Structure(calculated, lines, flex.miller_index(scalar)), calculated, None)
        partial = getattr(xs, "_takanawa_abin", None) if abin else None
        add = None if partial is None else np.asarray(partial.at(indices), dtype=complex)
        full = native_rows.intensities(kernel, len(indices), 1, add)[0]
    else:
        # (without the kernel, or with atoms held at a floor of the Debye-Waller exponent: the factors of the line's own index, which are
        # those of the measurement where the matrix keeps the metric of the lattice; for another one the numbers would not be
        # shelxl's, and they are not given)
        scalar = np.array([tuple(h) for h in scalar_indices], dtype=np.int64).reshape(-1, 3)
        unit_cell = xs.unit_cell()
        if not np.allclose(twin.d_star_sq(unit_cell, indices), twin.d_star_sq(unit_cell, scalar), rtol=1e-9, atol=0.0):
            raise NotImplementedError("the lines of a twin with a matrix that does not keep the metric of the lattice need takanawa's C++ "
                                      "kernel, and not an atom whose U is below the floor of the Debye-Waller exponent")
        full = structure_factors(indices, symmetry, xs, held, parts="F0" if zero_fdp else "F", abin=abin)[0 if not zero_fdp else 1]
    return np.where(absent, 0.0, full)


class KeptFactors:
    """F or F0 at one list of miller indices (`structure_factors`), kept while the structure is the same: the
    Fourier map, the .fcf and the R1 after merging all take F0 at the observed indices of the final
    structure, and the direct sum behind it takes about 1.4 s for 89240 reflections and 435 atoms.  The
    structure is told by what the refinement changes (the sites, U, occupancies) and by what the sum
    reads besides (the cell, the space group, f', f'', the scattering types, the U held at a floor, and the
    indices); a call with another structure replaces what was kept.  The scattering type registry (the
    coefficients of the Gaussians of the form factors) is not in the state: it is made when the model is set
    up and does not change while a Refinement runs, so a KeptFactors belongs to one Refinement (its
    `_kept_factors`) and is not shared between models.  The arrays given are copies, so a caller
    that changes them does not change what the next one gets."""

    def __init__(self):
        self._state = None
        self._parts = {}

    @staticmethod
    def _state_of(indices, symmetry, xs, held):
        if held is None:
            held = getattr(xs, "_takanawa_dw_held", None)
        raw = np.asarray(indices.as_vec3_double().as_double().as_numpy_array(), dtype=float)
        scatterers = tuple(
            (s.scattering_type, s.site, s.u_iso, s.u_star, s.occupancy, s.fp, s.fdp, s.flags.use_u_iso(),
             s.flags.use_u_aniso(), s.flags.use_fp_fdp()) for s in xs.scatterers())
        cells = tuple(tuple(c.unit_cell().parameters()) + (c.space_group().type().hall_symbol(),)
                      for c in (symmetry, xs))
        kept = None if held is None else tuple(sorted(held.items()))
        return (raw.size, hashlib.blake2b(raw, digest_size=16).digest(), cells, scatterers, kept,
                id(getattr(xs, "_takanawa_abin", None)))

    def get(self, part, indices, symmetry, xs, held=None):
        """A copy of F (part "F") or F0 (part "F0") at the miller indices, calculated if the structure
        or the indices are not those of the last call."""
        if not isinstance(indices, flex.miller_index):
            indices = miller_indices(indices)
        state = self._state_of(indices, symmetry, xs, held)
        if state != self._state:
            self._state, self._parts = state, {}
        if part not in self._parts:
            full, zero = structure_factors(indices, symmetry, xs, held, parts=part)
            self._parts[part] = full if part == "F" else zero
        return self._parts[part].copy()


def f0_amplitudes(miller_array, xs, held=None, swat=None, kept=None, indices=None):
    """|F0| at the indices of the miller array (see structure_factors), or at `indices` (a flex.miller_index of the same length: the
    index a measurement of a general twin is written under); with SWAT, A |F0| (the
    multiplier of the calculation after the cycles, swat.py: SHELXL's Fc of LIST 6 and of the
    difference map is that of the corrected structure factor).  `kept`: a KeptFactors, which F0
    is taken from (and calculated into) instead of being calculated again."""
    if indices is None:
        indices = miller_array.indices()
    if kept is None:
        zero = structure_factors(indices, miller_array.crystal_symmetry(), xs, held,
                                 parts="F0")[1]
    else:
        zero = kept.get("F0", indices, miller_array.crystal_symmetry(), xs, held)
    f0 = np.abs(zero)
    if swat is not None:
        from . import swat as swat_module
        s_sq = swat_module.s_squared(xs.unit_cell(), indices, True)
        f0 = f0 * swat_module.multipliers(s_sq, *swat.values)[0]
    return f0


def classes(indices, symmetry):
    """(asymmetric-unit index of each class, class of each reflection), with
    Friedel opposites in one class."""
    if not isinstance(indices, flex.miller_index):
        indices = miller_indices(indices)
    keys = index_array(miller.set(symmetry, indices, anomalous_flag=False).map_to_asu().indices())
    if not len(keys):
        return keys, np.zeros(0, dtype=np.int64)
    # the rows are sorted by (h, k, l) as np.unique(axis=0) does, on one integer made of the three
    low = keys.min(axis=0)
    span = keys.max(axis=0) - low + 1
    key = (keys[:, 0] - low[0]) * (span[1] * span[2]) + (keys[:, 1] - low[1]) * span[2] + (keys[:, 2] - low[2])
    unique_key, inverse = np.unique(key, return_inverse=True)
    unique = np.stack([unique_key // (span[1] * span[2]) + low[0], unique_key // span[2] % span[1] + low[1],
                       unique_key % span[2] + low[2]], axis=1)
    return unique, np.asarray(inverse).reshape(-1)


def build(indices, symmetry, fo_sq, sigmas, fc_sq, f0, k, extinction_multipliers=None, skip_unusable=False, last_rank=None):
    """The Fourier data of the reflections, all arrays in the order of
    `indices` (miller indices): Fo^2 and sigma as read (merged), |F|^2 with
    f'', |F0| with f'' = 0, and the scale factor k.  `skip_unusable` (HKLF 5 data, and a general twin, whose BASF below 0 can make a mixed intensity negative): a measurement whose |F|^2 (the mixed
    intensity, which is not positive for a first domain with a negative scale) is below ZERO_F^2 is not one of its
    class's: it has no weight in the mean of Fo'^2 and none in sigma' (SHELXL does the same, docs/findings/
    hklf5-abin-twst.md, `T-1b fix`); with HKLF 4 data it keeps Fo'^2 = Fo^2/k as before.  `extinction_multipliers` (EXTI): SHELXL merges
    the lines of a class with the weights of Fo^2/(K m) and sigma/(K m), which are those of Fo^2 and sigma times m (Fo^2/sigma^2 m,
    3 m/sigma), whatever the kind of data; the lines of one class have other mixed intensities, so other m (HKLF 5 data: docs/findings/
    hklf5-abin-twst.md, `T-1c`; HKLF 4 data: the Friedel opposites of a non-centrosymmetric class under MERG 2, the lines of a twin
    class: `T-1c fix`, decision A).  `last_rank` (a general twin: the position of each measurement in the order of the .fcf): the |F0| of a
    class is that of its member that comes last (the members of a class can have F0 that differ by the lines of the components,
    `Refinement.fourier_f0`, and shelxl has the last one's, its phase too; docs/findings/twin.md, 0.4.0), and the mean of them without it."""
    fo_sq = np.asarray(fo_sq, dtype=float)
    sigmas = np.asarray(sigmas, dtype=float)
    f_sq = np.asarray(fc_sq, dtype=float)
    f0 = np.asarray(f0, dtype=float)
    ratio = np.ones_like(f_sq)
    np.divide(f0 * f0, f_sq, out=ratio, where=f_sq > 0)
    multipliers = (np.ones_like(f_sq) if extinction_multipliers is None
                   else np.asarray(extinction_multipliers, dtype=float))
    corrected = fo_sq / (k * multipliers) * ratio
    weight = np.where(fo_sq > 3 * sigmas, fo_sq / sigmas ** 2, 3.0 / sigmas) * multipliers
    usable = f_sq >= ZERO_F ** 2
    inverse_sigma_sq = 1.0 / (sigmas / multipliers) ** 2
    if skip_unusable:
        weight = np.where(usable, weight, 0.0)
        inverse_sigma_sq = np.where(usable, inverse_sigma_sq, 0.0)
    unique, inverse = classes(indices, symmetry)
    n = len(unique)
    counts = np.bincount(inverse, minlength=n).astype(float)
    with np.errstate(invalid="ignore", divide="ignore"):      # (a class with no usable line has 0/0 and is left out below)
        mean = np.bincount(inverse, weights=weight * corrected, minlength=n) \
            / np.bincount(inverse, weights=weight, minlength=n)
        sigma = np.sqrt(1.0 / np.bincount(inverse, weights=inverse_sigma_sq, minlength=n))
    # a class all of whose reflections have |F| below ZERO_F is left out
    live = np.bincount(inverse, weights=usable.astype(float), minlength=n) > 0
    last = None
    if last_rank is None:
        class_f0 = np.bincount(inverse, weights=f0, minlength=n) / counts
    else:
        order = np.lexsort((np.asarray(last_rank), inverse))
        last = order[np.searchsorted(inverse[order], np.arange(n), side="right") - 1]
        class_f0 = f0[last]
    return FourierData(
        indices=unique[live],
        fo_sq=np.maximum(mean, 0.0)[live],
        sigma=(sigma / k)[live],
        f0=class_f0[live],
        last=None if last is None else last[live])
