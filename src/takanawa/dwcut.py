"""Replace only strong negative-U contributions, clipping each exponent at one.

Fractional coordinates and U-star are used throughout. Summing every space-group
operation with multiplicity/order_z also handles atoms on special positions.
The scattering registry and anomalous terms are those of the cctbx structure.
"""

import numpy as np
from cctbx.array_family import flex

from . import adp, native_rows


TWO_PI = 2 * np.pi
TWO_PI_SQ = 2 * np.pi ** 2


def parameter_slices(xs):
    """Slices in smtbx's grad_f_calc order, including only flagged parameters."""
    cursor = 0
    result = []
    for sc in xs.scatterers():
        flags = sc.flags
        atom = {}
        for name, enabled, size in (
                ("site", flags.grad_site(), 3),
                ("iso", flags.use_u_iso() and flags.grad_u_iso(), 1),
                ("star", flags.use_u_aniso() and flags.grad_u_aniso(), 6),
                ("occ", flags.grad_occupancy(), 1),
                ("fp", flags.grad_fp(), 1), ("fdp", flags.grad_fdp(), 1)):
            if enabled:
                atom[name] = slice(cursor, cursor + size)
                cursor += size
        result.append(atom)
    return result, cursor


def safe_structure(xs, d_min):
    """A safe structure and its original U values; return xs itself if untouched."""
    held = {}
    floor = adp.calc_floor(d_min)
    for i, sc in enumerate(xs.scatterers()):
        if sc.flags.use_u_aniso():
            up = adp.raised(xs.unit_cell(), sc.u_star, floor)
            if up is not None:
                held[i] = tuple(sc.u_star)
        elif sc.u_iso < floor:
            held[i] = sc.u_iso
    if not held:
        return xs, held
    safe = xs.deep_copy_scatterers()
    for i, u in held.items():
        sc = safe.scatterers()[i]
        if isinstance(u, tuple):
            sc.u_star = adp.raised(xs.unit_cell(), u, floor)
        else:
            sc.u_iso = floor
    return safe, held


class Correction:
    """Difference from safe smtbx Fc, retaining the stored U as the variable.

    A U displacement from the safe reference is also a displacement of the
    stored U. The artificial raising operation is never differentiated.
    """

    def __init__(self, xs, held):
        self.xs = xs
        self.held = dict(held)
        self.reference = {i: (tuple(xs.scatterers()[i].u_star) if isinstance(u, tuple)
                              else xs.scatterers()[i].u_iso) for i, u in held.items()}
        self.slices, self.n_parameters = parameter_slices(xs)
        self.operations = [(np.asarray(op.r().as_double()).reshape(3, 3),
                            np.asarray(op.t().as_double()))
                           for op in xs.space_group().all_ops()]

    def _reflection_data(self, indices):
        h = np.asarray(indices, dtype=float).reshape(-1, 3)
        dss = np.array([self.xs.unit_cell().d_star_sq(v) for v in indices])
        return h, dss, self.xs.scattering_type_registry().as_type_gaussian_dict(), {}

    def atom(self, i, indices, u, cut, derivatives=False, _data=None):
        """Complex contribution and flagged complex derivatives of one atom."""
        sc = self.xs.scatterers()[i]
        h, dss, registry, factors = self._reflection_data(indices) if _data is None else _data
        if sc.scattering_type not in factors:
            gaussian = registry[sc.scattering_type]
            factors[sc.scattering_type] = np.array(
                [gaussian.at_d_star_sq(float(v)) for v in dss], dtype=complex)
        f = factors[sc.scattering_type]
        if sc.flags.use_fp_fdp():
            f = f + complex(sc.fp, sc.fdp)
        weight = sc.weight_without_occupancy() if sc.flags.use() else 0.0     # (OMIT of atoms)
        total = np.zeros(len(h), dtype=complex)
        gradients = {key: np.zeros((len(h), sl.stop - sl.start), dtype=complex)
                     for key, sl in self.slices[i].items()} if derivatives else {}
        aniso = isinstance(u, tuple)
        for rotation, translation in self.operations:
            hr = h @ rotation
            if aniso:
                products = np.column_stack((hr[:, 0] ** 2, hr[:, 1] ** 2, hr[:, 2] ** 2,
                                             2 * hr[:, 0] * hr[:, 1],
                                             2 * hr[:, 0] * hr[:, 2],
                                             2 * hr[:, 1] * hr[:, 2]))
                exponent = -TWO_PI_SQ * (products @ np.asarray(u))
            else:
                exponent = -TWO_PI_SQ * dss * u
            live = exponent < 1 if cut else np.ones(len(h), dtype=bool)
            dw = np.exp(np.minimum(exponent, 1) if cut else exponent)
            phase = np.exp(1j * TWO_PI * (hr @ np.asarray(sc.site) + h @ translation))
            base = weight * dw * phase
            contribution = sc.occupancy * f * base
            total += contribution
            for key in gradients:
                if key == "site":
                    gradients[key] += contribution[:, None] * (1j * TWO_PI * hr)
                elif key == "star":
                    gradients[key] += (-TWO_PI_SQ * contribution * live)[:, None] * products
                elif key == "iso":
                    gradients[key][:, 0] += -TWO_PI_SQ * dss * contribution * live
                elif key == "occ":
                    gradients[key][:, 0] += f * base
                elif key == "fp":
                    gradients[key][:, 0] += sc.occupancy * base
                elif key == "fdp":
                    gradients[key][:, 0] += 1j * sc.occupancy * base
        return total, gradients

    def differences(self, indices, derivatives=False):
        delta = np.zeros(len(indices), dtype=complex)
        columns = {}
        # Share only within this evaluation: indices, the scattering registry
        # and anomalous terms may change before the next build.
        data = self._reflection_data(indices) if self.held else None
        for i, stored in self.held.items():
            sc = self.xs.scatterers()[i]
            safe = tuple(sc.u_star) if isinstance(stored, tuple) else sc.u_iso
            ref = self.reference[i]
            raw = (tuple(s + (c - b) for s, c, b in zip(stored, safe, ref))
                   if isinstance(stored, tuple) else stored + (safe - ref))
            new, grad_new = self.atom(i, indices, raw, True, derivatives, _data=data)
            old, grad_old = self.atom(i, indices, safe, False, derivatives, _data=data)
            delta += new - old
            for key, values in grad_new.items():
                sl = self.slices[i][key]
                for offset, column in enumerate(range(sl.start, sl.stop)):
                    columns[column] = values[:, offset] - grad_old[key][:, offset]
        return delta, columns


def structure_factors(ms, xs, held=None):
    """Native direct Fc plus the selected contributions' correction.

    Without held U values, detect raw strong negative U (HFIX's initial model).
    With held values, xs already has the safe U used by refinement.
    """
    if held is None:
        xs, held = safe_structure(xs, ms.d_min())
    native = native_rows.structure_factors(xs, ms.indices())
    full = (ms.structure_factors_from_scatterers(xs, algorithm="direct").f_calc() if native is None
            else ms.array(data=flex.complex_double(native)))
    if not held:
        return full
    delta, _ = Correction(xs, held).differences(ms.indices())
    return full.customized_copy(data=full.data() + flex.complex_double(delta))
