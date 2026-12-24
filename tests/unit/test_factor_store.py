"""F at the miller indices of the last structures is kept (`native_rows.FactorStore`, docs/findings/gpu.md, "The structure factors of the
final structure"): the last R, the Fourier map, the .fcf and the absolute structure ask for F of the same structure at the same indices, or at
their Friedel opposites, and each index is calculated once.  What is checked: the numbers are those of the kernel bit for bit whatever the
order, the subset and the repeats of the indices, a structure that is not the same (an atom moved, f'' changed, another table of form
factors) is calculated again, and the store keeps no more than its few states."""

import numpy as np
import pytest
from cctbx import crystal, xray

from takanawa import native_rows
from takanawa.reflections import miller_indices

pytestmark = pytest.mark.skipif(native_rows.LIB is None, reason="the C++ kernel is missing")


def structure(seed=1, table="it1992"):
    rng = np.random.default_rng(seed)
    xs = xray.structure(crystal_symmetry=crystal.symmetry((10.1, 11.2, 12.3, 90, 95, 90), "P 1 21/c 1"))
    for i, t in enumerate(["C", "C", "C", "N", "O", "O", "S", "Cl", "C"]):
        xs.add_scatterer(xray.scatterer("%s%d" % (t, i), site=tuple(rng.uniform(0, 1, 3)), u=0.02 + 0.01 * rng.random(), scattering_type=t))
    xs.scatterers()[3].flags.set_use_u_aniso(True)
    xs.scatterers()[3].u_star = (0.002, 0.003, 0.002, 0.0001, 0.0002, 0.0001)
    xs.scattering_type_registry(table=table)
    for scatterer in xs.scatterers():
        scatterer.fp, scatterer.fdp = 0.1, 0.2
        scatterer.flags.set_use_fp_fdp(True)
    return xs


def direct(xs, hkl):
    kernel = native_rows.Kernel(native_rows.Structure(xs, miller_indices(hkl)), xs, None)
    return native_rows.intensities(kernel, len(hkl), 3)[0]


@pytest.fixture(autouse=True)
def empty_store(monkeypatch):
    native_rows.FACTORS.clear()
    calculated = []
    original = native_rows.intensities

    def spy(kernel, n, workers, add=None, block=1024):
        calculated.append(n)
        return original(kernel, n, workers, add, block)
    monkeypatch.setattr(native_rows, "intensities", spy)
    yield calculated
    native_rows.FACTORS.clear()


def test_every_index_is_calculated_once_whatever_the_order_the_subset_and_the_repeats(empty_store):
    xs = structure()
    rng = np.random.default_rng(2)
    hkl = rng.integers(-8, 9, (3000, 3))
    first = native_rows.structure_factors(xs, miller_indices(hkl))
    assert first.tobytes() == direct(xs, hkl).tobytes()
    assert empty_store[0] == len(np.unique(hkl, axis=0))          # (the repeats of an index are calculated once)
    empty_store.clear()
    pick = rng.permutation(3000)[:1000]
    again = native_rows.structure_factors(xs, miller_indices(hkl[pick]))
    assert again.tobytes() == first[pick].tobytes() and empty_store == []
    # some indices that are kept and some that are not: only the others are calculated
    more = np.vstack([hkl[:10], rng.integers(-9, 10, (200, 3)), hkl[:10]])
    mixed = native_rows.structure_factors(xs, miller_indices(more))
    assert len(empty_store) == 1 and empty_store[0] <= 200
    assert mixed.tobytes() == direct(xs, more).tobytes()
    # a copy: a caller that changes what it got does not change what the next one gets
    mixed[:] = 0.0
    assert native_rows.structure_factors(xs, miller_indices(more)).tobytes() == direct(xs, more).tobytes()


def test_the_opposites_of_the_indices_are_found_where_they_were_calculated(empty_store):
    xs = structure()
    hkl = np.array([(h, k, l) for h in range(-3, 4) for k in range(-3, 4) for l in range(-3, 4)])
    native_rows.structure_factors(xs, miller_indices(hkl))
    empty_store.clear()
    opposite = native_rows.structure_factors(xs, miller_indices(-hkl))
    assert empty_store == []
    assert opposite.tobytes() == direct(xs, -hkl).tobytes()


def test_a_structure_that_is_not_the_same_is_calculated_again(empty_store):
    xs = structure()
    hkl = np.random.default_rng(3).integers(-6, 7, (200, 3))
    native_rows.structure_factors(xs, miller_indices(hkl))
    changes = [lambda s: setattr(s.scatterers()[0], "site", (0.31, 0.2, 0.1)),
               lambda s: setattr(s.scatterers()[1], "u_iso", 0.05),
               lambda s: setattr(s.scatterers()[2], "occupancy", 0.5),
               lambda s: setattr(s.scatterers()[3], "u_star", (0.003, 0.003, 0.002, 0.0001, 0.0002, 0.0001)),
               lambda s: setattr(s.scatterers()[4], "fdp", 0.0),
               lambda s: s.scatterers()[5].flags.set_use_fp_fdp(False)]
    for change in changes:
        other = structure()
        change(other)
        empty_store.clear()
        result = native_rows.structure_factors(other, miller_indices(hkl))
        assert empty_store, change
        assert result.tobytes() == direct(other, hkl).tobytes()
    other = structure(table="wk1995")           # (another table of the form factors)
    empty_store.clear()
    result = native_rows.structure_factors(other, miller_indices(hkl))
    assert empty_store and result.tobytes() == direct(other, hkl).tobytes()
    assert not np.array_equal(result, native_rows.structure_factors(structure(), miller_indices(hkl)))


def test_the_same_site_taken_as_special_or_not_is_another_structure(empty_store):
    """The kernel reads the weight of the site: an atom at the same coordinates on the inversion centre, with the weight of a special position
    (min_distance_sym_equiv 0.5, as the input is read) or of a general one (0), is a state of its own, and F is its own."""
    hkl = np.random.default_rng(15).integers(-6, 7, (200, 3))

    def on_the_centre(min_distance):
        xs = structure()
        scatterer = xs.scatterers()[0]
        scatterer.site = (0.0, 0.0, 0.0)
        scatterer.apply_symmetry(xs.unit_cell(), xs.space_group(), min_distance_sym_equiv=min_distance)
        return xs
    special, general = on_the_centre(0.5), on_the_centre(0.0)
    assert special.scatterers()[0].site == general.scatterers()[0].site
    assert special.scatterers()[0].weight_without_occupancy() != general.scatterers()[0].weight_without_occupancy()
    assert native_rows.structure_state(special) != native_rows.structure_state(general)
    first = native_rows.structure_factors(special, miller_indices(hkl))
    empty_store.clear()
    second = native_rows.structure_factors(general, miller_indices(hkl))
    assert empty_store == [len(np.unique(hkl, axis=0))]
    assert second.tobytes() == direct(general, hkl).tobytes() and first.tobytes() == direct(special, hkl).tobytes()
    assert not np.array_equal(first, second)


def test_the_same_values_in_another_object_are_the_same_structure(empty_store):
    hkl = np.random.default_rng(4).integers(-6, 7, (100, 3))
    native_rows.structure_factors(structure(), miller_indices(hkl))
    empty_store.clear()
    native_rows.structure_factors(structure(), miller_indices(hkl))
    assert empty_store == []


def test_only_the_last_few_states_are_kept(empty_store):
    hkl = np.random.default_rng(5).integers(-6, 7, (100, 3))
    for k in range(native_rows.FactorStore.STATES + 1):
        xs = structure()
        xs.scatterers()[0].u_iso = 0.02 + 0.001 * k
        native_rows.structure_factors(xs, miller_indices(hkl))
    assert len(native_rows.FACTORS.states) == native_rows.FactorStore.STATES
    empty_store.clear()
    xs = structure()
    xs.scatterers()[0].u_iso = 0.02              # (the oldest, gone)
    native_rows.structure_factors(xs, miller_indices(hkl))
    assert empty_store


def test_no_indices_and_no_kernel():
    assert len(native_rows.structure_factors(structure(), miller_indices(np.zeros((0, 3), dtype=int)))) == 0
    native_rows.remember_factors(structure(), np.zeros((0, 3), dtype=int), np.zeros(0, dtype=complex))


def test_the_intensities_of_the_kept_factors_are_the_kernels_bit_for_bit(empty_store):
    xs = structure()
    hkl = np.random.default_rng(6).integers(-7, 8, (400, 3))
    assert native_rows.stored_intensities(xs, hkl) is None
    kernel = native_rows.Kernel(native_rows.Structure(xs, miller_indices(hkl)), xs, None)
    factors, intensity = native_rows.intensities(kernel, len(hkl), 2)
    native_rows.remember_factors(xs, hkl, factors)
    again = native_rows.stored_intensities(xs, hkl)
    assert again is not None and again.tobytes() == intensity.tobytes()
    assert native_rows.stored_intensities(xs, np.vstack([hkl, [[20, 20, 20]]])) is None           # (an index that is not kept)
    other = structure()
    other.scatterers()[0].u_iso = 0.07
    assert native_rows.stored_intensities(other, hkl) is None
