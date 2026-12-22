"""Step P-2: the inverse of the normal matrix by LAPACK, the structure factors and the inverse made once, the
occupancy columns of the Jacobian from the sparse matrix (docs/findings/speed.md).  Nothing here needs
shelxl or the CCDC data: the structures are those of tests/data/cod, which are in git."""

import hashlib
import os
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest
from cctbx import miller
from cctbx.array_family import flex
from scitbx import linalg

from takanawa import dwcut, fourier_data, inverse, job, refine
from takanawa.dev import cifref, shelxl

COD = Path(__file__).parents[1] / "data" / "cod"


def packed_factor(matrix):
    """The packed upper triangle (by rows) of U with U^T U = matrix, as a flex.double and a numpy array."""
    upper = np.linalg.cholesky(matrix).T
    packed = upper[np.triu_indices(len(matrix))]
    return flex.double(packed), packed


def spd(n, condition, seed):
    """A symmetric positive definite matrix of the given condition number."""
    rng = np.random.default_rng(seed)
    q, _ = np.linalg.qr(rng.normal(size=(n, n)))
    eigenvalues = np.logspace(0, -np.log10(condition), n) if n > 1 else np.ones(1)
    return (q * eigenvalues) @ q.T


def relative_difference(a, b):
    """max |a - b| / sqrt(b_ii b_jj) over the packed upper triangles of two matrices of order n."""
    n = inverse.packed_size_to_n(len(a))
    rows, columns = np.triu_indices(n)
    diagonal = np.asarray(b)[np.cumsum([0] + [n - i for i in range(n - 1)])]
    scale = np.sqrt(diagonal[rows] * diagonal[columns])
    return float(np.max(np.abs(np.asarray(a) - np.asarray(b)) / scale))


def as_array(packed):
    return packed.as_numpy_array()


def reference_inverse_of_packed_u(array):
    """The inverse as it was made before the row copies: the index of np.triu_indices, a fancy index each way."""
    from scipy.linalg import lapack
    n = inverse.packed_size_to_n(array.size)
    indices = np.triu_indices(n)
    dense = np.zeros((n, n), order="F")
    dense[indices] = array
    result, info = lapack.dpotri(dense, lower=0, overwrite_c=1)
    assert info == 0
    return np.ascontiguousarray(result[indices])


@pytest.mark.parametrize("n", [1, 2, 5, 40, 200])
def test_dpotri_inverse_agrees_with_scitbx(n):
    packed, array = packed_factor(spd(n, 1e3, n) + np.eye(n))
    mine = inverse.inverse_of_packed_u(packed)
    assert mine is not None
    assert relative_difference(as_array(mine), linalg.inverse_of_u_transpose_u(packed)) < 1e-12


@pytest.mark.parametrize("condition", [1e6, 1e9])
def test_dpotri_inverse_of_a_nearly_singular_matrix_agrees_with_scitbx(condition):
    packed, array = packed_factor(spd(60, condition, 7))
    mine = inverse.inverse_of_packed_u(packed)
    assert relative_difference(as_array(mine), linalg.inverse_of_u_transpose_u(packed)) < 1e-12


@pytest.mark.parametrize("n", [1, 2, 3, 17, 150])
def test_the_row_copies_give_the_bits_of_the_fancy_index_form(n):
    # the packed triangle goes into the column-major array, and out of it, as np.triu_indices did
    packed, array = packed_factor(spd(n, 1e3, n) + np.eye(n))
    dense = inverse.unpack_upper(packed, n)
    assert dense.flags["F_CONTIGUOUS"]
    expected = np.zeros((n, n), order="F")
    expected[np.triu_indices(n)] = array
    assert np.array_equal(dense, expected)
    assert np.array_equal(as_array(inverse.pack_upper(dense)), array)
    assert np.array_equal(as_array(inverse.inverse_of_packed_u(packed)), reference_inverse_of_packed_u(array))


def test_the_inverse_is_the_inverse_of_the_matrix():
    matrix = spd(30, 1e4, 3)
    packed, _ = packed_factor(matrix)
    mine = as_array(inverse.inverse_of_packed_u(packed))
    dense = np.zeros((30, 30))
    dense[np.triu_indices(30)] = mine
    dense = dense + dense.T - np.diag(np.diag(dense))
    assert np.max(np.abs(dense @ matrix - np.eye(30))) < 1e-9


def test_a_zero_on_the_diagonal_of_the_factor_is_left_to_scitbx(monkeypatch):
    # dpotri refuses it (info > 0); the answer is then scitbx's, which is not an error but nan and inf
    packed = flex.double([1.0, 0.0, 0.5, 0.0, 0.0, 2.0])
    assert inverse.inverse_of_packed_u(packed) is None
    monkeypatch.setattr(inverse, "LAPACK_MIN_ORDER", 0)
    mine = np.array(inverse.inverse_of_u_transpose_u(packed))
    old = np.array(linalg.inverse_of_u_transpose_u(packed))
    assert np.array_equal(mine, old, equal_nan=True)
    assert not np.isfinite(old).all()


def test_a_small_matrix_is_inverted_by_scitbx(monkeypatch):
    def refused(*args):
        raise AssertionError("LAPACK for a small matrix")
    monkeypatch.setattr(inverse, "inverse_of_packed_u", refused)
    packed, _ = packed_factor(spd(inverse.LAPACK_MIN_ORDER - 1, 1e2, 5))
    assert np.array_equal(np.array(inverse.inverse_of_u_transpose_u(packed)),
                          np.array(linalg.inverse_of_u_transpose_u(packed)))
    assert np.array_equal(np.array(inverse.KeptInverse()(packed)),
                          np.array(linalg.inverse_of_u_transpose_u(packed)))


def test_scipy_is_not_imported_by_the_product_or_by_the_inverse_of_a_small_matrix():
    # scipy.linalg takes 0.12 s to import: not with the modules, and not for a matrix of fewer than
    # LAPACK_MIN_ORDER parameters (a subprocess, as the test process may have imported scipy already)
    code = (
        "import sys\n"
        "import takanawa.job\n"
        "assert 'scipy' not in sys.modules, 'scipy imported with takanawa.job'\n"
        "import numpy as np\n"
        "from scitbx.array_family import flex\n"
        "from takanawa import inverse\n"
        "n = inverse.LAPACK_MIN_ORDER - 1\n"
        "u = np.triu(np.eye(n) * 2.0)[np.triu_indices(n)]\n"
        "inverse.KeptInverse()(flex.double(u))\n"
        "assert 'scipy' not in sys.modules, 'scipy imported for a small matrix'\n"
        "inverse.inverse_of_u_transpose_u(flex.double(np.triu(np.eye(n + 1) * 2.0)[np.triu_indices(n + 1)]))\n"
        "assert 'scipy.linalg' in sys.modules, 'no LAPACK for a matrix of the minimum order'\n")
    result = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True,
                            env=dict(os.environ, PYTHONPATH=os.pathsep.join(sys.path)))
    assert result.returncode == 0, result.stderr


def test_a_large_matrix_is_inverted_by_lapack():
    n = inverse.LAPACK_MIN_ORDER
    packed, array = packed_factor(spd(n, 1e3, 5))
    assert np.array_equal(as_array(inverse.inverse_of_u_transpose_u(packed)),
                          as_array(inverse.inverse_of_packed_u(packed)))


def test_the_inverse_of_one_factor_is_made_once_and_given_as_copies(monkeypatch):
    monkeypatch.setattr(inverse, "LAPACK_MIN_ORDER", 0)
    calls = []
    original = inverse.inverse_of_packed_u
    monkeypatch.setattr(inverse, "inverse_of_packed_u", lambda factor: calls.append(1) or original(factor))
    kept = inverse.KeptInverse()
    first_factor, _ = packed_factor(spd(20, 1e2, 1))
    first = kept(first_factor)
    reference = np.array(first)
    first[0] = 12345.0                      # the caller divides the inverse in place
    again = kept(first_factor)
    assert len(calls) == 1
    assert np.array_equal(np.array(again), reference)
    other_factor, _ = packed_factor(spd(20, 1e2, 2))
    assert not np.array_equal(np.array(kept(other_factor)), reference)
    assert len(calls) == 2
    kept(other_factor)
    assert len(calls) == 2


def test_the_changed_factor_is_inverted_again_even_if_it_changed_by_one_bit(monkeypatch):
    monkeypatch.setattr(inverse, "LAPACK_MIN_ORDER", 0)
    kept = inverse.KeptInverse()
    packed, array = packed_factor(spd(10, 1e2, 4))
    before = np.array(kept(packed))
    packed[3] = np.nextafter(packed[3], 2 * packed[3] + 1)
    assert not np.array_equal(np.array(kept(packed)), before)


def test_the_hash_of_a_factor_does_not_depend_on_the_pieces_it_is_taken_in(monkeypatch):
    packed, array = packed_factor(spd(30, 1e2, 6))      # 465 elements
    whole = inverse._key_of(packed)
    assert whole == (465, hashlib.blake2b(array, digest_size=16).digest())
    monkeypatch.setattr(inverse, "_HASH_CHUNK", 7)
    assert inverse._key_of(packed) == whole


def refined(cod_id, tmp_path, n_cycles):
    d = cifref.read_deposit(COD / ("%s.cif" % cod_id))
    # without the ACTA: it gives the input an FMAP 2, whose map the run of refine_files makes (and keeps the sums of)
    (tmp_path / "x.ins").write_text(shelxl.edited(d.res_text, drop={"ACTA"}), encoding="latin-1")
    (tmp_path / "x.hkl").write_text(d.hkl_text, encoding="latin-1")
    return job.refine_files(tmp_path / "x.ins", n_cycles=n_cycles).refinement


def test_the_covariance_matrix_of_the_refinement_agrees_with_smtbx_and_inverts_once(tmp_path, monkeypatch):
    monkeypatch.setattr(inverse, "LAPACK_MIN_ORDER", 0)         # a matrix of 67 parameters, by dpotri
    r = refined("2243923", tmp_path, 2)
    calls = []
    original = inverse.inverse_of_packed_u
    monkeypatch.setattr(inverse, "inverse_of_packed_u", lambda factor: calls.append(1) or original(factor))
    ls = r.ls
    ls.build_up()
    jacobian = r.reparametrisation.jacobian_transpose_matching_grad_fc()
    smtbx = type(ls).__mro__[1]                                 # smtbx's class, with scitbx's inverse
    for transpose in (None, jacobian):
        mine = ls.covariance_matrix(jacobian_transpose=transpose)
        reference = smtbx.covariance_matrix(ls, transpose, normalised_by_goof=False)
        reference *= ls.covariance_scale()
        assert len(mine) == len(reference)
        assert np.max(np.abs(np.asarray(mine) - np.asarray(reference)) / np.max(np.abs(reference))) < 1e-12
    assert len(calls) == 1
    ls.build_up()                                               # another normal matrix, another inverse
    ls.covariance_matrix()
    assert len(calls) == 2


def reference_occupancy_jacobian(r):
    """What `_occupancy_jacobian` gave before the sparse Jacobian: the columns of the dense matrix."""
    owner, dense = r._independent_jacobian()
    columns = sorted((j, i) for j, (i, kind) in owner.items() if kind == "occ")
    return [i for _, i in columns], dense[:, [j for j, _ in columns]]


@pytest.mark.parametrize("cod_id", ["2023249", "2243923"])        # with refined occupancies (FVAR 2); without
def test_the_occupancy_jacobian_is_the_columns_of_the_dense_matrix(cod_id, tmp_path):
    r = refined(cod_id, tmp_path, 0)
    atoms, jacobian = r._occupancy_jacobian()
    expected_atoms, expected = reference_occupancy_jacobian(r)
    assert atoms == expected_atoms
    assert jacobian.shape == expected.shape
    assert np.array_equal(jacobian, expected)
    assert (len(atoms) > 0) == (cod_id == "2023249")


class CountedSums:
    """dwcut.structure_factors that counts its calls."""

    def __init__(self, monkeypatch):
        self.calls = 0
        original = dwcut.structure_factors

        def counted(*args, **kwargs):
            self.calls += 1
            return original(*args, **kwargs)
        monkeypatch.setattr(dwcut, "structure_factors", counted)


def observed(r):
    fo = r.ls.observations.fo_sq
    return fo.indices(), fo.crystal_symmetry(), r.model.xray_structure


def test_the_factors_at_the_observed_indices_are_summed_once_for_the_three_users(tmp_path, monkeypatch):
    r = refined("2243923", tmp_path, 1)
    sums = CountedSums(monkeypatch)
    first = r.fourier_data()
    assert sums.calls == 1                      # F0 only: the F of the direct sum is not used
    r.fourier_data()
    r.r1_after_friedel_merging()
    assert sums.calls == 1
    again = r.fourier_data()
    assert np.array_equal(again.f0, first.f0) and np.array_equal(again.fo_sq, first.fo_sq)


def test_the_kept_factors_are_those_of_a_direct_calculation_and_are_given_as_copies(tmp_path, monkeypatch):
    r = refined("2243923", tmp_path, 1)
    indices, symmetry, xs = observed(r)
    full, zero = fourier_data.structure_factors(indices, symmetry, xs, held=r._held)
    kept = fourier_data.KeptFactors()
    sums = CountedSums(monkeypatch)
    f0 = kept.get("F0", indices, symmetry, xs, held=r._held)
    assert sums.calls == 1 and np.array_equal(f0, zero)
    f0[:] = 0.0                                 # a caller that writes into what it was given
    assert np.array_equal(kept.get("F0", indices, symmetry, xs, held=r._held), zero)
    assert sums.calls == 1
    assert np.array_equal(kept.get("F", indices, symmetry, xs, held=r._held), full)
    assert sums.calls == 2
    kept.get("F", indices, symmetry, xs, held=r._held)
    assert sums.calls == 2


def test_the_kept_factors_are_calculated_again_for_another_structure(tmp_path, monkeypatch):
    r = refined("2243923", tmp_path, 1)
    indices, symmetry, xs = observed(r)
    kept = fourier_data.KeptFactors()
    before = kept.get("F0", indices, symmetry, xs)
    sums = CountedSums(monkeypatch)
    kept.get("F0", indices, symmetry, xs)
    assert sums.calls == 0
    scatterer = xs.scatterers()[3]
    site = scatterer.site
    scatterer.site = (site[0] + 1e-9, site[1], site[2])         # one atom, by one part in a billion
    moved = kept.get("F0", indices, symmetry, xs)
    assert sums.calls == 1 and not np.array_equal(moved, before)
    scatterer.site = site
    assert np.array_equal(kept.get("F0", indices, symmetry, xs), before)
    assert sums.calls == 2
    anisotropic = next(s for s in xs.scatterers() if s.flags.use_u_aniso())
    for atom, name, value in ((scatterer, "u_iso", scatterer.u_iso + 1e-9),
                              (scatterer, "occupancy", scatterer.occupancy - 1e-9),
                              (scatterer, "fdp", scatterer.fdp + 1e-9), (scatterer, "fp", scatterer.fp + 1e-9),
                              (anisotropic, "u_star", tuple(u + 1e-12 for u in anisotropic.u_star))):
        original = getattr(atom, name)
        setattr(atom, name, value)
        before_calls = sums.calls
        kept.get("F0", indices, symmetry, xs)
        assert sums.calls == before_calls + 1, name
        setattr(atom, name, original)
        kept.get("F0", indices, symmetry, xs)
    fewer = flex.miller_index(list(indices)[:-1])
    calls = sums.calls
    assert len(kept.get("F0", fewer, symmetry, xs)) == len(before) - 1
    assert sums.calls == calls + 1


def test_the_kept_factors_are_calculated_again_for_another_cell(tmp_path, monkeypatch):
    from cctbx import crystal, xray
    r = refined("2243923", tmp_path, 0)
    indices, symmetry, xs = observed(r)
    kept = fourier_data.KeptFactors()
    kept.get("F0", indices, symmetry, xs)
    sums = CountedSums(monkeypatch)
    kept.get("F0", indices, symmetry, xs)
    assert sums.calls == 0
    parameters = list(xs.unit_cell().parameters())
    parameters[0] *= 1 + 1e-9
    bigger = crystal.symmetry(unit_cell=tuple(parameters), space_group_info=symmetry.space_group_info())
    kept.get("F0", indices, bigger, xs)                         # the cell of the miller set
    assert sums.calls == 1
    kept.get("F0", indices, bigger, xs)
    assert sums.calls == 1
    moved = xray.structure(crystal_symmetry=bigger, scatterers=xs.scatterers())
    kept.get("F0", indices, bigger, moved)                      # the cell of the structure
    assert sums.calls == 2


def test_the_kept_factors_follow_the_u_held_at_the_floor(monkeypatch):
    from test_dwcut import structure
    xs = structure("P 21 21 21")
    ms = miller.build_set(xs.crystal_symmetry(), anomalous_flag=True, d_min=1.0)
    indices, symmetry = ms.indices(), ms.crystal_symmetry()
    xs.scatterers()[0].u_iso = -.3
    safe, held = dwcut.safe_structure(xs, 1.0)
    assert held
    kept = fourier_data.KeptFactors()
    sums = CountedSums(monkeypatch)
    plain = kept.get("F0", indices, symmetry, safe, held)
    assert sums.calls == 1
    kept.get("F0", indices, symmetry, safe, dict(held))
    assert sums.calls == 1
    assert np.array_equal(plain, fourier_data.structure_factors(indices, symmetry, safe, held)[1])
    index = next(iter(held))
    other = {index: held[index] + 1e-3}
    sums.calls = 0
    changed = kept.get("F0", indices, symmetry, safe, other)
    assert sums.calls == 1 and not np.array_equal(changed, plain)
    assert np.array_equal(changed, fourier_data.structure_factors(indices, symmetry, safe, other)[1])


@pytest.mark.parametrize("part", ["F", "F0"])
def test_one_part_of_the_direct_sum_is_the_same_as_the_part_of_both(tmp_path, part):
    r = refined("2243923", tmp_path, 0)
    indices, symmetry, xs = observed(r)
    both = fourier_data.structure_factors(indices, symmetry, xs, held=r._held)
    one = fourier_data.structure_factors(indices, symmetry, xs, held=r._held, parts=part)
    wanted, unwanted = (0, 1) if part == "F" else (1, 0)
    assert np.array_equal(one[wanted], both[wanted])
    assert one[unwanted] is None


def refined_with_extinction(cod_id, tmp_path, n_cycles):
    """The refinement of a COD structure whose .ins has EXTI (the deposited .res has none)."""
    d = cifref.read_deposit(COD / ("%s.cif" % cod_id))
    assert "\nEXTI" not in d.res_text and "\nWGHT" in d.res_text
    text = shelxl.edited(d.res_text, drop={"ACTA"}).replace("\nWGHT", "\nEXTI 0.002\nWGHT", 1)     # (no ACTA: see `refined`)
    (tmp_path / "x.ins").write_text(text, encoding="latin-1")
    (tmp_path / "x.hkl").write_text(d.hkl_text, encoding="latin-1")
    return job.refine_files(tmp_path / "x.ins", n_cycles=n_cycles).refinement


def test_the_fourier_data_of_the_extinction_path_are_those_of_the_direct_sums_of_before(tmp_path, monkeypatch):
    r = refined_with_extinction("2243923", tmp_path, 0)
    assert r.extinction is not None and not r.twin_components and r.swat is None
    indices, symmetry, xs = observed(r)
    fo = r.ls.observations.fo_sq
    # what the branch of EXTI made before: F and F0 from one direct sum of both, F^2 corrected by the multipliers
    full, zero = fourier_data.structure_factors(indices, symmetry, xs, held=r._held)
    raw = np.abs(full) ** 2
    multipliers = [r.extinction.compute(h, float(value), False)[0] for h, value in zip(indices, raw)]
    assert min(multipliers) < 0.9                               # the extinction does something to the data
    expected = fourier_data.build(fo.indices(), fo.crystal_symmetry(), fo.data(), fo.sigmas(), raw, np.abs(zero),
                                  r.fcf_scale(), extinction_multipliers=multipliers)
    sums = CountedSums(monkeypatch)
    data = r.fourier_data()
    assert sums.calls == 2                                      # F0 for the amplitudes, F for the multipliers: before, 4
    for name in ("indices", "fo_sq", "sigma", "f0"):
        assert np.array_equal(getattr(data, name), getattr(expected, name)), name
    again = r.fourier_data()
    assert r.r1_after_friedel_merging() == expected.r1()
    assert sums.calls == 2                                      # the later users take what was kept
    for name in ("indices", "fo_sq", "sigma", "f0"):
        assert np.array_equal(getattr(again, name), getattr(expected, name)), name
    scatterer = xs.scatterers()[2]
    scatterer.occupancy = scatterer.occupancy * (1 - 1e-9)      # another structure: summed again, by both
    r.fourier_data()
    assert sums.calls == 4
