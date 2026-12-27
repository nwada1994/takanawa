"""CGLS by conjugate gradients without the normal matrix (cg.py, spec D-171): the products with the matrix that is not formed are
those of the matrix of L.S., and a CGLS refinement ends where the L.S. refinement of the same input ends.  The structures are
those of tests/data/cod, which are in git; nothing needs shelxl."""

import io
import os
import re
from pathlib import Path

import numpy as np
import pytest
from cctbx import uctbx
from cctbx.array_family import flex

import gpu_fake
from takanawa import blas, cg, fork_blocks, gpu, gpu_cg, gpu_rows, job, native_rows
from takanawa.dev import cifref, shelxl
from takanawa.shelx import build

COD = Path(__file__).parents[1] / "data" / "cod"

pytestmark = pytest.mark.skipif(native_rows.LIB is None or blas.ssyrk() is None,
                                reason="the C++ kernel or the BLAS's ssyrk is not there")

# name: the file of the structure.  2023249: PART and free variables of the occupancies; 2023082: DFIX in P 21 (polar);
# 2023091: SIMU, ISOR, DFIX and HKLF 5; 2023478: HKLF 5 with BASF and EXTI; 2243787: C c (polar in two directions);
# 2023013: a general twin with BASF and SADI; 2020921: a twin with EADP; 2023025: AFIX 66, SIMU and DELU
STRUCTURES = {
    "2023249": COD / "2023249.cif",
    "2023082": COD / "extra" / "2023082.cif",
    "2023091": COD / "hklf5" / "2023091.cif",
    "2023478": COD / "hklf5" / "2023478.cif",
    "2243787": COD / "2243787.cif",
    "2023013": COD / "stage4" / "2023013.cif",
    "2020921": COD / "twin" / "2020921.cif",
    "2023025": COD / "stage3" / "2023025.cif",
}


def inputs(name, solver, more=()):
    deposit = cifref.read_deposit(STRUCTURES[name])
    text = shelxl.edited(deposit.res_text, drop={"ACTA"})
    text, count = re.subn(r"(?m)^(L\.S\.|CGLS)[ \t].*$", solver, text)
    assert count == 1
    for line in more:
        text = text.replace("\nHKLF", "\n%s\nHKLF" % line, 1)
    return text, deposit.hkl_text


def synthetic(form, seed, hydrogens=0, atoms=30, d_min=0.9, cycles="CGLS 4"):
    """(.ins, .hkl) of a made-up structure in P-1 whose occupancies are all refined: each atom's by one of two free variables
    (form "two": they scale every |F|, as the scale factor does), or every atom that is not H by one free variable (form "one",
    with `hydrogens` riding H atoms of fixed occupancy, the only thing that keeps it apart from the scale factor), or every
    second atom by one free variable (form "part").  The data are Fc^2 with noise."""
    rng = np.random.default_rng(seed)
    cell = (9.0, 10.0, 11.0, 90.0, 100.0, 90.0)
    unit_cell = uctbx.unit_cell(cell)
    sites = []
    while len(sites) < atoms:          # (no atom closer than 1.3 A to another or to an image of itself by the inversion)
        x = rng.random(3)
        if all(unit_cell.length(tuple(d - np.round(d))) >= 1.3 for d in [2 * x] + [s for y in sites for s in (x - y, x + y)]):
            sites.append(x)
    lines = ["TITL synthetic", "CELL 0.71073 %s" % " ".join(map(str, cell)), "ZERR 4 0.001 0.001 0.001 0 0.01 0", "LATT 1",
             "SFAC C H N O", "UNIT 40 20 10 10", cycles, "WGHT 0.1", "FVAR %s" % ("1.0 0.6 0.4" if form == "two" else "1.0 0.7")]
    made = 0
    for i, x in enumerate(sites):
        element = "CNO"[i % 3]
        u = 0.02 + 0.03 * rng.random()
        lines.append("%s%d %d %.5f %.5f %.5f %.1f %.4f %.4f %.4f =\n %.4f %.4f %.4f" % (
            element, i + 1, (1, 3, 4)[i % 3], *x,
            {"two": 21.0 if i % 2 else 31.0, "one": 21.0, "part": 21.0 if i % 2 else 11.0}[form], u, 1.1 * u, 0.9 * u,
            0.002, -0.001, 0.001))
        if made < hydrogens and element == "C":
            made += 1
            direction = rng.normal(size=3)
            direction *= 0.96 / np.linalg.norm(direction)
            lines += ["AFIX 3", "H%d 2 %.5f %.5f %.5f 11.0 -1.2" % (made, *(x + unit_cell.fractionalize(tuple(direction)))),
                      "AFIX 0"]
    text = "\n".join(lines + ["HKLF 4", "END"]) + "\n"
    structure = build.build(text).xray_structure
    fc = structure.structure_factors(d_min=d_min, anomalous_flag=True, algorithm="direct").f_calc()
    intensity = np.abs(fc.data().as_numpy_array()) ** 2
    intensity *= 5000 / intensity.max()
    sigma = 0.02 * intensity + 1.0
    observed = intensity + sigma * rng.normal(size=len(sigma))
    hkl = "".join("%4d%4d%4d%8.2f%8.2f\n" % (*h, i, s) for h, i, s in zip(fc.indices(), observed, sigma))
    return text, hkl + "   0   0   0    0.00    0.00\n"


# every occupancy refined by free variables: (the form, the seed of the structure, its riding H atoms, d_min).  With the
# products of the rounded rows and the cross term of the exact ones, the smallest relative eigenvalue of the matrix was 0.5 to
# 0.8 (the first four), and for the last two no solution came (the matrix was not positive definite) and the full matrix was
# solved
SYNTHETIC = [("two", 3, 0, 0.9), ("two", 4, 0, 0.9), ("one", 8, 1, 0.9), ("two", 16, 0, 1.2), ("two", 18, 0, 1.2)]


def refine(directory, text, hkl, threads=1):
    directory.mkdir(parents=True, exist_ok=True)
    (directory / "t.ins").write_text(text, encoding="latin-1")
    (directory / "t.hkl").write_text(hkl, encoding="latin-1")
    old = os.getcwd()
    os.chdir(directory)
    try:
        stream = io.StringIO()
        workers = fork_blocks.SETTINGS.workers
        result = job.refine_files("t.ins", "t.hkl", "t.res", strict=True)
        fork_blocks.SETTINGS.workers = workers
    finally:
        os.chdir(old)
    return result


def parameters(refinement):
    """The coordinates, U and occupancies of every atom, one array."""
    out = []
    for s in refinement.model.xray_structure.scatterers():
        out.extend(s.site)
        out.extend(s.u_star if s.flags.use_u_aniso() else (s.u_iso,))
        out.append(s.occupancy)
    return np.array(out)


def su_of(refinement):
    """The su of the same, from the full matrix."""
    covariance = np.asarray(refinement.full_covariance().matrix_packed_u_diagonal())
    xs = refinement.model.xray_structure
    pm = xs.parameter_map()
    out = []
    for i, s in enumerate(xs.scatterers()):
        e = pm[i]
        for first, width in ((e.site, 3), (e.u_aniso, 6) if s.flags.use_u_aniso() else (e.u_iso, 1), (e.occupancy, 1)):
            out.extend([0.0] * width if first < 0 else np.sqrt(np.maximum(covariance[first:first + width], 0.0)))
    return np.array(out)


def system_and_matrix(refinement):
    """The System of the conjugate gradients and the full matrix of the same state of the structure."""
    r = refinement
    r._setup()
    r._set_weighting()
    r.ls.cg = cg.Solver(r.damping, r._bonded_pairs)
    r.ls.build_up()
    system, rhs = r.ls.cg_system, r.ls.cg_rhs.as_numpy_array().copy()
    assert system is not None
    sums = r.ls.scale_factor(), r.ls.sum_w_yo_sq()
    matrix, full_rhs = full_matrix(r, sums)
    return system, rhs, matrix, full_rhs


def full_matrix(refinement, sums=None):
    """(the matrix, the right-hand side) of L.S. in the same state."""
    r = refinement
    r._setup()
    r._set_weighting()
    r.ls.cg = None
    r.ls.build_up()
    if sums is not None:
        assert (r.ls.scale_factor(), r.ls.sum_w_yo_sq()) == pytest.approx(sums, rel=1e-6)
    matrix = r.ls.normal_matrix_packed_u().matrix_packed_u_as_symmetric().as_numpy_array()
    return np.asarray(matrix), r.ls.opposite_of_gradient().as_numpy_array().copy()


def exact_data_product(system, v):
    """sum g (g . v) over the rows of the data in double, from their float form (the packed rows give it to about 1%)."""
    by_parameter = np.empty(system.p)
    by_parameter[system.layout.order] = v
    total, state = np.zeros(system.p), {}

    def add(rows):
        total[:] += rows.astype(float).T @ (rows.astype(float) @ by_parameter)
    for b in range(system.chunks):
        system.make_packed(b, state, each=add)
    return total[system.layout.order]


def exact_matvec(system, v):
    """The matrix times v from the float rows and the exact cross term (nothing rounded or taken out)."""
    saved = system.data_product, system.cross, system.beta
    system.data_product = lambda u: exact_data_product(system, u)
    system.cross, system.beta = system.matrix_data[4], np.zeros(system.p)
    try:
        return system.matvec(v)
    finally:
        del system.data_product
        system.cross, system.beta = saved[1:]


@pytest.mark.parametrize("name", sorted(STRUCTURES))
def test_the_products_are_those_of_the_full_matrix(name, tmp_path):
    r = refine(tmp_path, *inputs(name, "CGLS 2")).refinement
    system, rhs, matrix, full_rhs = system_and_matrix(r)
    system.damp(0.0007)
    matrix = matrix + 0.0007 * np.diag(np.diag(matrix))
    order = system.layout.order
    assert sorted(order.tolist()) == list(range(len(rhs)))
    scale = np.sqrt(np.diag(matrix))
    np.testing.assert_allclose(rhs / scale, full_rhs / scale, atol=2e-5 * np.max(np.abs(full_rhs / scale)) + 1e-12)
    rng = np.random.default_rng(1)
    for _ in range(3):
        v = rng.normal(size=len(rhs)) / scale
        mine = np.empty(len(rhs))
        mine[order] = exact_matvec(system, v[order])
        expected = matrix @ v
        largest = np.max(np.abs(expected / scale))
        np.testing.assert_allclose(mine / scale, expected / scale, atol=3e-4 * largest)
        # the product that the iterations use, from the rows packed to 8 bits with a scale for each column of each BLOCK rows
        mine[order] = system.matvec(v[order])
        np.testing.assert_allclose(mine / scale, expected / scale, atol=2e-2 * largest)


@pytest.mark.parametrize("form,seed,hydrogens,d_min", SYNTHETIC)
def test_the_matrix_of_the_rounded_rows_is_not_below_the_exact_one(form, seed, hydrogens, d_min, tmp_path):
    """The products are made with the packed rows R~ and the cross term with the scale factor's column with R~^T (sqrt(w) Fc),
    so that the matrix is (k R~ + s h^T)^T (k R~ + s h^T), positive semidefinite, also in the direction that is nearly
    parallel to the scale factor's column, where the rounding of the rows is otherwise as large as what is left (and it is
    taken out of the rows before the rounding)."""
    r = refine(tmp_path, *synthetic(form, seed, hydrogens, d_min=d_min, cycles="L.S. 1")).refinement
    system, _, matrix, _ = system_and_matrix(r)
    system.damp(0.0007)
    order = system.layout.order
    exact = (matrix + 0.0007 * np.diag(np.diag(matrix)))[np.ix_(order, order)]
    mine = np.array([system.matvec(e) for e in np.eye(system.p)])
    factor = np.linalg.inv(np.linalg.cholesky(exact))
    relative = np.linalg.eigvalsh(factor @ ((mine + mine.T) / 2) @ factor.T)
    assert relative[0] > 0.9, relative[0]


@pytest.mark.parametrize("form,seed,hydrogens,d_min", SYNTHETIC)
def test_occupancies_by_free_variables_end_where_ls_ends(form, seed, hydrogens, d_min, tmp_path):
    least = refine(tmp_path / "ls", *synthetic(form, seed, hydrogens, d_min=d_min, cycles="L.S. 8"))
    conjugate = refine(tmp_path / "cgls", *synthetic(form, seed, hydrogens, d_min=d_min, cycles="CGLS 8"))
    assert [c.cg_iterations is not None for c in conjugate.cycles] == [True] * 8
    if form == "one":
        same_end(least, conjugate)
        return
    # (with two free variables that together scale every |F|, the data do not tell them from the scale factor: only the
    # products with its square root are determined, and only the damping holds the rest)
    def determined(result):
        r = result.refinement
        out = parameters(r).reshape(len(r.model.xray_structure.scatterers()), -1)
        out[:, -1] *= np.sqrt(r.scale)          # (the occupancy, last of each atom)
        return out.ravel()
    su = su_of(least.refinement)
    off = np.abs(determined(conjugate) - determined(least)) / np.where(su > 0, su, np.inf)
    assert np.all(su > 0) and off.max() < 0.05, off.max()


@pytest.mark.parametrize("name", sorted(STRUCTURES))
def test_cgls_ends_where_ls_ends(name, tmp_path):
    least = refine(tmp_path / "ls", *inputs(name, "L.S. 20"))
    conjugate = refine(tmp_path / "cgls", *inputs(name, "CGLS 20"))
    assert all(c.cg_iterations is None for c in least.cycles)
    assert [c.cg_iterations > 0 for c in conjugate.cycles] == [True] * 20
    same_end(least, conjugate)
    assert conjugate.cycles[-1].stats.wr2 == pytest.approx(least.cycles[-1].stats.wr2, abs=5e-5)


def same_end(least, conjugate, limit=0.05, cycles=None):
    """The parameters of the two runs are within `limit` su of each other (the su of the L.S. run's full matrix), OSF, BASF and
    EXTI too."""
    a, b = parameters(least.refinement), parameters(conjugate.refinement)
    su = su_of(least.refinement)
    off = np.abs(b - a) / np.where(su > 0, su, np.inf)
    assert off.max() < limit, off.max()
    assert np.max(np.abs((b - a)[su == 0]), initial=0.0) < 2e-5      # (the riding atoms follow their pivots)
    r, s = least.refinement, conjugate.refinement
    assert s.scale == pytest.approx(r.scale, rel=2e-5)
    assert [c.value for c in s.basf_fractions] == pytest.approx([c.value for c in r.basf_fractions], abs=2e-5)
    if r.extinction is not None:
        assert s.extinction.value == pytest.approx(r.extinction.value, rel=2e-3, abs=2e-7)


def every_atom_fixed(text):
    """`text` without H atoms, AFIX and restraints, with every coordinate and U of the other atoms fixed (10 added to each)."""
    head, rest = text.split("\nFVAR", 1)
    fvar, rest = rest.split("\n", 1)
    body, tail = rest.split("\nHKLF", 1)
    head = re.sub(r"(?m)^(SADI|SIMU|DELU|DFIX|ISOR|RIGU|FLAT|EADP)\b.*\n", "", head)
    lines = []
    for line in body.replace("=\n", " ").splitlines():
        words = line.split()
        if len(words) < 6 or not words[1].isdigit():
            if words[:1] != ["AFIX"]:
                lines.append(line)
            continue
        if words[0].upper().startswith("H"):
            continue
        fixed = ["%.6f" % (float(v) + (10 if float(v) >= 0 else -10)) for v in words[2:5]]
        u = ["%.5f" % (float(v) + (10 if float(v) >= 0 else -10)) for v in words[6:]]
        lines.append(" ".join(words[:2] + fixed + [words[5]] + u[:2]) + (" =\n    " + " ".join(u[2:]) if len(u) > 2 else ""))
    return "%s\nFVAR%s\n%s\nHKLF%s" % (head, fvar.split()[0].join((" ", "")), "\n".join(lines), tail)


@pytest.mark.parametrize("name,more", [("2243787", ["EXTI 0.001"]), ("2023013", [])])
def test_no_parameter_of_an_atom_is_refined(name, more, tmp_path):
    """OSF with EXTI, or with the BASF of a twin, only: the conjugate gradients of one or two parameters."""
    least_text, hkl = inputs(name, "L.S. 4", more)
    text, _ = inputs(name, "CGLS 4", more)
    least = refine(tmp_path / "ls", every_atom_fixed(least_text), hkl)
    conjugate = refine(tmp_path / "cgls", every_atom_fixed(text), hkl)
    assert conjugate.refinement.n_parameters <= 3
    assert all(c.cg_iterations is not None for c in conjugate.cycles)
    same_end(least, conjugate)


@pytest.mark.parametrize("broken", ["curvature", "iterations", "not finite"])
def test_a_solution_that_does_not_come_is_made_with_the_full_matrix(broken, tmp_path, monkeypatch):
    """d.Ad that is not positive, a gradient that does not converge and a sum that is not finite: the cycle is made again with the
    full matrix, and so are the cycles after it; no shift of 0 is taken for a result."""
    least = refine(tmp_path / "ls", *inputs("2023249", "L.S. 4"))
    calls = []
    if broken == "curvature":
        matvec = cg.System.matvec

        def negative(self, v):
            calls.append(1)
            return -matvec(self, v)
        monkeypatch.setattr(cg.System, "matvec", negative)
    elif broken == "iterations":
        solve = cg.System.solve

        def counted(self, *args):
            calls.append(1)
            return solve(self, *args)
        monkeypatch.setattr(cg.System, "solve", counted)
        monkeypatch.setattr(cg, "MAX_ITERATIONS", 2)
    else:
        make = cg.System.make_packed

        def overflow(self, b, state, yo=None, yc=None, squares=None, each=None, cross=None):
            calls.append(1)
            out = make(self, b, state, yo, yc, squares, each, cross)
            if squares is not None:
                squares[0] = np.inf
            return out
        monkeypatch.setattr(cg.System, "make_packed", overflow)
    conjugate = refine(tmp_path / "cgls", *inputs("2023249", "CGLS 4"))
    assert calls and conjugate.refinement._cg.off and conjugate.refinement._cg.blocks is None
    assert all(c.cg_iterations is None for c in conjugate.cycles)
    same_end(least, conjugate, limit=0.01)


@pytest.mark.parametrize("broken,why", [
    ("iterations", "no solution by conjugate gradients: not solved in 2 iterations"),
    ("not finite", "the sums of the rows are not finite in single precision")])
def test_the_full_matrix_in_place_of_cgls_is_one_warning(broken, why, tmp_path, monkeypatch):
    text, hkl = inputs("2023249", "CGLS 3")
    if broken == "iterations":
        monkeypatch.setattr(cg, "MAX_ITERATIONS", 2)
    else:
        make = cg.System.make_packed

        def overflow(self, b, state, yo=None, yc=None, squares=None, each=None, cross=None):
            out = make(self, b, state, yo, yc, squares, each, cross)
            if cross is not None:
                cross[0] = np.inf
            return out
        monkeypatch.setattr(cg.System, "make_packed", overflow)
    (tmp_path / "t.ins").write_text(text, encoding="latin-1")
    (tmp_path / "t.hkl").write_text(hkl, encoding="latin-1")
    monkeypatch.chdir(tmp_path)
    stream = io.StringIO()
    workers = fork_blocks.SETTINGS.workers
    assert job.run("t", stream=stream) == 0
    fork_blocks.SETTINGS.workers = workers
    line = "** Warning: CGLS: the full matrix is solved from cycle 1 on (%s) **" % why
    for output in (stream.getvalue(), (tmp_path / "t.lst").read_text(encoding="latin-1")):
        assert output.count("the full matrix is solved from cycle") == 1
        assert line in [" ".join(text.split()) for text in output.splitlines()]


def test_damp_below_0_7_solves_the_full_matrix_in_double(tmp_path):
    """D-154: DAMP below 0.7 is refined in double precision, for CGLS too."""
    least = refine(tmp_path / "ls", *inputs("2023249", "L.S. 3", ["DAMP 0.1"]))
    conjugate = refine(tmp_path / "cgls", *inputs("2023249", "CGLS 3", ["DAMP 0.1"]))
    assert all(c.cg_iterations is None for c in conjugate.cycles)
    assert not conjugate.refinement.ls.built_single
    np.testing.assert_array_equal(parameters(least.refinement), parameters(conjugate.refinement))


def perturbed(text, shift, factor, seed=1):
    """`text` with a normal shift of standard deviation `shift` (in fractions of the cell) on the coordinates of the atoms that are
    not H, and their U multiplied by `factor`."""
    rng = np.random.default_rng(seed)
    head, rest = text.split("\nFVAR", 1)
    fvar, rest = rest.split("\n", 1)
    body, tail = rest.split("\nHKLF", 1)
    lines = []
    for line in body.replace("=\n", " ").splitlines():
        words = line.split()
        if len(words) >= 7 and words[1].isdigit() and not words[0].upper().startswith("H"):
            words[2:5] = ["%.6f" % (float(v) + rng.normal(0, shift)) if abs(float(v)) < 5 else v for v in words[2:5]]
            words[6:] = ["%.5f" % (float(v) * factor) if 0 < float(v) < 5 else v for v in words[6:]]
            line = " ".join(words[:8]) + (" =\n    " + " ".join(words[8:]) if len(words) > 8 else "")
        lines.append(line)
    return "%s\nFVAR%s\n%s\nHKLF%s" % (head, " " + fvar.strip(), "\n".join(lines), tail)


@pytest.mark.parametrize("name,more,shift,factor", [("2023249", [], 0.002, 1.3), ("2023082", ["DAMP 0.7 3"], 0.0005, 1.05)])
def test_from_a_perturbed_start_cgls_and_ls_end_at_the_same_place(name, more, shift, factor, tmp_path):
    """Coordinates and U off at the start; the second input has restraints and a limit of the shifts (DAMP's second number) that
    holds in the first cycles."""
    least_text, hkl = inputs(name, "L.S. 24", more)
    text, _ = inputs(name, "CGLS 24", more)
    least = refine(tmp_path / "ls", perturbed(least_text, shift, factor), hkl)
    conjugate = refine(tmp_path / "cgls", perturbed(text, shift, factor), hkl)
    assert all(c.cg_iterations > 0 for c in conjugate.cycles)
    if more:
        assert least.cycles[0].max_shift_over_su > 3             # (the shifts of the first cycle are limited)
    same_end(least, conjugate)


def split_oxygen(text):
    """O1A of 2023249 as two atoms of half its occupancy at the same place, tied by EXYZ and EADP."""
    text, count = re.subn(r"(?m)^O1A( +\d+ +\S+ +\S+ +\S+ +)11\.00000(.*=\n.*)$",
                          r"O1A\g<1>10.50000\2\nO1B\g<1>10.50000\2\nEXYZ O1A O1B\nEADP O1A O1B", text)
    assert count == 1
    return text


def test_exyz_and_eadp(tmp_path):
    least_text, hkl = inputs("2023249", "L.S. 6")
    text, _ = inputs("2023249", "CGLS 6")
    least = refine(tmp_path / "ls", split_oxygen(least_text), hkl)
    conjugate = refine(tmp_path / "cgls", split_oxygen(text), hkl)
    assert all(c.cg_iterations > 0 for c in conjugate.cycles)
    same_end(least, conjugate)


def test_afix_6(tmp_path):
    """A rigid group (2023025's AFIX 66 as AFIX 6): its parameters move many atoms."""
    least_text, hkl = inputs("2023025", "L.S. 6")
    text, _ = inputs("2023025", "CGLS 6")
    least_text, count = re.subn(r"(?m)^AFIX +66\b", "AFIX 6", least_text)
    text = re.sub(r"(?m)^AFIX +66\b", "AFIX 6", text)
    assert count
    least = refine(tmp_path / "ls", least_text, hkl)
    conjugate = refine(tmp_path / "cgls", text, hkl)
    assert all(c.cg_iterations > 0 for c in conjugate.cycles)
    same_end(least, conjugate)


def test_a_right_hand_side_of_0_gives_a_shift_of_0(tmp_path):
    r = refine(tmp_path, *inputs("2023249", "CGLS 1")).refinement
    system, rhs, _, _ = system_and_matrix(r)
    system.damp(0.0007)
    assert not system.solve(np.zeros(len(rhs)), 1.0).any() and system.iterations == 0


def test_blocks_made_with_columns_of_zeros_are_made_again(tmp_path):
    """FVAR k 0.0: the occupancies of the atoms with 21.0 are 0 at the start, and so are the columns of their coordinates and U
    in the first cycle; the blocks of the preconditioner of that cycle are not those of the cycles after it."""
    text, hkl = synthetic("part", 1, cycles="CGLS 20")
    least_text = text.replace("CGLS 20", "L.S. 20")
    start = [t.replace("FVAR 1.0 0.7", "FVAR 1.0 0.0") for t in (least_text, text)]
    assert start[1] != text
    least = refine(tmp_path / "ls", start[0], hkl)
    conjugate = refine(tmp_path / "cgls", start[1], hkl)
    assert all(c.cg_iterations is not None for c in conjugate.cycles)
    assert np.all(conjugate.refinement._cg.blocks[1] > 0)         # (the squares of the columns when the blocks were made)
    same_end(least, conjugate)


def test_blocks_from_a_sample_of_the_rows_end_at_the_same_place(tmp_path, monkeypatch):
    """With more reflections than cg.SAMPLE the blocks of the preconditioner are made from some of the chunks."""
    least = refine(tmp_path / "ls", *inputs("2023249", "L.S. 20"))
    monkeypatch.setattr(cg, "SAMPLE", 1000)
    called = []
    scaled = cg.scaled_blocks
    monkeypatch.setattr(cg, "scaled_blocks", lambda *a: called.append(1) or scaled(*a))
    conjugate = refine(tmp_path / "cgls", *inputs("2023249", "CGLS 20"))
    assert called
    same_end(least, conjugate)


def test_a_column_that_the_sample_of_the_rows_does_not_have_gets_its_square():
    blocks = [np.array([[4.0, 0.0], [0.0, 0.0]]), np.array([[1.0]])]
    out = cg.scaled_blocks([0, 2, 3], blocks, np.array([16.0, 9.0, 25.0]))
    np.testing.assert_allclose(out[0], [[16.0, 0.0], [0.0, 9.0]])
    np.testing.assert_allclose(out[1], [[25.0]])


def test_the_result_does_not_depend_on_the_threads(tmp_path):
    text, hkl = inputs("2023249", "CGLS 3")
    results = []
    for threads in (1, 4):
        directory = tmp_path / str(threads)
        directory.mkdir()
        (directory / "t.ins").write_text(text, encoding="latin-1")
        (directory / "t.hkl").write_text(hkl, encoding="latin-1")
        old = os.getcwd()
        os.chdir(directory)
        try:
            assert job.run("t", threads=threads, stream=io.StringIO(), flags={"t": threads}) == 0
        finally:
            os.chdir(old)
        lines = (directory / "t.res").read_text(encoding="latin-1").splitlines()
        results.append([line for line in lines if not line.startswith(("REM", "    created by takanawa"))])
        results.append([line for line in (directory / "t.lst").read_text(encoding="latin-1").splitlines()
                        if "Iterations" in line])
    assert results[0] == results[2] and results[1] == results[3] and len(results[1]) == 3


def test_the_arrays_of_the_sampled_rows_are_as_many_as_their_memory_takes(tmp_path, monkeypatch):
    """With many threads the rows of the sampled chunks are held for SAMPLERS chunks at once, or as SAMPLE_WORK bytes take; the
    result is that of one thread."""
    r = refine(tmp_path, *synthetic("part", 1, cycles="CGLS 1")).refinement
    blocks, used = [], []
    in_clusters = cg.System.in_clusters

    def counted(self, rows, arrays):
        used.append(id(arrays))
        return in_clusters(self, rows, arrays)
    monkeypatch.setattr(cg.System, "in_clusters", counted)
    monkeypatch.setattr(cg, "MIN_CHUNK", 64)
    monkeypatch.setattr(cg, "SAMPLE_WORK", 0)
    workers = fork_blocks.SETTINGS.workers
    try:
        for threads, samplers in ((1, 6), (8, 2)):
            monkeypatch.setattr(cg, "SAMPLERS", samplers)
            fork_blocks.configure(threads)
            used.clear()
            r._setup()
            r._set_weighting()
            r.ls.cg = cg.Solver(r.damping, r._bonded_pairs)
            r.ls.build_up()
            blocks.append(r.ls.cg_system.data_blocks)
            assert len(used) == r.ls.cg_system.chunks > 8 and len(set(used)) <= (1 if threads == 1 else samplers)
    finally:
        fork_blocks.configure(workers)
    for one, many in zip(*blocks):
        np.testing.assert_array_equal(one, many)


def test_the_rows_that_fit_are_kept_when_they_were_not_made_for_the_iterations(tmp_path):
    """After a card failed, the host has no rows: the first product keeps those that the memory holds."""
    r = refine(tmp_path, *inputs("2023249", "CGLS 1")).refinement
    r._setup()
    r._set_weighting()
    r.ls.cg = cg.Solver(r.damping, r._bonded_pairs)
    r.ls.build_up()
    system = r.ls.cg_system
    v = np.ones(system.p)
    system.damp(0.0007)
    first = system.matvec(v)
    stored = list(system.stored)
    system.stored = [None] * system.chunks
    system.kept = system.chunks - 1
    np.testing.assert_array_equal(system.matvec(v), first)
    assert [part is not None for part in system.stored] == [True] * (system.chunks - 1) + [False]
    np.testing.assert_array_equal(system.stored[0][0], stored[0][0])


def test_rows_beyond_the_memory_are_made_again_in_each_iteration(tmp_path, monkeypatch):
    kept = refine(tmp_path / "kept", *inputs("2023249", "CGLS 3"))
    monkeypatch.setattr(fork_blocks, "memory_limit", lambda: 1e5)       # (room for no chunk of 256 reflections x 515)
    made = refine(tmp_path / "made", *inputs("2023249", "CGLS 3"))
    np.testing.assert_array_equal(parameters(kept.refinement), parameters(made.refinement))
    assert [c.cg_iterations for c in kept.cycles] == [c.cg_iterations for c in made.cycles]
    assert made.cycles[0].cg_memory < kept.cycles[0].cg_memory / 4


def test_the_clusters_are_of_bonded_atoms_and_hold_every_parameter():
    # 6 atoms in a chain with 3 parameters each, one parameter of no atom (EXTI) and one that moves many atoms
    owner = np.array([0, 0, 0, 1, 1, 1, 2, 2, 2, 3, 3, 3, 4, 4, 4, 5, 5, 5, -1, 2])
    spread = np.array([1] * 18 + [0, 50])
    bonds = [(i, i + 1) for i in range(5)]
    layout = cg.make_layout(owner, spread, bonds, 6, cluster=7)
    assert sorted(layout.order.tolist()) == list(range(20))
    assert layout.edges == [0, 2, 8, 14, 20]
    assert layout.order[:2].tolist() == [18, 19]
    assert [sorted(set(owner[layout.order[a:z]].tolist())) for a, z in zip(layout.edges[1:], layout.edges[2:])] == [
        [0, 1], [2, 3], [4, 5]]
    np.testing.assert_array_equal(layout.order[layout.place], np.arange(20))


needs_gpu = pytest.mark.skipif(gpu.unavailable() is not None, reason="no usable NVIDIA GPU: %s" % gpu.unavailable())


@pytest.fixture(params=["eager", "lazy"])
def fake_card(request, monkeypatch):
    """The fake driver with the kernels of the rows and of the conjugate gradients, taken whatever the size of the structure:
    eager (the work is done when it is queued) or lazy (when the host waits for it)."""
    lazy = request.param == "lazy"
    gpu.cancel_start()
    gpu.release()
    monkeypatch.delenv("TAKANAWA_DOUBLE", raising=False)
    monkeypatch.setattr(gpu, "PLAN", gpu.Plan())
    driver = gpu_fake.install(monkeypatch, gpu_fake.FakeDriver(rows=True, cg=True, lazy=lazy, delay_pageable=lazy))
    monkeypatch.setenv("TAKANAWA_GPU", "always")
    yield driver
    gpu_fake.close(driver)
    assert not driver.violations
    gpu.enable()


def run_on(directory, text, hkl, gpu_flag):
    """(.res without its clocks, .lst) of a CGLS run on the CPU or on the card."""
    directory.mkdir(parents=True, exist_ok=True)
    (directory / "t.ins").write_text(text, encoding="latin-1")
    (directory / "t.hkl").write_text(hkl, encoding="latin-1")
    old = os.getcwd()
    os.chdir(directory)
    try:
        assert job.run("t", threads=2, stream=io.StringIO(), flags={"gpu": True} if gpu_flag else {}) == 0
    finally:
        os.chdir(old)
    result = (directory / "t.res").read_text(encoding="latin-1")
    return result, (directory / "t.lst").read_text(encoding="latin-1")


def atom_numbers(res):
    """The numbers of the atom lines of a .res, and of its EXTI, BASF and FVAR."""
    lines = res.split("\nFVAR", 1)[1].split("\nHKLF", 1)[0].replace("=\n", " ").splitlines()[1:]
    others = [float(word) for line in res.splitlines() if line.split()[:1] in (["EXTI"], ["BASF"], ["FVAR"])
              for word in line.split()[1:]]
    return np.array(others + [float(word) for line in lines for word in line.split()[2:]
                              if re.fullmatch(r"[A-Z][A-Za-z0-9'\"]*", line.split()[0]) and re.fullmatch(r"-?\d+\.\d+", word)])


def cpu_and_card(tmp_path, monkeypatch, name, cycles=4):
    """(.res, .lst) of CGLS on the CPU and on the card of the fixture."""
    text, hkl = inputs(name, "CGLS %d" % cycles)
    monkeypatch.delenv("TAKANAWA_GPU")
    cpu = run_on(tmp_path / "cpu", text, hkl, False)
    monkeypatch.setenv("TAKANAWA_GPU", "always")
    return cpu, run_on(tmp_path / "gpu", text, hkl, True)


@pytest.mark.parametrize("name", ["2023249", "2023013"])
def test_the_fake_card_ends_where_the_cpu_ends(fake_card, name, tmp_path, monkeypatch):
    (cpu, _), (card, lst) = cpu_and_card(tmp_path, monkeypatch, name)
    assert lst.count("(conjugate gradients of CGLS)") == 1 and "the GPU failed" not in lst
    np.testing.assert_allclose(atom_numbers(card), atom_numbers(cpu), atol=2e-5)


@pytest.mark.parametrize("form,seed,hydrogens,d_min", SYNTHETIC[:1] + SYNTHETIC[-1:])
@pytest.mark.parametrize("fails", [False, True], ids=["card", "card fails"])
def test_the_matrix_of_the_cards_rows_is_not_below_the_exact_one(fake_card, fails, form, seed, hydrogens, d_min, tmp_path,
                                                                 monkeypatch):
    """The cross term is made from the card's 16-bit rows, and from the host's 8-bit rows where the card fails in the first
    product."""
    monkeypatch.delenv("TAKANAWA_GPU")
    r = refine(tmp_path, *synthetic(form, seed, hydrogens, d_min=d_min, cycles="L.S. 1")).refinement
    matrix, _ = full_matrix(r)
    monkeypatch.setenv("TAKANAWA_GPU", "always")
    r._setup()
    r._set_weighting()
    r.ls.cg = cg.Solver(r.damping, r._bonded_pairs)
    r.ls.build_up()         # (after the CPU's matrix: another build on the card would give the rows of this one back)
    system = r.ls.cg_system
    assert isinstance(system, gpu_cg.CardSystem) and system.card is not None
    if fails:
        def broken(self, v):
            raise gpu.GpuError("made to fail")
        monkeypatch.setattr(gpu_cg.CardSystem, "_card_product", broken)
    system.damp(0.0007)
    order = system.layout.order
    exact = (matrix + 0.0007 * np.diag(np.diag(matrix)))[np.ix_(order, order)]
    mine = np.array([system.matvec(e) for e in np.eye(system.p)])
    assert (system.card is None) == fails
    factor = np.linalg.inv(np.linalg.cholesky(exact))
    relative = np.linalg.eigvalsh(factor @ ((mine + mine.T) / 2) @ factor.T)
    assert relative[0] > 0.9, relative[0]


def test_the_sample_of_the_cards_rows_is_no_more_than_its_bytes(fake_card, tmp_path, monkeypatch):
    seen = []
    make = gpu_cg._blocks_from_sample
    monkeypatch.setattr(gpu_cg, "_blocks_from_sample", lambda system, sampled, workers: seen.append(
        (system.p, sum(len(part) for part in sampled), sum(part.nbytes for part in sampled))) or make(system, sampled, workers))
    monkeypatch.setattr(gpu_cg, "SAMPLE_BYTES", 2 ** 19)
    cpu_and_card(tmp_path, monkeypatch, "2023249", cycles=1)
    (p, rows, nbytes), = seen
    assert p > 500 and 0 < rows <= 2 ** 19 // (4 * p) and nbytes <= 2 ** 19


@pytest.mark.filterwarnings("ignore:invalid value encountered in multiply")          # (the infinity of the sample, times 0)
def test_a_sample_of_the_cards_rows_that_is_not_finite_leaves_cgls_to_the_full_matrix(fake_card, tmp_path, monkeypatch):
    solvers = []
    make = gpu_cg._blocks_from_sample

    def spoiled(system, sampled, workers):
        sampled[0][0, 0] = np.inf
        solvers.append(system.solver)
        make(system, sampled, workers)
    monkeypatch.setattr(gpu_cg, "_blocks_from_sample", spoiled)
    (cpu, _), (card, lst) = cpu_and_card(tmp_path, monkeypatch, "2023249")
    assert len(solvers) == 1 and solvers[0].off and solvers[0].blocks is None
    assert "the full matrix is solved from cycle 1 on (the sums of the rows are not finite in single precision)" in lst
    np.testing.assert_allclose(atom_numbers(card), atom_numbers(cpu), atol=2e-4)


def test_an_interrupt_in_the_sums_of_the_card_waits_for_its_work(fake_card, tmp_path, monkeypatch):
    """`_cg_sums`: what is not the card's failure waits for what is queued (Rows.abandon) before it goes on."""
    waited = []
    abandon = gpu_rows.Rows.abandon
    monkeypatch.setattr(gpu_rows.Rows, "abandon", lambda self: waited.append(1) or abandon(self))

    def interrupted(*arguments):
        raise KeyboardInterrupt
    monkeypatch.setattr(gpu_cg.CardSystem, "_pack", interrupted)
    text, hkl = inputs("2023249", "CGLS 2")
    with pytest.raises(KeyboardInterrupt):
        refine(tmp_path, text, hkl)
    assert waited == [1]


@needs_gpu
@pytest.mark.parametrize("name", ["2023249", "2023478", "2023013"])
def test_the_card_ends_where_the_cpu_ends(name, tmp_path, monkeypatch):
    monkeypatch.setenv("TAKANAWA_GPU", "always")
    text, hkl = inputs(name, "CGLS 6")
    monkeypatch.delenv("TAKANAWA_GPU")
    cpu, _ = run_on(tmp_path / "cpu", text, hkl, False)
    monkeypatch.setenv("TAKANAWA_GPU", "always")
    card, lst = run_on(tmp_path / "gpu", text, hkl, True)
    assert lst.count("(conjugate gradients of CGLS)") == 1
    np.testing.assert_allclose(atom_numbers(card), atom_numbers(cpu), atol=2e-5)


@needs_gpu
def test_a_card_that_fails_in_a_product_leaves_the_rest_to_the_cpu(tmp_path, monkeypatch):
    text, hkl = inputs("2023249", "CGLS 3")
    cpu, _ = run_on(tmp_path / "cpu", text, hkl, False)
    monkeypatch.setenv("TAKANAWA_GPU", "always")
    calls = []

    def broken(self, v):
        calls.append(1)
        raise gpu.GpuError("made to fail")
    monkeypatch.setattr(gpu_cg.CardSystem, "_card_product", broken)
    card, lst = run_on(tmp_path / "gpu", text, hkl, True)
    gpu.release()
    assert len(calls) == 1 and "the GPU failed in the conjugate gradients (made to fail)" in lst
    np.testing.assert_allclose(atom_numbers(card), atom_numbers(cpu), atol=2e-5)
