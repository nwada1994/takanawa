"""Measurements with sin(theta) > 1 at the wavelength of CELL, and HKLF transformed indices out of range, against shelxl
(issue #11, D-174, docs/findings/hklf-matrix.md).  Synthetic data (P2(1)/c, four atoms, Cu radiation, indices past the
limit), with R_free, OMIT, SHEL, ABIN, HKLF 5 and a matrix:

    env/bin/python -m pytest tests/shelxl/test_sin_theta_compare.py
"""

import io
import re

import numpy as np
import pytest
from cctbx import crystal, miller, xray
from cctbx.array_family import flex

from takanawa import job, reflections
from takanawa.dev import shelxl

from test_hklf_matrix_compare import fcf_indices, reflection_section, run_both

pytestmark = [pytest.mark.shelxl, pytest.mark.skipif(shelxl.find() is None, reason="shelxl not installed")]

CELL = (8.0, 9.5, 11.0, 90.0, 103.0, 90.0)
CU = 1.5418
ATOMS = [("S1", 2, "S", 0.123, 0.217, 0.311, 0.03), ("C1", 1, "C", 0.371, 0.412, 0.166, 0.04),
         ("C2", 1, "C", 0.681, 0.097, 0.274, 0.04), ("O1", 3, "O", 0.246, 0.754, 0.091, 0.05)]
# (given, so that compare does not learn them from SHELXL's CIF, which is broken for atoms without bonds)
DISP = ["DISP C 0.0181 0.0091 4.6", "DISP S 0.3331 0.5567 89", "DISP O 0.0492 0.0322 11.5"]
POOL = [(h, k, l) for h in range(-12, 13) for k in range(0, 6) for l in range(-14, 15) if (h, k, l) != (0, 0, 0)]


def ins_text(hklf="HKLF 4", ls="L.S. 10", extra=(), wavelength=CU, cell=CELL):
    lines = ["TITL t", "CELL %r %r %r %r %r %r %r" % ((wavelength,) + cell), "ZERR 4 0.001 0.001 0.001 0 0.01 0",
             "LATT 1", "SYMM -X, 0.5+Y, 0.5-Z", "SFAC C S O", *DISP, "UNIT 8 4 4", ls, *extra, "WGHT 0.05", "FVAR 1.0"]
    lines += ["%s %d %g %g %g 11.0 %g" % (name, number, x, y, z, u) for name, number, _, x, y, z, u in ATOMS]
    return "\n".join(lines + [hklf, "END"]) + "\n"


def fc_squared(indices):
    cs = crystal.symmetry(unit_cell=CELL, space_group_symbol="P 1 21/c 1")
    structure = xray.structure(crystal_symmetry=cs)
    for n, (_, _, element, x, y, z, u) in enumerate(ATOMS):
        structure.add_scatterer(xray.scatterer(element + str(n), site=(x, y, z), u=u, scattering_type=element))
    structure.scattering_type_registry(table="it1992")
    ms = miller.set(cs, flex.miller_index([tuple(h) for h in indices]), anomalous_flag=True)
    return np.abs(ms.structure_factors_from_scatterers(structure, algorithm="direct").f_calc().data().as_numpy_array()) ** 2


def beyond(h):
    return bool(reflections.beyond_limit(np.array([h]), CELL, CU)[0])


def data(indices=POOL, seed=1):
    """(Fo^2, sigma) of the indices, on the scale of the model, with noise."""
    values = fc_squared(indices)
    sigmas = 0.1 + 0.02 * values
    return values + np.random.RandomState(seed).normal(size=len(indices)) * sigmas, sigmas


def hkl_text(rows):
    """rows: (index, Fo^2, sigma[, batch])."""
    lines = ["%4d%4d%4d%8.2f%8.2f" % (*row[0], row[1], row[2]) + ("%4d" % row[3] if len(row) > 3 else "") for row in rows]
    return "\n".join(lines + ["   0   0   0    0.00    0.00   0"]) + "\n"


def plain_rows():
    values, sigmas = data()
    return list(zip(POOL, values, sigmas))


def cif_items(read):
    tags = ("_diffrn_reflns_number", "_diffrn_reflns_limit_h_max", "_diffrn_reflns_limit_l_max", "_diffrn_reflns_theta_max",
            "_diffrn_reflns_theta_min", "_diffrn_measured_fraction_theta_max", "_reflns_number_total")
    value = lambda program, tag: re.search(r"(?m)^%s\s+(\S+)" % tag, read(program, ".cif")).group(1)
    return [(tag, value("shelxl", tag)) for tag in tags], [(tag, value("takanawa", tag)) for tag in tags]


def check_the_count(read, n):
    assert "%8d  Reflections with sin(theta) > 1 rejected" % n in read("shelxl", ".lst")
    assert "%8d  Reflections with sin(theta) > 1 rejected" % n in read("takanawa", ".lst")


def test_without_a_matrix(tmp_path):
    rows = plain_rows()
    n = int(sum(beyond(h) for h in POOL))
    read = run_both(ins_text(extra=("MORE 3", "ACTA", "LIST 4")), hkl_text(rows), tmp_path)
    check_the_count(read, n)
    theirs, ours = cif_items(read)
    assert ours == theirs


def test_a_long_wavelength(tmp_path):
    # 1.8 A, with (20 1 3) in the file
    indices = POOL + [(20, 1, 3)]
    values, sigmas = data(indices)
    n = int(reflections.beyond_limit(np.array(indices), CELL, 1.8).sum())
    read = run_both(ins_text(wavelength=1.8, extra=("MORE 3", "LIST 4")), hkl_text(list(zip(indices, values, sigmas))),
                    tmp_path)
    check_the_count(read, n)


def test_r_free_omit_and_shel(tmp_path):
    extra = ("MORE 3", "LIST 4", "SHEL 10 0.79", "OMIT -2 140", "OMIT -12 0 0", "OMIT 1 2 3")
    read = run_both(ins_text(ls="L.S. 10 -10", extra=extra), hkl_text(plain_rows()), tmp_path)
    free = lambda program: [line for line in read(program, ".lst").splitlines() if "R1(Free)" in line]
    assert free("takanawa") == free("shelxl") and free("shelxl")


def test_r_free_by_batch_numbers(tmp_path):
    rows = [(h, i, s, -1 if n % 7 == 0 else 1) for n, (h, i, s) in enumerate(plain_rows())]
    run_both(ins_text(ls="L.S. 10 -1", extra=("MORE 3", "LIST 4")), hkl_text(rows), tmp_path)


def test_abin_asks_nothing_for_them(tmp_path):
    rng = np.random.RandomState(5)
    fab = "".join("%4d%4d%4d %9.4f %9.4f\n" % (*h, *rng.normal(0, 0.5, 2)) for h in POOL if not beyond(h))
    run_both(ins_text(extra=("MORE 3", "LIST 4", "ABIN")), hkl_text(plain_rows()), tmp_path, fab=fab + "0 0 0 0 0\n")


# ---- HKLF 5 ----------------------------------------------------------------------------------------------------------

def twin(h):
    return (-h[0], -h[1], h[2] + h[0])


def absent(h):
    return (h[1] == 0 and h[2] % 2) or (h[0] == 0 and h[2] == 0 and h[1] % 2)


def hklf5_rows(kinds=("observation", "component", "both", "two"), tail=()):
    """Groups of a second domain: the component with batch -2 and the observation with batch 1, 0.7 F^2(h) + 0.3 F^2(h'),
    and between them groups with lines beyond the limit (of `kinds`); `tail` lines at the end."""
    pool = [(h, k, l) for h in range(-6, 7) for k in range(0, 7) for l in range(-8, 9)]
    inside = [h for h in pool if h != (0, 0, 0) and not absent(h) and not absent(twin(h)) and not beyond(h)
              and not beyond(twin(h))]
    np.random.RandomState(3).shuffle(inside)
    far = [(12, 1, 3), (-11, 2, 6), (0, 13, 1), (3, 1, 15), (20, 1, 3), (-13, 0, 4)]
    assert all(beyond(h) for h in far)
    picked = iter(inside)
    groups = [[(twin(h), -2), (h, 1)] for h in (next(picked) for _ in range(300))]
    for n, kind in enumerate(kinds * 6):
        h, f = next(picked), far[n % len(far)]
        group = {"observation": [(twin(h), -2), (f, 1)], "component": [(f, -2), (h, 1)],
                 "both": [(f, -2), (far[(n + 1) % len(far)], 1)], "two": [(f, -2), (next(picked), -2), (h, 1)]}[kind]
        groups.insert(10 * n + 7, group)
    rng = np.random.RandomState(1)
    rows = []
    for group in groups:
        share = [0.3 if batch < 0 else 0.7 for _, batch in group]
        total = float(sum(a * b for a, b in zip(share, fc_squared([h for h, _ in group]))))
        sigma = 0.1 + 0.02 * total
        rows += [(h, 0.0, 0.0, b) if b < 0 else (h, total + rng.normal() * sigma, sigma, b) for h, b in group]
    return rows + list(tail)


def check_hklf5(tmp_path, rows, hklf="HKLF 5", extra=(), basf=True):
    read = run_both(ins_text(hklf, extra=("MORE 3", "LIST 4", *extra, *(("BASF 0.3",) if basf else ()))),
                    hkl_text(rows), tmp_path)
    for tag in ("_reflns_d_resolution_high",):
        value = lambda program: re.search(r"%s +(\S+)" % tag, read(program, ".fcf")).group(1)
        assert value("takanawa") == value("shelxl"), tag
    return read


@pytest.mark.parametrize("basf", [True, False])
def test_hklf5_lines_beyond(tmp_path, basf):
    check_hklf5(tmp_path, hklf5_rows(), basf=basf)


def test_hklf5_lines_beyond_with_limits(tmp_path):
    check_hklf5(tmp_path, hklf5_rows(), extra=("SHEL 10 0.85", "OMIT -2 140", "OMIT 1 2 3"))


@pytest.mark.parametrize("component", [(2, 1, 2), (-4, 11, -2)])
def test_hklf5_components_left_at_the_end(tmp_path, component):
    # the observation at the end goes; the component in front of it is dropped, but counts for the index range and, the
    # second one (the highest angle), for the resolution of the .fcf
    tail = [(component, 0.0, 0.0, -2), ((20, 1, 3), 5.0, 0.3, 1)]
    read = check_hklf5(tmp_path, hklf5_rows(kinds=(), tail=tail))
    assert "Reflections with sin(theta) > 1 rejected" in read("takanawa", ".lst")


def test_hklf5_components_left_by_omit(tmp_path):
    # the same when OMIT h k l takes the last observation
    tail = [((-4, 11, -2), 0.0, 0.0, -2), ((6, 6, 1), 5.0, 0.3, 1)]
    check_hklf5(tmp_path, hklf5_rows(kinds=(), tail=tail), extra=("OMIT 6 6 1",))


def test_hklf5_components_left_at_the_end_by_a_matrix(tmp_path):
    rows = [((2 * h[0], h[1], h[2]), i, s, b) for h, i, s, b in hklf5_rows(kinds=())]
    rows += [((2, 1, 2), 0.0, 0.0, -2), ((3, 1, 2), 5.0, 0.3, 1)]
    read = check_hklf5(tmp_path, rows, hklf="HKLF 5 1 0.5 0 0 0 1 0 0 0 1")
    assert "non-integral" in read("takanawa", ".lst")


# ---- the limit, and indices out of range -------------------------------------------------------------------------------

def both_listings(tmp_path, ins, rows):
    out = {}
    for program in ("shelxl", "takanawa"):
        d = tmp_path / program
        d.mkdir()
        (d / "a.ins").write_text(ins)
        (d / "a.hkl").write_text(hkl_text(rows))
        if program == "shelxl":
            shelxl.run(d, "a", flags=("-t1",), mem="2g")
        else:
            assert job.run(str(d / "a"), threads=1, stream=io.StringIO()) == 0
        out[program] = (d / "a.lst").read_text(encoding="latin-1"), (d / "a.fcf").read_text(encoding="latin-1")
    return out


def p1_ins(wavelength, cell, hklf="HKLF 4", extra=()):
    lines = ["TITL limit", "CELL %r %r %r %r %r %r %r" % ((wavelength,) + cell), "ZERR 1 0.001 0.001 0.001 0 0 0", "LATT -1",
             "SFAC C", "UNIT 1", "L.S. 0", "LIST 4", *extra, "WGHT 0.1", "FVAR 1.0", "C1 1 10.11 10.23 10.37 11.0 0.05"]
    return "\n".join(lines + [hklf, "END"]) + "\n"


@pytest.mark.parametrize("wavelength, edge, indices", [
    (1.0, 8.0, [(15, 0, 0), (16, 0, 0), (17, 0, 0), (-16, 0, 0), (0, 16, 0), (0, 0, 16), (0, 0, -16), (0, 15, 0)]),
    (2.0, 10.0, [(10, 0, 0), (0, 10, 0), (0, 0, 10), (-10, 0, 0), (9, 0, 0), (11, 0, 0), (6, 8, 0), (8, 6, 0), (0, 6, 8),
                 (-6, 8, 0)]),
])
def test_sin_theta_of_exactly_one(tmp_path, wavelength, edge, indices):
    # (and reflections far inside the limit, so that there are data)
    indices = indices + [(1, 2, 3), (2, 1, 1), (1, 1, 1), (3, 1, 2), (2, 3, 1), (1, 3, 2), (0, 1, 1), (1, 0, 1)]
    rows = [(h, 100.0 + n, 1.0) for n, h in enumerate(indices)]
    out = both_listings(tmp_path, p1_ins(wavelength, (edge, edge, edge, 90, 90, 90)), rows)
    assert set(fcf_indices(out["takanawa"][1])) == set(fcf_indices(out["shelxl"][1]))


@pytest.mark.parametrize("element", ["100.5", "999.9", "1000000", "500000000", "4294967296", "-4294967297"])
def test_transformed_indices_out_of_range(tmp_path, element):
    # (rows with h = 0 stay, so that something is left)
    indices = [(1, 1, 2), (2, 1, 2), (3, 1, 2), (-1, 1, 2), (-2, 1, 2), (1, 0, 0), (0, 0, 1), (0, 1, 2), (0, 2, 1),
               (0, 1, 1), (0, 2, 2), (0, 3, 1), (0, 1, 3), (0, 2, 3), (0, 3, 2)]
    rows = [(h, 100.0 + n, 1.0) for n, h in enumerate(indices)]
    ins = p1_ins(CU, CELL, "HKLF 4 1 %s 0 0 0 1 0 0 0 1" % element, extra=("MORE 3",))
    out = both_listings(tmp_path, ins, rows)
    counts = lambda lst: [line.strip() for line in lst.splitlines() if "rejected" in line and "Reflections" in line]
    rejected = lambda lst: [line for line in lst.splitlines() if line.endswith(("indices", "greater than 1"))]
    if abs(float(element)) < 1e8:
        assert counts(out["takanawa"][0]) == counts(out["shelxl"][0])
        assert [line[:18] for line in rejected(out["takanawa"][0])] == [line[:18] for line in rejected(out["shelxl"][0])]
    else:
        # the reason given for such an index is the build's: not integral (macOS), sin(theta) > 1 (Linux)
        assert counts(out["takanawa"][0])[-1] == counts(out["shelxl"][0])[-1]
    assert fcf_indices(out["takanawa"][1]) == fcf_indices(out["shelxl"][1])
