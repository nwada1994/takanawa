"""The transformation matrix of HKLF against shelxl (issue #11, spec D-167, docs/findings/hklf-matrix.md).

COD structures with the .hkl converted by the inverse of a matrix that is put on HKLF (with rows added whose transformed
indices are not integers), COD 4034172 as it was deposited, a set of indices next to the limit of an index that is not
integral, and the stops of the reading:

    env/bin/python -m pytest tests/shelxl/test_hklf_matrix_compare.py
"""

import io
import re

import numpy as np
import pytest
from pathlib import Path

from takanawa import job
from takanawa.dev import cifref, compare, shelxl

DATA = Path(__file__).resolve().parents[1] / "data" / "cod"

pytestmark = [pytest.mark.shelxl, pytest.mark.skipif(shelxl.find() is None, reason="shelxl not installed")]

IDENTITY = ((1, 0, 0), (0, 1, 0), (0, 0, 1))
CYCLE = ((0, 1, 0), (0, 0, 1), (1, 0, 0))           # not its own transpose: h' = R h, the first three numbers the first row
HALF_H = ((0.5, 0, 0), (0, -1, 0), (0, 0, 1))
HALF_K = ((1, 0, 0), (0, 0.5, 0), (0, 0, 1))
HALF_DET = ((0.5, 0.5, 0), (-0.5, 0.5, 0), (0, 0, 1))
TURNED = ((0, 0, 0.5), (1, 0, 0), (0, 1, 0))


def converted(hkl_text, matrix, every):
    """The .hkl with the rows of indices inverse(matrix) h, and after every `every`th row one more whose h' is not integral."""
    r = np.array(matrix, dtype=float)
    inverse = np.rint(np.linalg.inv(r)).astype(int)
    assert np.allclose(inverse, np.linalg.inv(r))
    odd = next((s for s in np.eye(3, dtype=int) if not np.allclose(r @ s, np.rint(r @ s))), None)
    lines, out = hkl_text.splitlines(), []
    for n, text in enumerate(lines):
        h = np.array([int(text[0:4] or 0), int(text[4:8] or 0), int(text[8:12] or 0)]) if text.strip() else np.zeros(3, int)
        if not h.any():
            return "\n".join(out + lines[n:]) + "\n"
        g = inverse @ h
        out.append("%4d%4d%4d" % tuple(g) + text[12:])
        if every and n % every == 3:
            out.append("%4d%4d%4d" % tuple(g + odd) + text[12:])
    return "\n".join(out) + "\n"


def with_matrix(res_text, matrix, extra=(), drop=(), ls=None):
    """The deposited .res with `matrix` on HKLF, the lines `extra` added and the instructions `drop` taken out."""
    lines = (shelxl.edited(res_text, drop=set(drop)) if drop else res_text).splitlines()
    place = max(n for n, text in enumerate(lines) if text.upper().startswith("HKLF"))
    numbers = " ".join("%.7g" % v for row in matrix for v in row)
    lines[place] = "HKLF %s 1 %s" % (lines[place].split()[1], numbers)
    if ls:
        cycles = next(n for n, text in enumerate(lines) if text.upper().startswith(("L.S.", "CGLS")))
        lines[cycles] = ls
    first = next(n for n, text in enumerate(lines) if text.upper().startswith(("WGHT", "FVAR")))
    lines[first:first] = list(extra)
    return "\n".join(lines) + "\n"


def reflection_section(lst):
    """The lines of name.lst about the reflections, from the first rejection to R(sigma).  The sign of a zero h' is taken off:
    SHELXL for macOS writes -0.00 where takanawa does, SHELXL for Linux 0.00."""
    lines = re.sub(r"-0\.00(?!\d)", " 0.00", lst).splitlines()
    start = next(n for n, text in enumerate(lines) if "Why rejected" in text or "rejected" in text and "Reflections" in text)
    end = next(n for n in range(start, len(lines)) if "R(sigma)" in lines[n])
    return [text.rstrip() for text in lines[start:end + 1] if text.strip() and "Warning" not in text]


def fcf_indices(fcf):
    lines = fcf.splitlines()
    start = max(n for n, text in enumerate(lines) if text.startswith(" _refln_"))
    # (indices of three digits and a sign run together: "-103-118 -19")
    rows = (re.match(r" *(-?\d+) *(-?\d+) *(-?\d+) ", text) for text in lines[start + 1:])
    return [tuple(int(v) for v in row.groups()) for row in rows if row]


def run_both(ins, hkl, directory, fab=None, known=()):
    """compare.compare, then takanawa's run of its own name.lst, .fcf and .cif: the numbers within spec §2, the lines of
    name.lst about the reflections equal, the indices of the .fcf equal and in the same order."""
    result = compare.compare(ins, hkl, directory, name="a", mem="2g", fab_text=fab)
    unexpected = [(r.item, r.shelxl, r.takanawa, r.tolerance) for r in result.failures if r.item not in known]
    assert unexpected == [], compare.format_comparison(result)
    assert job.run(str(directory / "takanawa" / "a"), threads=1, stream=io.StringIO()) == 0
    read = lambda program, suffix: (directory / program / ("a" + suffix)).read_text(encoding="latin-1")
    assert reflection_section(read("takanawa", ".lst")) == reflection_section(read("shelxl", ".lst"))
    if (directory / "shelxl" / "a.fcf").exists():
        assert fcf_indices(read("takanawa", ".fcf")) == fcf_indices(read("shelxl", ".fcf"))
        assert fcf_indices(read("shelxl", ".fcf"))
    return read


# (structure, matrix, lines added, instructions taken out, a row that is not integral after every n rows, L.S.)
CASES = {
    "cycle, MERG 2, OMIT": ("1571068", CYCLE, ["MORE 3"], (), 0, None),
    "half h, mirrored k": ("1571068", HALF_H, ["MORE 3"], (), 25, None),
    "determinant a half": ("2023249", HALF_DET, ["MORE 3"], (), 0, None),
    "half k, SHEL, LIST 6": ("2022811", HALF_K, ["MORE 3", "LIST 6"], (), 40, None),
    "HKLF 5": ("hklf5/2023298", HALF_H, ["MORE 3"], ("MORE",), 9, None),
    "ABIN": ("abin/2023248", CYCLE, ["MORE 3"], (), 0, None),
    "TWIN n = 2": ("twin/2312546", TURNED, ["MORE 3"], (), 31, None),
    "R free": ("2022811", CYCLE, [], (), 0, "L.S. 4 -10"),
}


@pytest.mark.slow
@pytest.mark.parametrize("case", CASES)
def test_a_matrix_on_a_structure(case, tmp_path):
    name, matrix, extra, drop, every, ls = CASES[case]
    deposit = cifref.read_deposit(DATA / (name + ".cif"))
    ins = with_matrix(deposit.res_text, matrix, extra, drop, ls)
    read = run_both(ins, converted(deposit.hkl_text, matrix, every), tmp_path, fab=deposit.fab_text)
    if every:
        assert "non-integral" in read("takanawa", ".lst")
    if ls:
        free = lambda program: [text for text in read(program, ".lst").splitlines() if "R1(Free)" in text]
        assert free("takanawa") == free("shelxl") and free("shelxl")


@pytest.mark.slow
def test_cod_4034172_as_deposited(tmp_path):
    deposit = cifref.read_deposit(DATA / "hklf" / "4034172.cif")
    # (S1 y su: 0.00024 and 0.00025, the last printed digit)
    read = run_both(deposit.res_text, deposit.hkl_text, tmp_path, known=("S1 y su",))
    cif = read("takanawa", ".cif")
    value = lambda tag: re.search(r"(?m)^%s\s+(\S+)" % tag, cif).group(1)
    # the values that were published
    assert value("_refine_ls_R_factor_gt") == "0.0479"
    assert value("_reflns_number_total") == "5184"
    assert value("_refine_ls_number_parameters") == "439"
    assert value("_diffrn_reflns_number") == "10700"
    shelx_cif = read("shelxl", ".cif")
    for tag in ("_diffrn_reflns_number", "_diffrn_reflns_av_R_equivalents", "_diffrn_reflns_limit_h_max",
                "_diffrn_reflns_limit_l_max", "_diffrn_reflns_theta_min", "_diffrn_measured_fraction_theta_max"):
        assert value(tag) == re.search(r"(?m)^%s\s+(\S+)" % tag, shelx_cif).group(1), tag


# ---- the limit of an index that is not integral ----------------------------------------------------------------------

CELL = ["TITL limit", "CELL 0.71073 150 150 150 90 103 90", "ZERR 1 0.001 0.001 0.001 0 0.01 0", "LATT -1",
        "SFAC C", "UNIT 1", "L.S. 0", "LIST 4", "WGHT 0.1", "FVAR 1.0", "C1 1 0.11 0.23 0.37 11.0 0.05"]


def limit_inputs(seed):
    """A matrix next to the identity and indices up to 200: about half of the rows are next to the limit."""
    rng = np.random.RandomState(seed)
    matrix = np.round(np.eye(3) + rng.choice([-1, 1], (3, 3)) * rng.uniform(0.0003, 0.0015, (3, 3)), 6)
    hkl = rng.randint(-200, 201, (4000, 3))
    rows = ["%4d%4d%4d%8.2f%8.2f" % (*h, 100.0 + n % 7, 1.0) for n, h in enumerate(hkl) if h.any()]
    numbers = ["%.6f %.6f %.6f" % tuple(row) for row in matrix]
    hklf = "HKLF 4 1 %s =\n %s =\n %s" % tuple(numbers)
    return "\n".join(CELL + [hklf, "END"]) + "\n", "\n".join(rows + ["   0   0   0    0.00    0.00"]) + "\n"


@pytest.mark.parametrize("seed", [1, 2, 3])
def test_the_limit_of_a_non_integral_index(seed, tmp_path):
    ins, hkl = limit_inputs(seed)
    kept, counts = {}, {}
    for program in ("shelxl", "takanawa"):
        d = tmp_path / program
        d.mkdir()
        (d / "a.ins").write_text(ins)
        (d / "a.hkl").write_text(hkl)
        if program == "shelxl":
            shelxl.run(d, "a", flags=("-t1",), mem="2g")
        else:
            assert job.run(str(d / "a"), threads=1, stream=io.StringIO()) == 0
        kept[program] = set(fcf_indices((d / "a.fcf").read_text()))
        counts[program] = int(re.search(r"(\d+)  Reflections with non-integral", (d / "a.lst").read_text()).group(1))
    assert 100 < counts["shelxl"] < 3900       # (rows of both kinds)
    # (one row of 72000 rows next to the limit was seen to differ, docs/findings/hklf-matrix.md)
    assert len(kept["shelxl"] ^ kept["takanawa"]) <= 1
    assert abs(counts["shelxl"] - counts["takanawa"]) <= 1


# ---- what is said at the reading -------------------------------------------------------------------------------------

@pytest.mark.parametrize("hklf", [
    "HKLF 4 1 1 0 0 1 0 0 0 0 1",           # singular
    "HKLF 4 1 0.0099 0 0 0 1 0 0 0 1",      # singular: |det| below 0.01
    "HKLF 4 1 1 0 0 0 1 0 0",               # nine numbers
    "HKLF 4 1 1",                           # three numbers
    "HKLF 4 1 -1 0 0 0 1 0 0 0 1",          # changes the hand
])
def test_the_messages_of_the_reading(hklf, tmp_path):
    deposit = cifref.read_deposit(DATA / "2022811.cif")
    lines = shelxl.edited(deposit.res_text, drop={"ACTA"}, ls_cycles=0).splitlines()
    place = max(n for n, text in enumerate(lines) if text.upper().startswith("HKLF"))
    lines[place] = hklf
    out, res = {}, {}
    for program in ("shelxl", "takanawa"):
        d = tmp_path / program
        d.mkdir()
        (d / "a.ins").write_text("\n".join(lines) + "\n")
        (d / "a.hkl").write_text(deposit.hkl_text)
        if program == "shelxl":
            text = shelxl.run(d, "a", flags=("-t1",), mem="2g").stdout
        else:
            stream = io.StringIO()
            job.run(str(d / "a"), threads=1, stream=stream)
            text = stream.getvalue()
        out[program] = [line.strip() for line in text.splitlines()
                        if "**" in line and ("HKLF" in line or "NUMERICAL" in line)]
        res[program] = bool((d / "a.res").read_text().strip()) if (d / "a.res").exists() else False
        lst = (d / "a.lst").read_text(encoding="latin-1")
        assert all(line in lst for line in out[program])
    assert out["takanawa"] == out["shelxl"] and len(out["shelxl"]) == 1
    assert res["takanawa"] == res["shelxl"]


# ---- the other numbers of HKLF ----------------------------------------------------------------------------------------

# (structure, HKLF) with the matrix as written: a negative sm (taken by its size) with HKLF 4 and 5, ten numbers (r33 left
# out is 1), and m and the number after it, which change nothing
NUMBERS = {
    "negative sm, HKLF 4": ("2022811", "HKLF 4 1 1 0 0 0 1 0 0 0 1 -3"),
    "negative sm, HKLF 5": ("hklf5/2023298", "HKLF 5 1 1 0 0 0 1 0 0 0 1 -2.5"),
    "ten numbers": ("2022811", "HKLF 4 1 0 1 0 1 0 0 0 0"),
    "m and the fourteenth": ("2022811", "HKLF 4 1 1 0 0 0 1 0 0 0 1 1 3 7"),
    "m, HKLF 5": ("hklf5/2023298", "HKLF 5 1 1 0 0 0 1 0 0 0 1 1 3"),
}


@pytest.mark.slow
@pytest.mark.parametrize("case", NUMBERS)
def test_the_numbers_of_hklf(case, tmp_path):
    name, hklf = NUMBERS[case]
    deposit = cifref.read_deposit(DATA / (name + ".cif"))
    lines = shelxl.edited(deposit.res_text, drop={"MORE"}).splitlines()
    place = max(n for n, text in enumerate(lines) if text.upper().startswith("HKLF"))
    lines[place] = hklf
    lines.insert(next(n for n, text in enumerate(lines) if text.upper().startswith(("WGHT", "FVAR"))), "MORE 3")
    hkl = deposit.hkl_text
    if case == "ten numbers":      # h and k swapped in the file, so that the matrix takes them back
        rows = [text[4:8] + text[0:4] + text[8:] if text[:12].strip() and text[:12].split() != ["0", "0", "0"] else text
                for text in hkl.splitlines()]
        hkl = "\n".join(rows) + "\n"
    read = run_both("\n".join(lines) + "\n", hkl, tmp_path, fab=deposit.fab_text)
    assert "Reflections read" in read("takanawa", ".lst")
