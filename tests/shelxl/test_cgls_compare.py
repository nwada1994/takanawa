"""`CGLS n` against shelxl for twins and HKLF 5 data (issue #11, spec D-171, docs/findings/cgls.md).

takanawa solves the normal equations of the full matrix by conjugate gradients on the rows of the Jacobian, shelxl solves
an approximation of them: where both have converged the parameters are the same.  Neither writes su with CGLS, so the
differences are measured in the su of takanawa's L.S. refinement of the same input (0.05 su, spec §2), on the values of
the two .res files: coordinates, U, occupancies (free variables), BASF and EXTI.  The statistics are compared as for
L.S. (`compare.compare`), and the `Parameter shifts / values` lines of the last cycle of the two .lst files have the same
parameters in the same order with the same values.
"""

import io
import re
import sys
from pathlib import Path

import pytest

from takanawa import job
from takanawa.dev import cifref, compare, shelxl
from takanawa.shelx import insfile

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts" / "dev"))
from probe_twin_synth import case                  # noqa: E402
import probe_twin_three                            # noqa: E402

COD = ROOT / "tests" / "data" / "cod"
CYCLES = 20

pytestmark = [pytest.mark.shelxl, pytest.mark.skipif(shelxl.find() is None, reason="shelxl not installed")]


def deposit(path):
    d = cifref.read_deposit(path)
    return shelxl.edited(d.res_text, drop={"ACTA"}), d.hkl_text


def solver(text, line):
    """`text` with its L.S. or CGLS line replaced by `line`."""
    text, count = re.subn(r"(?m)^(L\.S\.|CGLS)[ \t].*$", line, text)
    assert count == 1
    return text


def before_hklf(text, *lines):
    return text.replace("\nHKLF", "".join("\n" + line for line in lines) + "\nHKLF", 1)


def synthetic_inversion_twin():
    ins, hkl = case(79, .3)
    return ins, hkl


def synthetic_three_components():
    ins, hkl = probe_twin_three.make_input()
    return ins, hkl


INPUTS = {
    "inversion twin": synthetic_inversion_twin,
    "three components": synthetic_three_components,
    "2023013": lambda: deposit(COD / "stage4" / "2023013.cif"),
    "2023013 EXTI": lambda: (lambda t, h: (before_hklf(t, "EXTI 0.001"), h))(*deposit(COD / "stage4" / "2023013.cif")),
    "2020921": lambda: deposit(COD / "twin" / "2020921.cif"),
    "HKLF 5 2023478 EXTI": lambda: deposit(COD / "hklf5" / "2023478.cif"),
    "HKLF 5 2023091": lambda: deposit(COD / "hklf5" / "2023091.cif"),
}


def run_takanawa(directory, ins, hkl):
    directory.mkdir(parents=True, exist_ok=True)
    (directory / "x.ins").write_text(ins, encoding="latin-1")
    (directory / "x.hkl").write_text(hkl, encoding="latin-1")
    return job.refine_files(directory / "x.ins", strict=True)


def listing(directory, ins, hkl):
    """takanawa's name.lst (compare runs takanawa without it)."""
    directory.mkdir(parents=True, exist_ok=True)
    (directory / "x.ins").write_text(ins, encoding="latin-1")
    (directory / "x.hkl").write_text(hkl, encoding="latin-1")
    assert job.run(directory / "x", threads=1, stream=io.StringIO()) == 0
    return (directory / "x.lst").read_text(encoding="latin-1")


def shift_items(lst_text):
    """[(parameter, value)] of the `Parameter shifts / values` lines of the last cycle of a .lst."""
    blocks = lst_text.split("Parameter shifts / values:")
    assert len(blocks) > 1
    lines = ["Parameter shifts / values:" + blocks[-1].split("\n")[0]]
    for line in blocks[-1].split("\n")[1:]:
        if not re.search(r"-?\d+\.\d+/-?\d+\.\d+", line):
            break
        lines.append(line)
    text = " ".join(lines)
    return [(" ".join(name.split()), float(value))
            for name, value in re.findall(r"((?:OSF|FVAR|BASF|EXTI|SWAT)(?: +\d+)?) *-?\d+\.\d+/(-?\d+\.\d+)", text)]


def differences(tmp_path, ins, hkl, nrf=""):
    """{item: (|shelxl - takanawa| in su of L.S., shelxl, takanawa)} of the written values of the two .res files, and the
    comparison of the statistics.  `nrf`: the second number of the CGLS and L.S. lines (" -10": R_free)."""
    result = compare.compare(solver(ins, "CGLS %d%s" % (CYCLES, nrf)), hkl, tmp_path / "compare", name="x", mem="2g")
    ins_s = (tmp_path / "compare" / "shelxl" / "x.ins").read_text(encoding="latin-1")       # (with DISP, if it was missing)
    res_s = insfile.read((tmp_path / "compare" / "shelxl" / "x.res").read_text(encoding="latin-1"), apply_shared=False)
    res_t = insfile.read((tmp_path / "compare" / "takanawa" / "x.res").read_text(encoding="latin-1"), apply_shared=False)
    least = run_takanawa(tmp_path / "ls", solver(ins_s, "L.S. %d%s" % (CYCLES, nrf)), hkl).refinement
    su = compare.takanawa_su(least)
    free_su = least.free_variable_su() or {}
    out = {}

    def add(item, a, b, sigma, half):
        if sigma:
            out[item] = (max(abs(a - b) - 2 * half, 0.0) / sigma, a, b)     # (both are rounded)

    assert len(res_s.atoms) == len(res_t.atoms)
    for k, (a_s, a_t) in enumerate(zip(res_s.atoms, res_t.atoms)):
        assert a_s.label == a_t.label
        mine = su.get(k, {})
        names = ["U"] if a_s.is_isotropic else list(compare.U_NAMES)
        for name, c_s, c_t in zip("xyz", a_s.site, a_t.site):
            add("%s %s" % (a_s.label, name), c_s.written, c_t.written, mine.get(name), 0.5e-6)
        for name, c_s, c_t in zip(names, a_s.u, a_t.u):
            if c_s.kind == "free":
                add("%s %s" % (a_s.label, name), c_s.written, c_t.written, mine.get(name), 0.5e-5)
        if a_s.sof.kind == "free" and mine.get("occ"):
            add("%s sof" % a_s.label, a_s.sof.written, a_t.sof.written, mine["occ"], 0.5e-5)
    for n, sigma in free_su.items():
        add("FVAR %d" % n, res_s.fvar[n - 1], res_t.fvar[n - 1], sigma, 0.5e-5)
    cycle = least.cycles[-1]
    basf_s = [float(w) for r in res_s.by_keyword("BASF") for w in r.words]
    basf_t = [float(w) for r in res_t.by_keyword("BASF") for w in r.words]
    assert len(basf_s) == len(basf_t)
    for i, (a, b) in enumerate(zip(basf_s, basf_t)):
        if least.basf_fractions[i].grad:
            add("BASF %d" % (i + 1), a, b, cycle.basf_rows[i][2], 0.5e-5)
    if least.extinction is not None:
        a, b = (float(r.by_keyword("EXTI")[-1].words[0]) for r in (res_s, res_t))
        add("EXTI", a, b, cycle.extinction_row[2], 0.5e-6)
    # the su of OSF, the free variables, BASF and EXTI in the L.S. parameter table, for the listing lines
    listed = {("%s %s" % (p.label, p.atom)).strip(): p.su for p in cycle.parameters
              if p.label in ("OSF", "FVAR", "BASF", "EXTI")}
    return result, out, listed


def check(tmp_path, ins, hkl, nrf=""):
    """The assertions of the comparison; returns the two .lst files (shelxl's, takanawa's)."""
    result, out, su = differences(tmp_path, ins, hkl, nrf)
    # (the statistics rows only: shelxl's CGLS has no su and no parameter table, so compare takes the run for an L.S. 0 and
    # asks every parameter to its last digit; the parameters are compared here)
    assert not [row for row in result.failures if row.summary], compare.format_comparison(result)
    worst = sorted(out.items(), key=lambda item: -item[1][0])[:5]
    assert out and worst[0][1][0] <= 0.05, worst
    ins_s = (tmp_path / "compare" / "shelxl" / "x.ins").read_text(encoding="latin-1")
    files = [(tmp_path / "compare" / "shelxl" / "x.lst").read_text(encoding="latin-1"), listing(tmp_path / "lst", ins_s, hkl)]
    lists = [shift_items(text) for text in files]
    assert [item[0] for item in lists[0]] == [item[0] for item in lists[1]], lists
    for (label, a), (_, b) in zip(*lists):          # (5 decimals: a unit of the last one, and 0.05 su)
        assert abs(a - b) <= 0.05 * su[label] + 1.5e-5, (label, a, b, su[label])
    return files


@pytest.mark.parametrize("name", sorted(INPUTS))
def test_cgls_agrees_with_shelxl(tmp_path, name):
    check(tmp_path, *INPUTS[name]())


def test_cgls_with_r_free_agrees_with_shelxl_for_a_twin(tmp_path):
    """`CGLS n -10` with TWIN and BASF: every tenth reflection is left out of the refinement, as with L.S. (rfree.py)."""
    shelxl_lst, takanawa_lst = check(tmp_path, *deposit(COD / "twin" / "2108362.cif"), nrf=" -10")
    free = [[line.split() for line in text.splitlines() if line.lstrip().startswith(("R1(Free)", "Nfree("))]
            for text in (shelxl_lst, takanawa_lst)]
    assert len(free[0]) >= 3 and [line[0] for line in free[0]] == [line[0] for line in free[1]], free
    for a, b in zip(*free):
        numbers = [[float(x) for x in re.findall(r"-?\d+\.?\d*", " ".join(line[1:]))] for line in (a, b)]
        assert numbers[1] == pytest.approx(numbers[0], rel=1e-3, abs=1e-4), (a, b)
