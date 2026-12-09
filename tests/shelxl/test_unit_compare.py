"""UNIT against shelxl (spec §9.4; docs/findings/unit.md): the cell contents warning
goes to name.lst only, when the contents of one SFAC entry differ from its UNIT
number by more than 0.1, and the F(000) of the .fcf is the electrons of the UNIT
contents.  Made-up carbons and nitrogens in P -1 (so the Q peaks, the special
sites and the partial occupancies are on a small cell).
"""

import io

import pytest
from cctbx.array_family import flex

from takanawa import job
from takanawa.dev import fcf_check, shelxl
from takanawa.shelx import build

import test_fcf_compare as t  # the hkl of the made-up data: centring_hkl

pytestmark = [
    pytest.mark.shelxl,
    pytest.mark.skipif(shelxl.find() is None, reason="shelxl not installed"),
]

WARNING = " ** Cell contents from UNIT instruction and atom list do not agree **"
DISP = {"C": "0.0033 0.0016 0", "N": "0.0061 0.0033 0", "H": "0 0 0"}
C1 = "C1 1 0.13 0.21 0.37 11.0 0.05"
N1 = "N1 2 0.61 0.12 0.44 11.0 0.05"


def ins_text(sfac, unit, atoms, tail=()):
    """A .ins with UNIT as given; the atoms come before HKLF, the tail after END."""
    names = sfac.split()
    lines = ["TITL unit probe", "CELL 0.71073 8.0000 9.0000 10.0000 90.000 100.000 90.000",
             "ZERR 1 0.001 0.001 0.001 0 0.01 0", "LATT 1", "SFAC %s" % sfac]
    lines += ["DISP $%s %s" % (n, DISP[n]) for n in names]
    lines += ["UNIT %s" % unit, "L.S. 0", "WGHT 0.1 0"]
    lines += list(atoms) + ["HKLF 4", "END"] + list(tail) + [""]
    return "\n".join(lines)


def f000(fcf_text):
    for line in fcf_text.splitlines():
        if line.startswith("_exptl_crystal_F_000"):
            return float(line.split()[1])
    raise AssertionError("no F(000) in the .fcf")


def run_both(tmp_path, text):
    """shelxl and takanawa (one thread) on the same .ins and .hkl; returns for each
    program its standard output, name.lst and name.fcf."""
    name = "x"
    hkl = t.centring_hkl(2)
    for program in ("shelxl", "takanawa"):
        (tmp_path / program).mkdir()
        (tmp_path / program / (name + ".ins")).write_text(text, encoding="latin-1")
        (tmp_path / program / (name + ".hkl")).write_text(hkl, encoding="latin-1")
    proc = shelxl.run(tmp_path / "shelxl", name, flags=("-t1",), mem="2g")
    buf = io.StringIO()
    job.run(str(tmp_path / "takanawa" / name), threads=1, stream=buf)
    out = {"shelxl": (proc.stdout, None, None), "takanawa": (buf.getvalue(), None, None)}
    for program in out:
        lst = (tmp_path / program / (name + ".lst")).read_text(encoding="latin-1")
        fcf = (tmp_path / program / (name + ".fcf")).read_text(encoding="latin-1")
        out[program] = (out[program][0], lst, fcf)
    return out


CASES = [
    # id, SFAC, UNIT, atom lines, tail after END, shelxl warns in name.lst
    ("consistent", "C", "2", [C1], (), False),
    ("total", "C", "4", [C1], (), True),
    ("entries", "C N", "1 3", [C1, N1], (), True),
    ("entries-agree", "C N", "2 2", [C1, N1], (), False),
    ("occupancy-short", "C", "2", ["C1 1 0.13 0.21 0.37 10.9 0.05"], (), True),
    ("occupancy-0.06-short", "C", "2", ["C1 1 0.13 0.21 0.37 10.97 0.05"], (), False),
    ("h-missing", "C H", "2 2", [C1], (), True),
    ("h-not-in-unit", "C H", "2 0", [C1, "H1 2 0.50 0.50 0.50 11.0 0.05"], (), True),
    # the default sof (11.0) on a special site counts as its share of the cell: one atom
    ("special-1", "C", "1", ["C1 1 0.0 0.0 0.0 11.0 0.05"], (), False),
    ("special-2", "C", "2", ["C1 1 0.0 0.0 0.0 11.0 0.05"], (), True),
    # a sof of 0.5 on a special site is a share of the general position: sof x Z = 1
    ("special-half-1", "C", "1", ["C1 1 0.0 0.0 0.0 10.5 0.05"], (), False),
    ("special-half-2", "C", "2", ["C1 1 0.0 0.0 0.0 10.5 0.05"], (), True),
    ("half", "C", "2", ["C1 1 0.13 0.21 0.37 10.5 0.05", "C2 1 0.45 0.35 0.60 10.5 0.05"],
     (), False),
    ("q-before-hklf-counted", "C", "4", [C1, "Q1 1 0.20 0.30 0.40 11.0 0.05"], (), False),
    ("q-before-hklf-2", "C", "2", [C1, "Q1 1 0.20 0.30 0.40 11.0 0.05"], (), True),
    ("q-after-end", "C", "2", [C1], ("Q1 1 0.20 0.30 0.40 11.0 0.05",), False),
    ("tolerance-0.09", "C", "2", ["C1 1 0.13 0.21 0.37 10.955 0.05"], (), False),
    ("tolerance-0.1001", "C", "2", ["C1 1 0.13 0.21 0.37 10.94995 0.05"], (), True),
]


@pytest.mark.parametrize("case", CASES, ids=[c[0] for c in CASES])
def test_cell_contents_warning_and_f000_agree_with_shelxl(tmp_path, case):
    name, sfac, unit, atoms, tail, warns = case
    out = run_both(tmp_path, ins_text(sfac, unit, atoms, tail))
    shelxl_stdout, shelxl_lst, shelxl_fcf = out["shelxl"]
    takanawa_stdout, takanawa_lst, takanawa_fcf = out["takanawa"]
    # shelxl writes the warning to name.lst only; takanawa does the same
    assert (WARNING in shelxl_lst) == warns, shelxl_lst
    assert (WARNING in takanawa_lst) == warns, takanawa_lst
    assert WARNING not in shelxl_stdout and WARNING not in takanawa_stdout
    # F(000) comes from UNIT, whether or not the contents agree
    assert f000(takanawa_fcf) == f000(shelxl_fcf), (takanawa_fcf, shelxl_fcf)


@pytest.mark.parametrize("cycles", [0, 15])
def test_a_q_line_before_hklf_contributes_to_the_model_and_is_refined(cycles, tmp_path):
    complete = ins_text("C", "4", [C1, "C2 1 0.20 0.30 0.40 11 0.05"])
    xs = build.build(complete).xray_structure
    intensity = xs.structure_factors(d_min=0.8, anomalous_flag=True,
                                     algorithm="direct").f_calc().as_intensity_array()
    intensity = intensity.customized_copy(sigmas=flex.double(intensity.size(), 1.0))
    hkl = io.StringIO()
    intensity.export_as_shelx_hklf(file_object=hkl, normalise_if_format_overflow=True)
    # The old height is ignored; Q1 is the second carbon atom of the model.
    text = ins_text("C", "4", [C1, "Q1 1 0.205 0.297 0.404 11 0.055 8.15"])
    text = text.replace("L.S. 0", "L.S. %d" % cycles)
    for program in ("shelxl", "takanawa"):
        directory = tmp_path / program
        directory.mkdir()
        (directory / "x.ins").write_text(text)
        (directory / "x.hkl").write_text(hkl.getvalue())
    shelxl.run(tmp_path / "shelxl", "x", flags=("-t1",), mem="2g")
    job.run(str(tmp_path / "takanawa" / "x"), threads=1, stream=io.StringIO())
    fcfs = []
    for program in ("shelxl", "takanawa"):
        directory = tmp_path / program
        res = (directory / "x.res").read_text(encoding="latin-1")
        model = build.build(res)
        assert [a.name for a in model.ins.atoms] == ["C1", "Q1"]
        assert "9 parameters refined" in res
        if cycles:
            assert abs(model.xray_structure.scatterers()[1].site[0] - 0.205) > 0.001
        fcfs.append((directory / "x.fcf").read_text(encoding="latin-1"))
    report = fcf_check.compare(*fcfs, "Q atom")
    assert report.same_reflections and report.fc2_over == report.phase_over == 0, fcf_check.format_report(report)


# ---------------------------------------------------------------- UNIT errors (D-34)
# shelxl stops before the cycles: ' ** UNIT MISSING **' or ' ** WRONG NUMBER OF
# NUMERICAL PARAMETERS **' on the standard output and in name.lst, an empty name.res,
# no name.fcf made, exit code 0.  takanawa must do the same (docs/findings/unit.md)
UNIT_ERRORS = [
    # id, SFAC, UNIT (None: no UNIT line), atom lines, shelxl's message
    ("missing", "C", None, [C1], "UNIT MISSING"),
    ("missing-two-sfac", "C N", None, [C1, N1], "UNIT MISSING"),
    ("too-few", "C N", "2", [C1, N1], "WRONG NUMBER OF NUMERICAL PARAMETERS"),
    ("too-many", "C", "2 3", [C1], "WRONG NUMBER OF NUMERICAL PARAMETERS"),
    # the first atom or L.S. is where UNIT is checked: before a bad atom after it
    ("missing-vs-bad-atom", "C", None, [C1, "C9 5 0.1 0.1 0.1 11.0 0.05"], "UNIT MISSING"),
    ("wrong-vs-bad-atom", "C", "2 3", [C1, "C9 5 0.1 0.1 0.1 11.0 0.05"],
     "WRONG NUMBER OF NUMERICAL PARAMETERS"),
    ("repeated", "C", "2\nUNIT 2", [C1], "REPEATED UNIT   INSTRUCTION"),
]


def _unit_error_text(sfac, unit, atoms):
    text = ins_text(sfac, unit or "2", atoms)
    return text if unit is not None else text.replace("UNIT 2\n", "")


@pytest.mark.parametrize("case", UNIT_ERRORS, ids=[c[0] for c in UNIT_ERRORS])
def test_unit_errors_as_shelxl_gives_them(tmp_path, case):
    name, sfac, unit, atoms, message = case
    text = _unit_error_text(sfac, unit, atoms)
    hkl = t.centring_hkl(2)
    for program in ("shelxl", "takanawa"):
        (tmp_path / program).mkdir()
        (tmp_path / program / "x.ins").write_text(text, encoding="latin-1")
        (tmp_path / program / "x.hkl").write_text(hkl, encoding="latin-1")
    proc = shelxl.run(tmp_path / "shelxl", "x", flags=("-t1",), mem="2g")
    buf = io.StringIO()
    code = job.run(str(tmp_path / "takanawa" / "x"), threads=1, stream=buf)
    stars = " ** %s **" % message
    assert code == proc.returncode == 0
    assert [line for line in proc.stdout.splitlines() if line.startswith(" **")] == [stars]
    assert [line for line in buf.getvalue().splitlines() if line.startswith(" **")] == [stars]
    for program in ("shelxl", "takanawa"):
        d = tmp_path / program
        assert (d / "x.res").read_text(encoding="latin-1") == ""
        assert not (d / "x.fcf").exists()
        lst = (d / "x.lst").read_text(encoding="latin-1").splitlines()
        assert stars in lst, (program, lst)
