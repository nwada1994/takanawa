"""The lines of a cycle that CGLS solves (step L-6r, docs/findings/output-review.md, section 8): SHELXL writes
`Conjugate gradient solution of sparse normal equations`, the iterations of its conjugate gradients and the shifts of
the overall scale factor and the free variables in place of `Mean shift/esd` (name.lst and the terminal alike).  The
forms are those of three SHELXL runs of this step (the probe and a structure with 7 free variables, EXTI and a twin
fraction) and of the 33 CGLS listings of the differential comparison."""

import io
import os
import re

import pytest

import probe
from takanawa import job, listing, listing_values
from takanawa.shelx import policy, insfile

# the lines of the first cycle of a SHELXL run: OSF, FVAR 2 to 8 (the last three carried by no atom) and EXTI
SHELXL_FIRST_CYCLE = [
    " Parameter shifts / values:     OSF 0.00937/0.87094   FVAR  2  0.01613/0.96613   FVAR  3  0.04459/0.94459 ",
    " FVAR  4  0.06522/0.91522   FVAR  5  0.08854/0.88854   FVAR  6  0.00000/0.70000   FVAR  7  0.00000/0.60000 ",
    " FVAR  8  0.00000/0.50000   EXTI     -0.00508/0.00492 "]
SHELXL_SECOND_CYCLE = [
    " Parameter shifts / values:     OSF -0.00646/0.86448   FVAR  2  0.01119/0.97731   FVAR  3  -0.00184/0.94276 ",
    " FVAR  4  -0.01332/0.90190   FVAR  5  -0.01461/0.87392   FVAR  6  0.00000/0.70000   FVAR  7  0.00000/0.60000 ",
    " FVAR  8  0.00000/0.50000   EXTI     -0.00366/0.00126 "]


def items(rows):
    return [listing.parameter_shift(*row) for row in rows]


FIRST = [("OSF", "", 0.00937, 0.87094), ("FVAR", "2", 0.01613, 0.96613), ("FVAR", "3", 0.04459, 0.94459),
         ("FVAR", "4", 0.06522, 0.91522), ("FVAR", "5", 0.08854, 0.88854), ("FVAR", "6", 0.0, 0.7),
         ("FVAR", "7", 0.0, 0.6), ("FVAR", "8", 0.0, 0.5), ("EXTI", "", -0.00508, 0.00492)]
SECOND = [("OSF", "", -0.00646, 0.86448), ("FVAR", "2", 0.01119, 0.97731), ("FVAR", "3", -0.00184, 0.94276),
          ("FVAR", "4", -0.01332, 0.90190), ("FVAR", "5", -0.01461, 0.87392), ("FVAR", "6", 0.0, 0.7),
          ("FVAR", "7", 0.0, 0.6), ("FVAR", "8", 0.0, 0.5), ("EXTI", "", -0.00366, 0.00126)]


def test_the_shift_lines_are_those_of_shelxl():
    assert listing.parameter_shift_lines(items(FIRST)) == SHELXL_FIRST_CYCLE
    assert listing.parameter_shift_lines(items(SECOND)) == SHELXL_SECOND_CYCLE


def test_the_parameters_of_the_other_runs_of_shelxl():
    # OSF alone, OSF with SWAT 1 and 2, and with BASF 1 and EXTI (the differential comparison and the twin of step L-6r)
    assert listing.parameter_shift_lines(items([("OSF", "", -0.30865, 0.49135)])) == [
        " Parameter shifts / values:     OSF -0.30865/0.49135 "]
    assert listing.parameter_shift_lines(items(
        [("OSF", "", -0.31621, 0.48379), ("SWAT", "1", -0.06159, 0.03841), ("SWAT", "2", 1.30712, 3.30712)])) == [
        " Parameter shifts / values:     OSF -0.31621/0.48379   SWAT  1  -0.06159/0.03841   SWAT  2  1.30712/3.30712 "]
    assert listing.parameter_shift_lines(items(
        [("OSF", "", 0.00936, 0.87093), ("FVAR", "2", 0.01609, 0.96609), ("FVAR", "3", 0.04458, 0.94458),
         ("FVAR", "4", 0.06523, 0.91523), ("FVAR", "5", 0.08855, 0.88855), ("FVAR", "6", 0.0, 0.7),
         ("FVAR", "7", 0.0, 0.6), ("FVAR", "8", 0.0, 0.5), ("BASF", "1", -0.05957, 0.14043),
         ("EXTI", "", -0.00510, 0.00490)]))[-1] == " FVAR  8  0.00000/0.50000   BASF  1  -0.05957/0.14043   EXTI     -0.00510/0.00490 "
    # a shift that rounds to zero keeps its minus sign, as SHELXL's does (-0.00000/0.41343)
    assert listing.parameter_shift("OSF", "", -1e-9, 0.41343) == "OSF -0.00000/0.41343"


def test_a_free_variable_of_two_digits_keeps_the_width_of_the_name():
    assert listing.parameter_shift("FVAR", "12", 0.00123, 0.5) == "FVAR 12  0.00123/0.50000"


def test_the_iteration_line_is_that_of_shelxl():
    assert listing.conjugate_gradient_iterations(1, 0.0, 456) == (
        "   1 Iterations   Ratio of residuals =  0.00000   Maximum memory (B) =      456")
    assert listing.conjugate_gradient_iterations(10, 0.00001, 1074) == (
        "  10 Iterations   Ratio of residuals =  0.00001   Maximum memory (B) =     1074")
    assert listing.conjugate_gradient_iterations(55, 0.0, 1007)[:15] == "  55 Iterations"


def run(tmp_path, solver, cycles=2, extra=()):
    base = probe.ins_text(ls_cycles=cycles)
    ins = base.replace("L.S. %d" % cycles, solver)
    if extra:
        ins = ins.replace("FVAR", "\n".join(extra) + "\nFVAR", 1)
    (tmp_path / "t.ins").write_text(ins)
    (tmp_path / "t.hkl").write_text(probe.hkl_text(base))
    old = os.getcwd()
    os.chdir(tmp_path)
    try:
        stream = io.StringIO()
        assert job.run("t", threads=1, stream=stream, flags={"t": 1}) == 0
    finally:
        os.chdir(old)
    return (tmp_path / "t.lst").read_text().splitlines(), stream.getvalue().splitlines()


def cycle_blocks(lst):
    """The lines from each `Weight =` line of a cycle to the two blank lines after its `Max. shift` line (the
    Weight line of the final calculation has no such line)."""
    blocks = []
    for i, line in enumerate(lst):
        if line.startswith(" Weight = "):
            k = next((j for j in range(i, len(lst)) if lst[j].startswith((" Max. shift = ", " Final Structure"))), None)
            if k is not None and lst[k].startswith(" Max. shift = "):
                blocks.append(lst[i: k + 3])
    return blocks


def test_a_cgls_cycle_has_the_lines_of_the_conjugate_gradients_and_no_mean_shift(tmp_path):
    lst, terminal = run(tmp_path, "CGLS 2")
    blocks = cycle_blocks(lst)[:2]
    assert len(blocks) == 2
    for block in blocks:
        # Weight, blank, the heading, the iterations, the shifts, blank, Max. shift, blank, blank
        assert block[1] == ""
        assert block[2] == " Conjugate gradient solution of sparse normal equations"
        # the figures of takanawa's own conjugate gradients
        assert re.fullmatch(r" *[1-9]\d* Iterations   Ratio of residuals =  \d\.\d{5}   Maximum memory \(B\) = *[1-9]\d*", block[3])
        assert re.fullmatch(r" Parameter shifts / values:     OSF -?\d\.\d{5}/\d\.\d{5}   FVAR  2  -?\d\.\d{5}/\d\.\d{5} ",
                            block[4])
        assert block[5] == "" and block[6].startswith(" Max. shift = ") and block[7:9] == ["", ""]
    assert not any("Mean shift/esd" in line for line in lst + terminal)
    # the terminal has the Max. shift line of the cycle and nothing of the conjugate gradients
    assert sum(line.startswith(" Max. shift = ") for line in terminal) == 2
    assert not any("Conjugate" in line or "Parameter shifts" in line for line in terminal)
    assert not any("shift/esd  parameter" in line or "Largest correlation" in line for line in lst)


def test_in_double_precision_the_full_matrix_is_solved_and_the_line_says_so(tmp_path, monkeypatch):
    monkeypatch.setenv("TAKANAWA_DOUBLE", "1")
    lst, _ = run(tmp_path, "CGLS 2")
    assert [line for line in lst if "Iterations" in line] == [
        "   1 Iterations   Ratio of residuals =  0.00000   Maximum memory (B) =        0"] * 2


def test_an_ls_cycle_keeps_its_mean_shift_line(tmp_path):
    lst, terminal = run(tmp_path, "L.S. 2")
    assert any(line.startswith(" Mean shift/esd = ") for line in lst)
    assert any(line.startswith(" Mean shift/esd = ") for line in terminal)
    assert not any("Conjugate" in line or "Parameter shifts" in line for line in lst)


def test_the_shifts_and_values_of_the_cgls_lines_follow_each_other(tmp_path):
    # the value after a cycle is the value before it plus its shift: OSF and FVAR 2 of the cycles
    lst, _ = run(tmp_path, "CGLS 3", cycles=3)
    rows = [re.findall(r"(-?\d\.\d{5})/(-?\d\.\d{5})", line)
            for line in lst if line.startswith(" Parameter shifts / values:")]
    assert len(rows) == 3
    for (osf_a, fvar_a), (osf_b, fvar_b) in zip(rows, rows[1:]):
        assert float(osf_b[1]) - float(osf_b[0]) == pytest.approx(float(osf_a[1]), abs=2e-5)
        assert float(fvar_b[1]) - float(fvar_b[0]) == pytest.approx(float(fvar_a[1]), abs=2e-5)
    # the free variable that the input gave (0.6) and the first shift
    assert float(rows[0][1][1]) - float(rows[0][1][0]) == pytest.approx(0.6, abs=2e-5)


def test_the_free_variables_that_no_atom_carries_are_listed_without_a_shift(tmp_path):
    lst, _ = run(tmp_path, "CGLS 2", extra=())
    text = probe.ins_text(ls_cycles=2).replace("FVAR 1.0 0.6", "FVAR 1.0 0.6 0.3 0.2")
    (tmp_path / "u").mkdir()
    (tmp_path / "u" / "t.ins").write_text(text.replace("L.S. 2", "CGLS 2"))
    (tmp_path / "u" / "t.hkl").write_text(probe.hkl_text(probe.ins_text(ls_cycles=2)))
    old = os.getcwd()
    os.chdir(tmp_path / "u")
    try:
        assert job.run("t", threads=1, stream=io.StringIO(), flags={"t": 1}) == 0
    finally:
        os.chdir(old)
    lines = (tmp_path / "u" / "t.lst").read_text().splitlines()
    k = next(i for i, line in enumerate(lines) if line.startswith(" Parameter shifts"))
    shifts = " ".join(lines[k: k + 2])
    assert "FVAR  3  0.00000/0.30000" in shifts and "FVAR  4  0.00000/0.20000" in shifts


def test_the_warning_of_the_cgls_instruction_names_the_figures_that_are_not_shelxls():
    ins = insfile.read(probe.ins_text(ls_cycles=2).replace("L.S. 2", "CGLS 2"))
    verdict = policy.check(ins)
    text = " ".join(verdict.warnings)
    assert "Warning: CGLS (line" in text and "takanawa's own conjugate gradients, not SHELXL's figures" in text
    assert "1, 0.00000 and 0 where takanawa solves the full matrix instead" in text
    assert (listing_values.CG_ITERATIONS, listing_values.CG_RATIO_OF_RESIDUALS, listing_values.CG_MEMORY) == (1, 0.0, 0)


def test_the_parameters_of_a_cycle_carry_the_shift_in_the_unit_of_the_value(tmp_path):
    # `change` of the OSF and FVAR rows of the cycle table is the shift of the cycle (value after - value before)
    base = probe.ins_text(ls_cycles=2)
    (tmp_path / "t.ins").write_text(base)
    (tmp_path / "t.hkl").write_text(probe.hkl_text(base))
    old = os.getcwd()
    os.chdir(tmp_path)
    try:
        result = job.refine_files(tmp_path / "t.ins", tmp_path / "t.hkl", tmp_path / "t.res", strict=True)
    finally:
        os.chdir(old)
    cycles = result.cycles
    rows = [{p.label: p for p in c.parameters if p.label in ("OSF", "FVAR")} for c in cycles]
    assert rows[0]["FVAR"].value - rows[0]["FVAR"].change == pytest.approx(0.6, abs=1e-9)
    for before, after in zip(rows, rows[1:]):
        for label in ("OSF", "FVAR"):
            assert after[label].value - after[label].change == pytest.approx(before[label].value, abs=1e-9)


@pytest.mark.parametrize("more, named", [(None, False), ("1", False), ("-1", False), ("1.5", False),
                                         ("0", True), ("2", True), ("3", True), ("-2", True)])
def test_the_conjugate_gradient_lines_are_named_for_a_more_that_was_not_seen(more, named):
    # the 35 listings of SHELXL with CGLS that were seen have MORE 1 (the default)
    text = probe.ins_text(ls_cycles=2).replace("L.S. 2", "CGLS 2")
    if more is not None:
        text = text.replace("HKLF 4", "MORE %s\nHKLF 4" % more)
    warnings = policy.check(insfile.read(text)).warnings
    assert any("CGLS with MORE" in warning and "MORE 1 only" in warning for warning in warnings) is named, warnings
