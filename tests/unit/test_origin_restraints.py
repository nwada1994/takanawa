"""The origin-fixing restraints of a polar space group, where SHELXL generates them (step L-6o,
docs/findings/listing-diagnostics.md, section 14): not with CGLS and not with an atom that has all three
coordinates fixed.  Then they are not counted (the number of the restrained GooF, the REM of the .res) and, with
the fixed atom, not added to the normal equations either (it holds the origin of every polar direction itself).
With CGLS the rows stay in the normal equations, which are singular along the polar axes without them.  Where
SHELXL generates them (a polar space group, L.S. 1 or more, no fixed atom) nothing changes.  An atom in an AFIX 1
group is not fixed for this (SHELXL generates the rows: section 14.5).  The fixed forms that are not verified are
refused in a polar space group with cycles: a fixed atom that a constraint moves, and fixed atoms of occupancy 0
alone (section 14.5)."""

import io
import math
import re

import pytest

from takanawa import job, listing_values, origin
from takanawa.shelx import build

from test_listing_diagnostics import polar_text

GOOF = re.compile(r"Restrained GooF =\s*[\d.]+ for\s+(\d+) restraints")
REM = re.compile(r"REM\s+(\d+) parameters refined using\s+(\d+) restraints")
SINGULAR = "the normal matrix of the final structure is singular"


def refinement(tmp_path, cycles=3, **kwargs):
    import probe
    ins = polar_text(cycles=cycles, **kwargs)
    (tmp_path / "x.ins").write_text(ins, encoding="latin-1")
    (tmp_path / "x.hkl").write_text(probe.hkl_text(ins), encoding="latin-1")
    return job.refine_files(tmp_path / "x.ins")


def run(tmp_path, name="x", cycles=3, damp0=False, **kwargs):
    """(name.lst, standard output, name.res) of takanawa on the polar structure of polar_text."""
    import probe
    ins = polar_text(cycles=cycles, **kwargs)
    if damp0:
        ins = ins.replace("WGHT ", "DAMP 0 15\nWGHT ", 1)
    (tmp_path / (name + ".ins")).write_text(ins, encoding="latin-1")
    (tmp_path / (name + ".hkl")).write_text(probe.hkl_text(ins), encoding="latin-1")
    stream = io.StringIO()
    job.run(str(tmp_path / name), threads=1, stream=stream)
    return ((tmp_path / (name + ".lst")).read_text(encoding="latin-1"), stream.getvalue(),
            (tmp_path / (name + ".res")).read_text(encoding="latin-1"))


@pytest.fixture
def spy(monkeypatch):
    """The calls of the origin-fixing restraint that goes into the normal equations of a cycle (CGLS takes its rows without
    adding them to a matrix, cg.py)."""
    calls = []
    rows = origin.OriginRows.rows

    def spy_rows(self, *args):
        calls.append(1)
        return rows(self, *args)

    monkeypatch.setattr(origin.OriginRows, "rows", spy_rows)
    return calls


# (instructions of polar_text, rows go into the normal equations, rows are counted)
KINDS = {
    "full matrix": ({}, True, True),
    "CGLS": ({"cgls": True}, True, False),
    "fixed atom": ({"fixed_atom": True}, False, False),
    "CGLS and a fixed atom": ({"cgls": True, "fixed_atom": True}, False, False),
    "AFIX 1 group": ({"afix1": True}, True, True),
}


@pytest.mark.parametrize("group, directions", [("P1", 3), ("P21", 1), ("PC", 2)])
@pytest.mark.parametrize("kind", list(KINDS))
def test_the_origin_restraints_are_counted_where_shelxl_generates_them(tmp_path, group, directions, kind):
    kwargs, in_matrix, counted = KINDS[kind]
    r = refinement(tmp_path, group=group, **kwargs).refinement
    assert r.n_origin_fixing == directions          # the polar directions of the space group, as ever
    assert r.origin_rows_in_matrix is in_matrix
    assert r.origin_restraints_counted is counted
    assert r.n_restraints == (directions if counted else 0)


@pytest.mark.parametrize("group", ["P1", "P21", "PC"])
@pytest.mark.parametrize("kind", list(KINDS))
def test_the_rows_go_into_the_normal_equations_only_without_a_fixed_atom(tmp_path, spy, group, kind):
    kwargs, in_matrix, _ = KINDS[kind]
    refinement(tmp_path, cycles=2, group=group, **kwargs)
    assert bool(spy) is in_matrix


@pytest.mark.parametrize("group, directions", [("P1", 3), ("P21", 1), ("PC", 2)])
@pytest.mark.parametrize("kind", list(KINDS))
def test_the_number_in_the_listing_and_in_the_res_is_the_number_that_is_counted(tmp_path, group, directions, kind):
    kwargs, _, counted = KINDS[kind]
    lst, _, res = run(tmp_path, group=group, **kwargs)
    expected = directions if counted else 0
    numbers = [int(n) for n in GOOF.findall(lst)]
    assert len(numbers) == 4                            # three cycles and the final calculation
    assert set(numbers) == {expected}
    assert [int(n) for _, n in REM.findall(res)] == [expected]


def test_a_restraint_of_the_input_is_counted_with_or_without_the_origin_ones(tmp_path):
    def with_dfix(**kwargs):
        text = polar_text(**kwargs).replace("HKLF 4", "DFIX 2.0 0.02 CO1 O1\nHKLF 4")
        return text

    import probe
    counts = {}
    for name, kwargs in (("plain", {}), ("fixed", {"fixed_atom": True}), ("cgls", {"cgls": True})):
        ins = with_dfix(**kwargs)
        path = tmp_path / (name + ".ins")
        path.write_text(ins, encoding="latin-1")
        (tmp_path / (name + ".hkl")).write_text(probe.hkl_text(ins), encoding="latin-1")
        counts[name] = job.refine_files(path).refinement.n_restraints
    assert counts == {"plain": 1 + 3, "fixed": 1, "cgls": 1}


def test_a_polar_input_without_a_cycle_counts_no_origin_restraint(tmp_path):
    r = refinement(tmp_path, cycles=0).refinement
    assert r.n_origin_fixing == 3 and r.n_restraints == 0


def test_nothing_changes_in_a_space_group_that_is_not_polar(tmp_path):
    import probe
    ins = probe.ins_text(ls_cycles=2).replace("CO1 5 0.10000 0.20000 0.30000", "CO1 5 10.10000 10.20000 10.30000")
    (tmp_path / "x.ins").write_text(ins, encoding="latin-1")
    (tmp_path / "x.hkl").write_text(probe.hkl_text(ins), encoding="latin-1")
    r = job.refine_files(tmp_path / "x.ins").refinement
    assert r.n_origin_fixing == 0 and r.n_restraints == 0


@pytest.mark.parametrize("group", ["P1", "P21", "PC"])
def test_the_atom_with_all_coordinates_fixed_holds_the_origin_the_matrix_is_not_singular(tmp_path, group):
    lst, terminal, res = run(tmp_path, cycles=8, group=group, fixed_atom=True)
    assert SINGULAR not in lst and "Warning: Floating origin" not in terminal
    result = refinement(tmp_path, cycles=8, group=group, fixed_atom=True)
    assert result.cycles[-1].max_shift_over_su < 0.05
    su = result.refinement.full_covariance()                 # built, with a finite diagonal
    assert all(math.isfinite(v) for v in su)
    # the fixed atom stays where the input put it
    assert re.search(r"(?m)^CO1\s+5\s+10\.10000\d*\s+10\.20000\d*\s+10\.30000\d*\s", res)


@pytest.mark.parametrize("group", ["P1", "P21", "PC"])
def test_cgls_converges_with_the_origin_rows_that_are_kept_and_not_counted(tmp_path, group):
    result = refinement(tmp_path, cycles=8, group=group, cgls=True)
    assert result.cycles[-1].max_shift_over_su < 0.05
    assert result.refinement.n_restraints == 0
    lst, terminal, _ = run(tmp_path, name="y", cycles=8, group=group, cgls=True)
    assert SINGULAR not in lst
    assert terminal.count("Floating origin restraints: with CGLS SHELXL generates no origin-fixing restraint") == 1


def test_cgls_without_damping_still_solves_because_the_origin_rows_are_kept(tmp_path):
    """Without the rows the normal matrix of a P1 structure is singular along the 3 polar directions; with DAMP 0
    nothing damps them (the default DAMP 0.7 does in the cycles), and the Cholesky factorisation of scitbx fails
    (SCITBX_ASSERT(!cholesky.failure), found with the rows left out; findings listing-diagnostics.md, 14.4)."""
    import probe
    ins = polar_text(cycles=4, group="P1", cgls=True).replace("WGHT ", "DAMP 0 15\nWGHT ", 1)
    (tmp_path / "x.ins").write_text(ins, encoding="latin-1")
    (tmp_path / "x.hkl").write_text(probe.hkl_text(ins), encoding="latin-1")
    result = job.refine_files(tmp_path / "x.ins")
    assert result.refinement.origin_rows_in_matrix and not result.refinement.origin_restraints_counted
    assert len(result.cycles) == 4 and result.cycles[-1].max_shift_over_su < 0.1
    lst, _, _ = run(tmp_path, name="y", cycles=4, group="P1", cgls=True, damp0=True)
    assert "RuntimeError" not in lst


@pytest.mark.parametrize("kwargs, expected", [
    ({}, True), ({"group": "P21"}, True), ({"cgls": True}, False), ({"fixed_atom": True}, False),
    ({"cgls": True, "fixed_atom": True}, False), ({"cycles": 0}, True), ({"afix1": True}, True)])
def test_the_condition_in_listing_values(kwargs, expected):
    ins = build.build(polar_text(**kwargs)).ins
    assert listing_values.origin_restraints_generated(ins) is expected


# ---- the fixed forms that are not verified (step L-6o, section 14.5) ---------------------------------------------

FIXED_H3A = ("H3A 2 0.64053 0.43182 0.61692 11.0 -1.5", "H3A 2 10.64053 10.43182 10.61692 11.0 -1.5")
FIXED_CO1_ZERO = ("CO1 5 0.10000 0.20000 0.30000 11.0", "CO1 5 10.10000 10.20000 10.30000 10.0")
FIXED_O1 = ("O1 4 0.05000 0.30000 0.40000 11.0", "O1 4 10.05000 10.30000 10.40000 11.0")
FIXED_O2A = ("O2A 4 0.62000 0.40000 0.10000 21.0 0.05", "O2A 4 10.62000 10.40000 10.10000 21.0 0.05")
FIXED_O2B = ("O2B 4 0.69000 0.40000 0.10000 -21.0 0.06", "O2B 4 10.69000 10.40000 10.10000 -21.0 0.06")


def rigid_fixed(text):
    """C2 and C3 in an AFIX 66 rigid group (C2 the pivot, C3 moved by the group) with the coordinates of C3 fixed."""
    lines = text.split("\n")
    i2 = next(i for i, line in enumerate(lines) if line.startswith("C2 "))
    assert lines[i2 + 1].startswith("C3 ")
    lines[i2 + 1] = lines[i2 + 1].replace("C3 1 0.60200", "C3 1 10.60200", 1).replace(
        "0.35000 0.60000", "10.35000 10.60000", 1)
    return "\n".join(lines[:i2] + ["AFIX 66", lines[i2], lines[i2 + 1], "AFIX 0"] + lines[i2 + 2:])


def refused(text):
    return [u for u in build.build(text).unsupported if "fully fixed" in u]


def refine_text(tmp_path, text, name="x"):
    import probe
    (tmp_path / (name + ".ins")).write_text(text, encoding="latin-1")
    (tmp_path / (name + ".hkl")).write_text(probe.hkl_text(text), encoding="latin-1")
    return job.refine_files(tmp_path / (name + ".ins"))


@pytest.mark.parametrize("group", ["P1", "P21", "PC", "P2(1)/c"])
@pytest.mark.parametrize("kwargs", [{}, {"cgls": True}], ids=["L.S.", "CGLS"])
def test_a_fixed_atom_that_an_afix_constraint_moves_is_refused_with_cycles_in_any_space_group(group, kwargs):
    # the riding H of AFIX 137 with its three coordinates fixed: accepted by build, but the refinement stops
    # (KeyError in the parameter names) in a polar and in a non-polar space group alike, so the form is refused
    # (section 14.5).  P2(1)/c is the probe's own centrosymmetric group.
    import probe
    if group == "P2(1)/c":
        text = probe.ins_text(ls_cycles=3).replace(*FIXED_H3A)
        if kwargs:
            text = text.replace("L.S. 3\n", "CGLS 3\n")
    else:
        text = polar_text(group=group, **kwargs).replace(*FIXED_H3A)
    assert FIXED_H3A[1] in text
    messages = refused(text)
    assert len(messages) == 1 and "H3A" in messages[0] and "moves" in messages[0], messages


@pytest.mark.parametrize("group", ["P1", "P2(1)/c"])
def test_a_fixed_atom_of_a_rigid_group_after_its_pivot_is_refused_with_cycles(group):
    import probe
    text = probe.ins_text(ls_cycles=3) if group == "P2(1)/c" else polar_text(cycles=3)
    assert "C3 1 0.60200" in text
    messages = refused(rigid_fixed(text))
    assert len(messages) == 1 and "C3" in messages[0] and "moves" in messages[0], messages
    assert refused(rigid_fixed(probe.ins_text(ls_cycles=0))) == []


@pytest.mark.parametrize("fixed", [FIXED_H3A], ids=["riding H3A"])
def test_a_fixed_atom_that_a_constraint_moves_is_not_refused_without_cycles(fixed):
    import probe
    text = probe.ins_text(ls_cycles=0).replace(*fixed)
    assert fixed[1] in text
    assert refused(text) == []


def test_the_occupancy_zero_refusal_is_for_polar_space_groups_with_cycles():
    import probe
    no_cycles = polar_text(cycles=0)
    assert refused(no_cycles.replace(*FIXED_CO1_ZERO)) == []
    not_polar = probe.ins_text(ls_cycles=3).replace(*FIXED_CO1_ZERO)
    assert refused(not_polar) == []
    assert len(refused(polar_text(cycles=3).replace(*FIXED_CO1_ZERO))) == 1


@pytest.mark.parametrize("group", ["P1", "P21", "PC"])
def test_a_fixed_atom_of_occupancy_zero_alone_is_refused_in_a_polar_space_group_with_cycles(group):
    messages = refused(polar_text(group=group, cycles=3).replace(*FIXED_CO1_ZERO))
    assert len(messages) == 1 and "occupancy 0" in messages[0] and "CO1" in messages[0], messages


def test_an_occupancy_zero_atom_next_to_a_fixed_atom_that_holds_the_origin_is_accepted(tmp_path):
    text = polar_text(cycles=8).replace(*FIXED_CO1_ZERO).replace(*FIXED_O1)
    assert refused(text) == []
    result = refine_text(tmp_path, text)
    assert result.refinement.origin_rows_in_matrix is False
    assert result.cycles[-1].max_shift_over_su < 0.05


@pytest.mark.parametrize("fixed", [FIXED_O2A, FIXED_O2B], ids=["PART 1", "negative PART 2"])
def test_a_fixed_part_atom_of_a_nonzero_occupancy_holds_the_origin_and_is_accepted(tmp_path, fixed):
    text = polar_text(cycles=8).replace(*fixed)
    assert fixed[1] in text
    assert refused(text) == []
    result = refine_text(tmp_path, text)
    assert result.refinement.origin_rows_in_matrix is False and result.refinement.n_restraints == 0
    assert result.cycles[-1].max_shift_over_su < 0.05
