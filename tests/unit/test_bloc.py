"""BLOC: the block that each cycle refines (docs/findings/bloc.md).  Made-up structures only; what SHELXL does with the
same inputs is in tests/shelxl/test_bloc_shelxl.py."""

import io
import re
import sys
from pathlib import Path

import numpy as np
import pytest
from cctbx.array_family import flex

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts" / "dev"))

import eadp_special_synth as S                                      # noqa: E402
from takanawa import blocked, gpu_matrix, job, refine               # noqa: E402
from takanawa.shelx import bloc, insfile                            # noqa: E402

A = S.Atom
ATOMS = [A("C1", "C", (0.11, 0.22, 0.13)), A("C2", "C", (0.31, 0.12, 0.43)), A("C3", "C", (0.21, 0.52, 0.23)),
         A("C4", "C", (0.61, 0.32, 0.73)), A("C5", "C", (0.81, 0.72, 0.33))]


def text(instructions, ls=1, method="L.S.", moved=0.0):
    """An .ins of ATOMS, every atom `moved` in x from where the data have it."""
    atoms = [A(a.name, a.element, (a.xyz[0] + moved, a.xyz[1], a.xyz[2])) for a in ATOMS]
    return S.ins("p-1", atoms, instructions=instructions, ls=ls, method=method)


def blocks(*instructions):
    return insfile.read(text(list(instructions))).bloc


def test_the_numbers_and_the_names_of_the_blocks():
    found = blocks("BLOC 1 C1 C2", "BLOC -2", "BLOC C3 3")
    assert found.period == 3
    assert (found.block(1).positions, found.block(1).adps) == ({0, 1}, set())
    assert (found.block(2).positions, found.block(2).adps) == (set(), {0, 1, 2, 3, 4})
    assert (found.block(3).positions, found.block(3).adps) == ({2}, set())
    assert found.block(4) == found.block(1)


def test_two_numbers_name_positions_and_adps_and_ranges_take_every_atom_between():
    found = blocks("BLOC 1 -1 C2 > C4", "BLOC 2 LAST")
    assert found.block(1).positions == found.block(1).adps == {1, 2, 3}
    assert found.block(2).positions == {4}


@pytest.mark.parametrize("line, period", [("BLOC 1.5 C1", 2), ("BLOC 2.7 C1", 3), ("BLOC 1.2 C1", 1)])
def test_a_number_is_rounded(line, period):
    assert blocks(line).period == period


@pytest.mark.parametrize("line", ["BLOC", "BLOC C1", "BLOC 0 C1"])
def test_no_number_is_no_block(line):
    assert blocks(line) is None


@pytest.mark.parametrize("line, message", [
    ("BLOC 1 2 3 C1", "WRONG NUMBER OF NUMERICAL PARAMETERS"),
    ("BLOC 1 C9", "Bad BLOC instruction"),
    ("BLOC 1 $C", "Bad BLOC instruction"),
    ("BLOC 1 C1_0", "Bad BLOC instruction"),
    ("BLOC_3 1", "Bad BLOC_3 instruction"),
    ("BLOC_XXX 1", "Bad BLOC_XXX instruction"),
    ("BLOC_* 1 C1", "Bad BLOC instruction"),
    ("BLOC 1 C2 < C1", "< NOT ALLOWED HERE"),
    ("BLOC 1 C3 > C1", "takanawa does not read a BLOC range that runs backwards"),
])
def test_the_forms_that_stop(line, message):
    with pytest.raises(insfile.ShelxError, match=message.replace("*", r"\*")):
        blocks(line)


def test_a_block_that_splits_a_riding_or_a_rigid_group_stops():
    ins = insfile.read(text([]))
    block = bloc.Block(1, frozenset({1}), frozenset())
    assert bloc.cycle_error(ins, block, [], [(0, 1)]) == "C2 CANNOT RIDE"
    assert bloc.cycle_error(ins, block, [(0, 1)], []) == "NO PIVOT ATOM FOR RIGID GROUP CONTAINING C2"
    whole = bloc.Block(1, frozenset({0, 1}), frozenset())
    assert bloc.cycle_error(ins, whole, [(0, 1)], [(0, 1)]) is None


def run(directory, ins_text):
    directory.mkdir(parents=True, exist_ok=True)
    (directory / "x.ins").write_text(ins_text, encoding="latin-1")
    (directory / "x.hkl").write_text(S.data("p-1", ATOMS), encoding="latin-1")
    return job.refine_files(directory / "x.ins")


@pytest.mark.parametrize("lines, matrix", [([], "full"), (["BLOC 1"], "fullcycle"),
                                          (["BLOC 1 -1 C1 > C3", "BLOC 2 -2 C4 > C5"], "fullcycle")])
def test_the_matrix_type_of_the_cif(tmp_path, lines, matrix):
    (tmp_path / "x.ins").write_text(text(["ACTA"] + lines, ls=1), encoding="latin-1")
    (tmp_path / "x.hkl").write_text(S.data("p-1", ATOMS), encoding="latin-1")
    assert job.run(tmp_path / "x", threads=1, stream=io.StringIO()) == 0
    found = re.findall(r"_refine_ls_matrix_type\s+(\S+)", (tmp_path / "x.cif").read_text(encoding="latin-1"))
    assert found == [matrix]


def parameters(result):
    """(x, y, z) and (U) of every atom."""
    scatterers = result.refinement.model.xray_structure.scatterers()
    return np.array([s.site for s in scatterers]), np.array([s.u_star for s in scatterers])


def start(ins_text):
    from takanawa.shelx import build
    scatterers = build.build(ins_text).xray_structure.scatterers()
    return np.array([s.site for s in scatterers]), np.array([s.u_star for s in scatterers])


def test_a_cycle_changes_only_its_block(tmp_path):
    ins_text = text(["BLOC 1 C1 C2", "BLOC -2 C3"], ls=1, moved=0.003)
    sites0, u0 = start(ins_text)
    sites, u = parameters(run(tmp_path / "a", ins_text))
    assert (np.abs(sites[:2] - sites0[:2]).max(axis=1) > 1e-4).all()
    assert np.allclose(sites[2:], sites0[2:], rtol=0, atol=1e-12) and np.allclose(u, u0, rtol=0, atol=1e-12)
    ins_text = text(["BLOC 1 C1 C2", "BLOC -2 C3"], ls=2, moved=0.003)
    result = run(tmp_path / "b", ins_text)
    sites2, u2 = parameters(result)
    assert np.allclose(sites2, sites, rtol=0, atol=1e-12)                   # cycle 2 refines the U of C3 only
    assert np.abs(u2[2] - u0[2]).max() > 0 and np.allclose(np.delete(u2, 2, 0), np.delete(u0, 2, 0), rtol=0, atol=1e-12)
    assert [c.n_used for c in result.cycles] == [7, 7]                      # OSF and 6 (x y z of two, U of one)
    assert [(c.shift_sites, c.shift_u) for c in result.cycles] == [(True, False), (False, True)]


def test_a_cycle_of_bloc_takes_three_quarters_of_the_shifts(tmp_path, monkeypatch):
    # as SHELXL in every cycle of BLOC (without BLOC takanawa takes all of them: spec D-10); in double, as the two runs make their
    # matrices in different precisions otherwise
    monkeypatch.setenv("TAKANAWA_DOUBLE", "1")
    sites0, u0 = start(text([], moved=0.003))
    full = parameters(run(tmp_path / "full", text([], ls=1, moved=0.003)))
    split = parameters(run(tmp_path / "split", text(["BLOC 1 -1"], ls=1, moved=0.003)))
    for first, all_of_it, taken in zip((sites0, u0), full, split):
        assert np.abs(all_of_it - first).max() > 1e-5
        np.testing.assert_allclose(taken - first, 0.75 * (all_of_it - first), rtol=0, atol=1e-10)


def test_a_cycle_that_no_instruction_names_moves_no_atom(tmp_path):
    ins_text = text(["BLOC 2 C1"], ls=1, moved=0.003)
    sites0, u0 = start(ins_text)
    result = run(tmp_path, ins_text)
    sites, u = parameters(result)
    assert np.allclose(sites, sites0, rtol=0, atol=1e-12) and np.allclose(u, u0, rtol=0, atol=1e-12)
    assert result.cycles[0].n_used == 1


@pytest.mark.parametrize("method", ["L.S.", "CGLS"])
def test_converged_blocks_give_the_full_matrix(tmp_path, method):
    full = run(tmp_path / "full", text([], ls=30, moved=0.003))
    split = run(tmp_path / "split",
                text(["BLOC 1 -1 C1 > C3", "BLOC 2 -2 C4 > C5"], ls=80, method=method, moved=0.003))
    for a, b in zip(parameters(full), parameters(split)):
        assert np.allclose(a, b, rtol=0, atol=2e-6)


def test_the_su_are_those_of_the_cycles_that_refined_the_atom(tmp_path):
    result = run(tmp_path, text(["BLOC 1 -1 C1 C2"], ls=2, moved=0.001))
    su = np.sqrt(np.asarray(result.refinement.full_covariance().matrix_packed_u_diagonal()))
    pm = result.refinement.model.xray_structure.parameter_map()
    assert min(su[pm[i].site] for i in (0, 1)) > 0
    assert max(su[pm[i].site] for i in (2, 3, 4)) == 0
    graph_refined = result.refinement.block_sites()
    assert graph_refined and not graph_refined[0].sites_covariance([2, 3]).as_numpy_array().any()


def test_the_unnamed_atoms_of_a_rigid_group_stay(tmp_path):
    lines = text(["BLOC 1 C1 C2"], ls=1, moved=0.003).split("\n")
    first = next(k for k, line in enumerate(lines) if line.startswith("C1 "))
    lines.insert(first, "AFIX 6")
    after = next(k for k, line in enumerate(lines) if line.startswith("C4 "))
    lines.insert(after, "AFIX 0")
    ins_text = "\n".join(lines)
    sites0, _ = start(ins_text)
    sites, _ = parameters(run(tmp_path, ins_text))
    assert (np.abs(sites[:2] - sites0[:2]).max(axis=1) > 1e-5).all()
    assert np.allclose(sites[2:], sites0[2:], rtol=0, atol=1e-12)


def test_the_unnamed_hydrogen_atoms_of_a_riding_group_stay(tmp_path):
    # (the hydrogen atoms have coordinates and AFIX 3, m = 0: the block of the x y z of C1 alone does not move them with it)
    lines = text(["BLOC 1 C1"], ls=1, moved=0.003).split("\n")
    after = next(k for k, line in enumerate(lines) if line.startswith("C2 "))
    lines[after:after] = ["AFIX 3", "H1A 1 0.17 0.22 0.13 11 -1.2", "H1B 1 0.11 0.30 0.13 11 -1.2", "AFIX 0"]
    ins_text = "\n".join(lines)
    sites0, _ = start(ins_text)
    sites, _ = parameters(run(tmp_path, ins_text))
    assert np.abs(sites[0] - sites0[0]).max() > 1e-5
    assert np.allclose(sites[1:3], sites0[1:3], rtol=0, atol=1e-12)


@pytest.mark.parametrize("value, taken", [(1.0, (2,)), (float("nan"), ()), (float("inf"), ())])
def test_a_matrix_with_a_value_that_is_not_finite_keeps_its_columns(value, taken):
    # (else every column would be taken out and the cycle would go on with shifts of 0: it is to fail as without BLOC)
    packed = flex.double([value, 0, 0, 1, 0, 0])      # the upper triangle of order 3, packed; the column of parameter 3 is 0
    right_hand_side = flex.double([1, 2, 3])
    assert refine._regularize_unidentifiable_columns(packed, right_hand_side, fixed=np.array([2])) == taken
    assert list(right_hand_side) == [1, 2, 0 if taken else 3]


def warnings_of(directory, instructions, ls=4):
    """The warnings of BLOC of a run of ATOMS with `instructions`."""
    directory.mkdir(parents=True, exist_ok=True)
    (directory / "x.ins").write_text(text(instructions, ls=ls, moved=0.001), encoding="latin-1")
    (directory / "x.hkl").write_text(S.data("p-1", ATOMS), encoding="latin-1")
    got = []
    job.refine_files(directory / "x.ins", warn=got.append)
    return [message for message in got if "BLOC" in message]


def test_the_warning_of_the_u_of_an_eadp_atom_without_the_x_y_z_of_the_first(tmp_path):
    # the ordinary way to write it: every atom in both blocks, and SHELXL goes wrong in the block of the U
    got = warnings_of(tmp_path, ["EADP C1 C2", "BLOC 1", "BLOC -2"])
    assert len(got) == 1 and "the U of C2, tied by EADP to C1, in a cycle without the x y z of C1" in got[0]
    assert "SHELXL 2025/1" in got[0]


def test_the_warning_of_an_eadp_group_that_the_blocks_split(tmp_path):
    got = warnings_of(tmp_path, ["EADP C1 C2", "BLOC 1 -1 C1 C3", "BLOC 2 -2 C2 C4 C5"])
    split = [message for message in got if "name them in the same block" in message]
    assert len(split) == 1 and "the U of C1 without that of C2" in split[0]


@pytest.mark.parametrize("instructions", [["BLOC 1 -1 C1 C2 C3", "BLOC 2 -2 C4 C5"], ["BLOC 1 -1 C1 > C5"]])
def test_no_warning_where_each_block_is_what_it_says(tmp_path, instructions):
    assert warnings_of(tmp_path, ["EADP C1 C2", *instructions]) == []


def test_the_departures_of_a_riding_hydrogen_atom_and_of_eadp():
    lines = text([]).split("\n")
    after = next(k for k, line in enumerate(lines) if line.startswith("C3 "))
    lines[after:after] = ["AFIX 43", "H2 1 0.3 0.2 0.5 11 -1.2", "AFIX 0"]
    ins = insfile.read("\n".join(lines))
    names = [atom.name for atom in ins.atoms]
    h, c2 = names.index("H2"), names.index("C2")
    assert bloc.departures(ins, bloc.Block(1, frozenset({h}), frozenset()), [(h,)]) == [("riding", ("H2", "C2"))]
    assert bloc.departures(ins, bloc.Block(1, frozenset({h, c2}), frozenset()), [(h,)]) == []


def refinement_of(directory, ins_text, cell="p-1"):
    directory.mkdir(parents=True, exist_ok=True)
    (directory / "x.ins").write_text(ins_text, encoding="latin-1")
    (directory / "x.hkl").write_text(S.data(cell, ATOMS), encoding="latin-1")
    return job.refine_files(directory / "x.ins").refinement


def left_behind(instructions, afix):
    """The departures of the blocks of `instructions`, with two hydrogen atoms (one for AFIX 43) of AFIX `afix` on C1."""
    lines = text(instructions).split("\n")
    after = next(k for k, line in enumerate(lines) if line.startswith("C2 "))
    hydrogens = ["H1A 1 0.17 0.22 0.13 11 -1.2", "H1B 1 0.11 0.30 0.13 11 -1.2"][:1 if afix == 43 else 2]
    lines[after:after] = ["AFIX %d" % afix, *hydrogens, "AFIX 0"]
    ins = insfile.read("\n".join(lines))
    return [case for number in range(1, ins.bloc.period + 1)
            for case in bloc.departures(ins, ins.bloc.block(number), [])]


@pytest.mark.parametrize("afix", [3, 4, 7, 138])
def test_a_warning_where_a_hydrogen_atom_is_left_behind(afix):
    assert left_behind(["BLOC 1 C1"], afix) == [("unnamed", ("C1", "H1A"))]
    assert left_behind(["BLOC 1 C1 H1A"], afix) == [("unnamed", ("C1", "H1B"))]


@pytest.mark.parametrize("instructions, afix", [
    (["BLOC 1 C1"], 43), (["BLOC 1 C1"], 137),          # (placed anew at the end)
    (["BLOC 1 C1 > H1B"], 3), (["BLOC 1", "BLOC -2"], 3), (["BLOC 1 -1 C2"], 3), (["BLOC -1 C1"], 3)])
def test_no_warning_where_no_hydrogen_atom_is_left_behind(instructions, afix):
    assert left_behind(instructions, afix) == []


@pytest.mark.parametrize("instructions, expected", [
    (["BLOC 1 C1 > C4"], [("rigid", ("C1", "C5"))]), (["BLOC 1 C1 > C5"], []), (["BLOC 1", "BLOC -2"], [])])
def test_a_warning_where_a_block_names_a_part_of_a_rigid_group(instructions, expected):
    lines = text(instructions).split("\n")
    first = next(k for k, line in enumerate(lines) if line.startswith("C1 "))
    lines.insert(first, "AFIX 66")
    lines.insert(next(k for k, line in enumerate(lines) if line.startswith("HKLF")), "AFIX 0")
    ins = insfile.read("\n".join(lines))
    assert [case for number in range(1, ins.bloc.period + 1)
            for case in bloc.departures(ins, ins.bloc.block(number), [])] == expected


def test_the_words_of_the_warnings_of_the_atoms_left_behind(tmp_path):
    lines = text(["BLOC 1 C1"], ls=1).split("\n")
    after = next(k for k, line in enumerate(lines) if line.startswith("C2 "))
    lines[after:after] = ["AFIX 3", "H1A 1 0.17 0.22 0.13 11 -1.2", "H1B 1 0.11 0.30 0.13 11 -1.2", "AFIX 0"]
    got = refinement_of(tmp_path / "riding", "\n".join(lines)).bloc_warnings(1)
    assert got == ["Warning: BLOC refines C1 without H1A, which rides on it: H1A is not moved with it, as in SHELXL, and "
                   "may no longer fit C1; name them in the same block"]
    lines = text(["BLOC 1 C1 > C4"], ls=1).split("\n")
    first = next(k for k, line in enumerate(lines) if line.startswith("C1 "))
    lines.insert(first, "AFIX 6")
    lines.insert(next(k for k, line in enumerate(lines) if line.startswith("HKLF")), "AFIX 0")
    got = refinement_of(tmp_path / "rigid", "\n".join(lines)).bloc_warnings(1)
    assert len(got) == 1 and "BLOC refines C1 without C5 of the same rigid group" in got[0]


@pytest.mark.parametrize("how", ["10 + p", "AFIX 1"])
def test_an_atom_with_fixed_coordinates_does_not_split_a_block(tmp_path, how):
    # (C5 has no x y z to refine: the block of the four other atoms has the coordinates of every atom that has any)
    atoms = [*ATOMS[:4], A("C5", "C", ATOMS[4].xyz, codes={"x": "10.81", "y": "10.72", "z": "10.33"})
             if how == "10 + p" else ATOMS[4]]
    lines = S.ins("p21", atoms, instructions=["BLOC 1 C1 > C4"], ls=1).split("\n")
    if how == "AFIX 1":
        lines.insert(next(k for k, line in enumerate(lines) if line.startswith("C5 ")), "AFIX 1")
        lines.insert(next(k for k, line in enumerate(lines) if line.startswith("HKLF")), "AFIX 0")
    refinement = refinement_of(tmp_path, "\n".join(lines), cell="p21")
    assert not refinement._blocks_split_the_coordinates(1)


def test_the_cycle_with_the_largest_variances_of_the_coordinates_is_kept():
    su = blocked.CycleSu()
    names = (("x", "C1"), ("U", "C1"))
    moving = [True, False]
    # cycle 1 has the larger variance of x, cycle 3 the much larger one of U (and a smaller one of x)
    su.add(1, "a", names, np.diag([4e-6, 1e-4]), None, moving)
    su.add(3, "a", names, np.diag([3e-6, 9e-4]), None, moving)
    assert [matrix[0, 0] for _, matrix, _ in su.blocks(names)] == [4e-6, 3e-6]     # cycle 1 (the largest) and cycle 3 (the last)
    su.add(5, "a", names, np.diag([5e-6, 1e-4]), None, moving)
    assert [matrix[0, 0] for _, matrix, _ in su.blocks(names)] == [5e-6]
    assert blocked.positional(("x", "C1"), (0, "x")) and blocked.positional(("tors", "H1"), (1, "tors"))
    assert not blocked.positional(("U11", "C1"), (0, "u11")) and not blocked.positional(("FVAR", "2"), (0, "occ"))
    assert not blocked.positional(("EXTI", ""), None)


@pytest.mark.parametrize("p, columns", [(1, [0]), (7, [0, 3, 6]), (9, [1, 2, 3, 4, 5, 7]), (12, list(range(12)))])
def test_the_places_of_the_projection_on_the_card(p, columns):
    # every element of the upper triangle in a row or column that is taken out, once: the floor on the diagonal, else 0
    places, values = gpu_matrix.projected_places(np.array(columns, dtype=np.int64), 2.5, p)
    expected = {}
    for column in columns:
        for other in range(p):
            row, across = sorted((column, other))
            expected[int(gpu_matrix.d_places(row, np.array([across]), p)[0])] = 2.5 if row == across else 0.0
    assert places.size == len(expected)
    assert dict(zip(places.tolist(), values.tolist())) == expected


def test_the_warning_of_blocks_in_a_polar_space_group(tmp_path):
    def messages(directory, lines):
        directory.mkdir()
        (directory / "x.ins").write_text(S.ins("p21", ATOMS, instructions=lines, ls=2), encoding="latin-1")
        (directory / "x.hkl").write_text(S.data("p21", ATOMS), encoding="latin-1")
        got = []
        job.refine_files(directory / "x.ins", warn=got.append)
        return [message for message in got if "polar space group" in message]

    assert len(messages(tmp_path / "split", ["BLOC 1 -1 C1 C2", "BLOC 2 -2 C3 > C5"])) == 1
    assert messages(tmp_path / "whole", ["BLOC 1 C1 > C5", "BLOC -2"]) == []
    assert warnings_of(tmp_path / "centric", ["BLOC 1 -1 C1 C2", "BLOC 2 -2 C3 > C5"]) == []


def test_blocks_of_a_polar_space_group_converge_to_the_full_matrix(tmp_path):
    # the second block starts 0.002 (0.018 A) away along the polar axis from where the first one puts it: only the data
    # fix that, and the origin's row of a block must not hold it there (SHELXL 2025/1 does where the block has a heavy atom)
    atoms = [A("BR1", "Br", (0.11, 0.22, 0.13)), *ATOMS[1:4], A("S1", "S", (0.81, 0.72, 0.33))]
    data = S.data("p21", atoms)
    started = [A(a.name, a.element, (a.xyz[0], a.xyz[1] + (0.002 if k > 1 else 0), a.xyz[2]))
               for k, a in enumerate(atoms)]

    def sites(directory, lines, cycles):
        directory.mkdir()
        (directory / "x.ins").write_text(S.ins("p21", started, instructions=lines, ls=cycles), encoding="latin-1")
        (directory / "x.hkl").write_text(data, encoding="latin-1")
        found = parameters(job.refine_files(directory / "x.ins"))[0]
        return found - [0, found[0][1], 0]          # (the origin is free: relative to the first atom)

    full = sites(tmp_path / "full", [], 30)
    split = sites(tmp_path / "split", ["BLOC 1 -1 BR1 C2", "BLOC 2 -2 C3 C4 S1"], 60)
    assert np.allclose(split, full, rtol=0, atol=3e-6)
