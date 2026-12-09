"""TWST (step T-2, issue takanawa_private#13, D-130, docs/findings/hklf5-abin-twst.md, `T-2`): the instruction is read, it chooses the twin
component that `Reflection statistics` count (and the n_F of the su), and a component without reflections stops the run after
the heading as SHELXL's does.  No shelxl; what SHELXL does is in tests/shelxl/test_twst.py."""

import io
import re
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts" / "dev"))
import hklf5_synth as hs                                    # noqa: E402
import probe_twin_general_refine as general                 # noqa: E402
import probe_twin_synth                                     # noqa: E402

from takanawa import job, reflections                       # noqa: E402
from takanawa.shelx import insfile, policy                  # noqa: E402

LAW2 = (1, 0, 0, 0, -1, 0, 0, 0, -1)
LAW3 = (0, 0, 1, 0, 1, 0, -1, 0, 0)
CELL = (7.914, 6.358, 10.858, 90.0, 97.5, 90.0)


def thin(hkl, keep=0.65, seed=5):
    import random
    rng = random.Random(seed)
    lines = hkl.splitlines()
    return "\n".join([l for l in lines[:-1] if rng.random() < keep] + [lines[-1]]) + "\n"


def write(tmp_path, ins, hkl, name="x"):
    (tmp_path / (name + ".ins")).write_text(ins)
    (tmp_path / (name + ".hkl")).write_text(hkl if isinstance(hkl, str) else "\n".join(hkl) + "\n")
    return tmp_path / name


def run(tmp_path, ins, hkl, name="x"):
    path = write(tmp_path, ins, hkl, name)
    stream = io.StringIO()
    job.run(str(path), threads=1, stream=stream)
    return stream.getvalue(), path.with_suffix(".lst").read_text(encoding="latin-1")


def inversion_twin(twst=None, cycles=2):
    ins, hkl = probe_twin_synth.case(79, .3, cycles=cycles)
    if twst is not None:
        ins = ins.replace("FVAR", "TWST %s\nFVAR" % twst, 1)
    return ins, thin(hkl)


def heading_and_counts(lst):
    lines = lst.splitlines()
    start = next(i for i, l in enumerate(lines) if "Reflection statistics for" in l)
    return [l.strip() for l in lines[start:start + 9] if l.strip()]


def found(lst):
    """{label: (all data, d > 0.833)} of the rows of `Reflection statistics`."""
    rows = {}
    for line in lst.splitlines():
        m = re.match(r"\s*(Unique .*?)\s+(\d+)\s+(\d+)\s*$", line)
        if m:
            rows[m.group(1)] = (int(m.group(2)), int(m.group(3)))
    return rows


def test_twst_is_read_by_the_policy_for_every_kind_of_data():
    for lines in (["TWIN", "BASF 0.2", "TWST 0"], ["TWST 3"]):
        ins = insfile.read("\n".join(["TITL t", "CELL 0.71073 7 9 11 90 90 90", "LATT -1", "SYMM 1/2-X,-Y,1/2+Z", "SYMM -X,1/2+Y,1/2-Z",
                                      "SYMM 1/2+X,1/2-Y,-Z", "SFAC C", "UNIT 4", "L.S. 2", *lines, "HKLF 4", "END"]))
        assert not any("TWST" in e for e in policy.check(ins).errors)
    assert "TWST" not in policy.NOT_YET and "ABIN" not in policy.NOT_YET
    hklf5_ins = insfile.read("\n".join(["TITL t", "CELL 0.71073 7 9 11 90 90 90", "LATT 1", "SFAC C", "UNIT 4", "BASF 0.3", "TWST 1",
                                        "HKLF 5", "END"]))
    assert not any("TWST" in e for e in policy.check(hklf5_ins).errors)


def test_a_twst_is_echoed_to_the_res_as_it_is_written(tmp_path):
    ins, hkl = inversion_twin("0.4")
    run(tmp_path, ins, hkl)
    lines = (tmp_path / "x.res").read_text().splitlines()
    # (SHELXL's order: the instructions as they came, then WGHT, BASF and FVAR before the atoms, and WGHT after HKLF)
    assert [l.split()[0] for l in lines if l.split() and l.split()[0] in ("TWIN", "TWST", "WGHT", "FVAR", "BASF")] == [
        "TWIN", "TWST", "WGHT", "BASF", "FVAR", "WGHT"]
    assert "TWST 0.4" in lines


def test_twst_0_and_1_and_2_are_the_headings_and_counts_of_the_components(tmp_path):
    counts = {}
    for twst in (None, "0", "1", "2", "-1"):
        ins, hkl = inversion_twin(twst)
        out, lst = run(tmp_path / ("t" + str(twst)), ins, hkl) if (tmp_path / ("t" + str(twst))).mkdir() is None else None
        counts[twst] = (heading_and_counts(lst)[0], found(lst))
    assert counts[None] == counts["1"] == counts["-1"]
    assert counts["1"][0] == "Reflection statistics for twin component 1 only (TWST 1 set)"
    assert counts["2"][0] == "Reflection statistics for twin component 2 only (TWST 2 set)"
    assert counts["2"][1] == counts["1"][1]         # the inversion makes as many reflections as the data have
    assert counts["0"][0] == "Reflection statistics for all twin components combined (TWST 0 set)"
    # all the components: every Laue class of the incomplete data with its Friedel opposite (centric classes once)
    assert counts["0"][1]["Unique reflections found (point group)"][0] > counts["1"][1]["Unique reflections found (point group)"][0]
    assert counts["0"][1]["Unique reflections found (Laue group)"] == counts["1"][1]["Unique reflections found (Laue group)"]


def test_a_component_beyond_the_twin_stops_after_the_heading(tmp_path):
    ins, hkl = inversion_twin("3")
    path = write(tmp_path, ins, hkl)
    path.with_suffix(".fcf").write_text("OLD FCF\n")
    stream = io.StringIO()
    job.run(str(path), threads=1, stream=stream)
    out, lst = stream.getvalue(), path.with_suffix(".lst").read_text(encoding="latin-1")
    lines = lst.splitlines()
    at = next(i for i, l in enumerate(lines) if "Reflection statistics for" in l)
    assert lines[at] == " Reflection statistics for twin component 3 only (TWST 3 set)"
    assert lines[at + 1:at + 7] == ["", " ** No reflections with given TWST component number **", "", "", "", " Time profile in seconds"]
    assert "Number of data" not in lst and "Least-squares cycle" not in lst and "Unit-cell contents" not in lst
    assert [l for l in out.splitlines() if "**" in l] == [" ** No reflections with given TWST component number **"]
    assert "wR2 =" not in out and "finished at" in out
    assert path.with_suffix(".res").read_text() == ""
    assert path.with_suffix(".fcf").read_text() == "OLD FCF\n"            # emptied before the first cycle, which is not reached


def test_without_a_basf_the_number_is_not_used_and_nothing_stops(tmp_path):
    ins, hkl = inversion_twin("5")
    out, lst = run(tmp_path, ins.replace("BASF 0.2\n", ""), hkl)
    assert heading_and_counts(lst)[0] == "Reflection statistics for all twin components combined (TWST 0 set)"
    assert "No reflections with given TWST" not in out and "Least-squares cycle" in lst


def test_data_without_a_twin_ignore_the_number(tmp_path):
    ins, hkl = inversion_twin("4")
    out, lst = run(tmp_path, ins.replace("TWIN\n", "").replace("BASF 0.2\n", ""), hkl)
    assert heading_and_counts(lst)[0] == "Reflection statistics for all twin components combined (TWST 0 set)"
    assert "No reflections with given TWST" not in out


def test_the_stop_is_raised_by_refine_files_also_without_a_listing(tmp_path):
    ins, hkl = inversion_twin("3")
    path = write(tmp_path, ins, hkl)
    with pytest.raises(job.TwstStop, match="No reflections with given TWST component number"):
        job.refine_files(path.with_suffix(".ins"), path.with_suffix(".hkl"), path.with_suffix(".res"), strict=True)


def test_all_the_components_of_a_general_law_divide_the_su_by_their_laue_count(tmp_path):
    """n_F of the su is the number of the unique Laue reflections of the reflections that the statistics count (T-2)."""
    ins, hkl = general.make_input("plain")
    hkl = thin(hkl)
    ins = re.sub(r"(?m)^L\.S\. \d+", "L.S. 1", ins)
    refinements = {}
    for twst in ("1", "0"):
        path = write(tmp_path / twst if (tmp_path / twst).mkdir() is None else None, ins.replace("FVAR", "TWST %s\nFVAR" % twst, 1), hkl)
        result = job.refine_files(path.with_suffix(".ins"), path.with_suffix(".hkl"), path.with_suffix(".res"), strict=False,
                                  experimental_twin=True)
        refinements[twst] = result.refinement
    r1, r0 = refinements["1"], refinements["0"]
    laue1 = reflections.laue_count(reflections.twin_statistics_set(r1.fo_sq, r1.model.ins, 1))
    laue0 = reflections.laue_count(reflections.twin_statistics_set(r0.fo_sq, r0.model.ins, None))
    assert laue0 > laue1
    p = r1.n_parameters
    assert r0.su_scale() / r1.su_scale() == pytest.approx(((laue1 - p) / (laue0 - p)) ** 0.5, rel=1e-12)


def hklf5_input(regions, basf=True, twst=None, cycles=0):
    s = hs.structure("P 1 21/c 1", seed=7, d_min=1.1, cell=CELL)
    laws, fractions = [LAW2, LAW3][:regions - 1], [0.3, 0.2][:regions - 1]
    lines, _ = hs.hklf5(s, laws, fractions, noise=1.0, seed=7)
    ins = hs.ins_for(s, basf=fractions if basf else None, ls=cycles, extra_lines=[] if twst is None else ["TWST %s" % twst], lists=("LIST 4",))
    return ins, lines


def test_hklf5_twst_k_counts_the_lines_of_the_batch_k_and_0_all_of_them(tmp_path):
    results = {}
    for twst in (None, "0", "1", "2"):
        ins, lines = hklf5_input(2, twst=twst)
        d = tmp_path / ("t" + str(twst))
        d.mkdir()
        out, lst = run(d, ins, lines)
        results[twst] = (heading_and_counts(lst)[0], found(lst)["Unique reflections found (Laue group)"])
    assert results[None] == results["1"]
    assert results["2"][0] == "Reflection statistics for twin component 2 only (TWST 2 set)"
    assert results["0"][0] == "Reflection statistics for all twin components combined (TWST 0 set)"
    assert results["0"][1][0] >= results["2"][1][0] and results["0"][1][0] >= results["1"][1][0]


def test_hklf5_twst_beyond_the_domains_stops_and_without_a_basf_does_not(tmp_path):
    ins, lines = hklf5_input(2, twst=3)
    out, lst = run(tmp_path, ins, lines)
    assert " ** No reflections with given TWST component number **" in out and "twin component 3 only (TWST 3 set)" in lst
    assert (tmp_path / "x.res").read_text() == ""
    ins, lines = hklf5_input(2, basf=False, twst=3)
    d = tmp_path / "nobasf"
    d.mkdir()
    out, lst = run(d, ins, lines)
    assert "No reflections with given TWST" not in out
    assert heading_and_counts(lst)[0] == "Reflection statistics for all twin components combined (TWST 0 set)"


def test_hklf5_twst_of_a_component_that_has_no_line_stops(tmp_path):
    # three domains but no line of the batch 2: TWST 2 has nothing to count, TWST 3 has
    s = hs.structure("P 1 21/c 1", seed=7, d_min=1.1, cell=CELL)
    groups = [[(hs.apply_law(LAW3, h), -3), (h, 1)] for h in s.indices[:60]]
    lines = hs.raw_lines(s, groups, lambda b: 0.7 if abs(b) == 1 else 0.2, noise=1.0)
    for twst, stops in (("2", True), ("3", False)):
        d = tmp_path / ("t" + twst)
        d.mkdir()
        out, lst = run(d, hs.ins_for(s, basf=[0.3, 0.2], extra_lines=["TWST " + twst]), lines)
        assert ("No reflections with given TWST component number" in out) is stops


def test_hklf5_twst_beyond_three_domains_stops_before_the_refusal_of_the_counts(tmp_path):
    ins, lines = hklf5_input(3, twst=4)
    out, lst = run(tmp_path, ins, lines)
    assert " ** No reflections with given TWST component number **" in out and "takanawa does not count" not in out
    assert "twin component 4 only (TWST 4 set)" in lst and (tmp_path / "x.res").read_text() == ""


def test_hklf5_twst_with_three_domains_is_refused_where_the_lines_of_its_batch_are_there(tmp_path):
    ins, lines = hklf5_input(3, twst=2)
    path = write(tmp_path, ins, lines)
    with pytest.raises(policy.Refused, match="TWST 2 for HKLF 5 data of 3 domains that have measurements of a batch other than 1"):
        job.refine_files(path.with_suffix(".ins"), path.with_suffix(".hkl"), path.with_suffix(".res"), strict=True)
    # TWST 1 and 0 and the default are counted, and a number beyond the domains stops
    for twst in (None, "0", "1"):
        ins, lines = hklf5_input(3, twst=twst)
        d = tmp_path / ("ok" + str(twst))
        d.mkdir()
        out, lst = run(d, ins, lines)
        assert "takanawa does not count TWST" not in out and "Reflection statistics for" in lst


def lines_without_the_run(text, name):
    return [l.replace(name, "NAME") for l in text.splitlines()
            if not re.search(r"created by|started at|finished at|Command line|^\s*TWST|Total elapsed|emory|^\s+\d+\.\d\d: ", l)]


@pytest.mark.parametrize("kind", ["inversion", "A2"])
def test_twst_changes_nothing_but_the_statistics_and_the_su(tmp_path, kind):
    """R1, wR2, GooF, the .fcf and the .res (but the TWST line) are those of the run without TWST; the su follow n_F."""
    if kind == "inversion":
        ins, hkl = inversion_twin(None, cycles=3)
    else:
        ins, hkl = general.make_input("plain")
        ins, hkl = re.sub(r"(?m)^L\.S\. \d+", "L.S. 3", ins), thin(hkl)
    results = {}
    for twst in (None, 0, 2):
        d = tmp_path / ("t" + str(twst))
        d.mkdir()
        text = ins if twst is None else ins.replace("FVAR", "TWST %d\nFVAR" % twst, 1)
        out, lst = run(d, text, hkl, name="twstrun")
        results[twst] = dict(
            r=[l for l in out.splitlines() if re.search(r"wR2 =|R1 =|GooF", l)],
            fcf=lines_without_the_run((d / "twstrun.fcf").read_text(), "twstrun"),
            res=lines_without_the_run((d / "twstrun.res").read_text(), "twstrun"), lst=lines_without_the_run(lst, "twstrun"))
    for twst in (0, 2):
        assert results[twst]["r"] == results[None]["r"]
        assert results[twst]["fcf"] == results[None]["fcf"] and results[twst]["res"] == results[None]["res"]
        # the listing: the statistics are the only difference where the su do not change (the inversion twin: n_F is the same)
        if kind == "inversion":
            differing = [l for l in results[twst]["lst"] if l not in results[None]["lst"]] + [l for l in results[None]["lst"] if l not in results[twst]["lst"]]
            assert all(re.search(r"Reflection statistics|Unique (reflections|Friedel pairs) found|Number of data", l) for l in differing), differing
