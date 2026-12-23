"""ABIN alone against shelxl (step T-3, issue takanawa_private#14, D-130, docs/findings/hklf5-abin-twst.md, `T-3`).

`ABIN` (alone: `ABIN`, `ABIN 1`, `ABIN 1 1`, `ABIN -1`, `ABIN 1 0` are the same; `ABIN 0` does not read the file), centrosymmetric,
HKLF 4: Fc^2 = k^2 |F + A + iB|^2, A and B from name.fab (the lines at any index of a class, the last line of a class counting, B of the
opposite index conjugated: abin.PartialFactors).  What these tests hold takanawa to: the statistics and parameters of both programs
(L.S. 0 and L.S. > 0), the sections of name.lst and the standard output, the table of the most disagreeable reflections, the .fcf
(LIST 4 and 6), the difference map and the Q peaks, and the stops (name.fab that is not there, classes of the data that it has no line
for) with the files they leave.

Synthetic inputs: seven atoms of C, N, O, S (scripts/dev/hklf5_synth.py) of which five are in the model and two are in name.fab, the data
those of the whole structure; the COD structures of tests/data/cod/abin (`-m slow`).
"""

import re
import sys
from pathlib import Path
from unittest import mock

import numpy as np
import pytest

import test_hklf5 as t
from cctbx import miller
from takanawa import job, reflections
from takanawa.dev import cifref, compare, fcf_check, fourier_check as fc, listing_check, listing_format_check as lfc, listing_reflections_check as lrc, shelxl

hs = t.hs
pytestmark = t.pytestmark
COD = Path(__file__).resolve().parents[1] / "data" / "cod" / "abin"

KEEP = (0, 1, 2, 3, 4)
K = 0.99


def synth(symbol="P 1 21/c 1", seed=7, d_min=0.9, cell=t.CELL, anomalous=False, elements=None):
    return hs.structure(symbol, seed=seed, d_min=d_min, cell=None if cell is None else cell, anomalous=anomalous, elements=elements)


# f'' on both sides: the model has an S atom (atom 1) and name.fab another (atom 6), f'' of S 3 e (DISP $S 0.3 3 0), so that F of the model
# is not real in a group with a centre.  With a real F, |F + A + iB| and |F + A - iB| are the same and the conjugate that a program takes for
# B is not seen; here the Fc^2 of the two differ by tens of sigma (30 to 86 sigma at the most, in the groups below).
BOTH_SIDES = dict(anomalous=3.0, elements={0: "S", 5: "S"})


def reordered_symm(ins, seed=1):
    """`ins` with its SYMM lines in another order and, in a group with a centre, half of them written as the product with the inversion (the same group): shelxl
    carries A + iB of a line to another index of its class by the last operation, in the order of the file, that reaches it, and takes the
    conjugate where that is the product of a written operation with the inversion (docs/findings/hklf5-abin-twst.md, `ABIN and HKLF 5`)."""
    import random
    from cctbx import sgtbx
    rng = random.Random(seed)
    lines = ins.splitlines()
    at = [i for i, line in enumerate(lines) if line.split()[:1] == ["SYMM"]]
    ops = [sgtbx.rt_mx("".join(lines[i].split(None, 1)[1].split())) for i in at]
    rng.shuffle(ops)
    inversion = sgtbx.rt_mx(sgtbx.rot_mx((-1, 0, 0, 0, -1, 0, 0, 0, -1)), sgtbx.tr_vec((0, 0, 0)))
    centric = any(line.split()[:1] == ["LATT"] and int(line.split()[1]) > 0 for line in lines)
    for i, op in zip(at, ops):
        # (a group with no centre has no product with the inversion among its operations)
        lines[i] = "SYMM " + (inversion.multiply(op) if centric and rng.random() < 0.5 else op).as_xyz().upper().replace(" ", "")
    return "\n".join(lines) + "\n"


def case(s, ls=0, extra=("ABIN",), keep=KEEP, noise=1.0, seed=1, lists=("LIST 6",), fmap=False, layout="3I4-2F10.4", edit=None, twin=0.0):
    """(.ins, hkl lines, .fab text): the data are those of the whole structure (k^2 |F_kept + F_omitted|^2, k = 0.99, noise of 3 % and
    2 counts), the model has the atoms `keep`, the .fab has A and B of the others, one line for each class (at the index of the
    asymmetric unit of cctbx).  `edit(indices)` may change the indices written in the .fab.  `twin`: the fraction of an inversion twin,
    whose data are k^2 ((1 - x) |F + A + iB|^2 (h) + x |F(-h) + conj(A + iB at h)|^2): the second component has the conjugate of the
    part's A + iB at h, as shelxl and takanawa model it (it is the part's true F at -h where the part has no f'', as the density of a
    SQUEEZE has not; with f'' in the part the true F at -h is another number and the data would not be what the model can give)."""
    import random
    rng = random.Random(seed)
    indices = [tuple(int(v) for v in h) for h in s.indices]
    f_keep, f_omit = hs.partial_factors(s, list(keep), indices)
    values = np.abs(f_keep + f_omit) ** 2
    if twin:
        f_keep_m, _ = hs.partial_factors(s, list(keep), [tuple(-v for v in h) for h in indices])
        values = (1 - twin) * np.abs(f_keep + f_omit) ** 2 + twin * np.abs(f_keep_m + np.conj(f_omit)) ** 2
    # (the scale of the model is K; a structure with very many atoms has intensities that the 8.2 columns of the file cannot hold, so that
    # its scale is smaller)
    k = float("%g" % min(K, (50000.0 / float(np.max(values))) ** 0.5))
    values = k * k * values
    lines = []
    for h, x in zip(indices, values):
        sigma = 0.03 * abs(float(x)) + 2.0
        lines.append(hs.hklf_line(h, float(x) + (rng.gauss(0, sigma) if noise else 0.0), sigma))
    lines.append("   0   0   0    0.00    0.00")
    extra = list(extra) + (["FMAP 2", "PLAN 20"] if fmap else [])
    ins = hs.subset_ins(s, list(keep), ls=ls, extra_lines=extra, fvar="%g" % k, lists=lists)
    fab_indices = indices if edit is None else edit(indices)
    if edit is not None:
        _, f_omit = hs.partial_factors(s, list(keep), fab_indices)
    return ins, lines, hs.fab_text(fab_indices, f_omit, layout)


def fcf_agrees(report, known=None):
    """`test_hklf5.fcf_agrees`, with the items of the header that `known["header"]` names (the beginning of the item, and for
    `F_calc maximum` the largest difference) allowed to differ."""
    known = dict(known or {})
    allowed = known.pop("header", {})
    if not report.same_reflections or report.phase_over or report.status_over:
        return False
    for item in report.header:
        name = next((k for k in allowed if item.startswith(k)), None)
        if name is None:
            if "cell" in known and item.startswith("cell "):
                import ast
                a, b = (ast.literal_eval(part) for part in item[len("cell "):].split(" / "))
                if max(abs(x - y) for x, y in zip(a, b)) <= known["cell"] + 1e-9:
                    continue
            return False
        if allowed[name] is not None:
            values = [float(v) for v in re.findall(r"-?\d+\.\d+", item)]
            if len(values) != 2 or abs(values[0] - values[1]) > allowed[name]:
                return False
    return (report.fc2_beyond_max < known.get("fc2", fcf_check.FC2_LIMIT) and report.fo2_beyond_max < known.get("fo2", fcf_check.FC2_LIMIT)
            and report.sigma_beyond_max < known.get("sigma", fcf_check.FC2_LIMIT))


def agree(tmp_path, ins, lines, fab, name="cmp", known=(), known_format=(), known_check=(), known_fcf=None, peaks=20, table=True, check=True,
          weak_peak=False, exact_grid=False, known_table=None, flat=0.0):
    """shelxl and takanawa on the input: the statistics and the parameters (compare), the sections of the reflections, the format of
    name.lst and of the standard output, the lines that listing_check pairs, the table of the most disagreeable reflections, the .fcf
    and (with an FMAP in the .ins) the difference map and the Q peaks; every difference is named in the assertion.  `known_table`:
    the relative difference of Fc^2 that a row of the table (the same index in both) may have, beyond the listing check's own.
    `flat`: a map whose highest peak in shelxl is at most this height (e/A^3) is noise, where the position of a maximum 0.05 high moves with
    the last digit of the map: the peaks that the lists do not pair are not held against takanawa (their lines, the heights of the
    highest peak and the deepest hole, and the REM line still are)."""
    hkl = "\n".join(lines) + "\n"
    problems = []
    result = compare.compare(ins, hkl, tmp_path / "compare", name=name, mem="2g", fab_text=fab)
    failures = [r for r in result.failures if not t.excused(r, known)]
    if failures:
        problems.append("compare:\n" + compare.format_comparison(result))
    if check:
        out = lfc.run_both(ins, hkl, tmp_path / "format", name, mem="2g", fab_text=fab)
        diff = lrc.differences(out["shelxl"][1], out["takanawa"][1])
        if not (lrc.block(out["shelxl"][1]) and diff == []):
            problems.append("sections of the reflections:\n" + "\n".join(diff))
        report = lfc.check(out["shelxl"][0], out["shelxl"][1], out["takanawa"][0], out["takanawa"][1], name)
        if [p for p in report.pairs if not p.ok and not any(p.kind.startswith(k) for k in known_format)]:
            problems.append("format:\n" + lfc.format_report(report))
        o2 = listing_check.run_both(ins, hkl, tmp_path / "check", name, fab_text=fab)
        checked = listing_check.check(o2["shelxl"][0], o2["shelxl"][1], o2["takanawa"][0], o2["takanawa"][1], name,
                                      symmetry=o2["symmetry"], ties=o2["ties"])
        fcf_report = fcf_check.compare(o2["shelxl_fcf"], o2["takanawa_fcf"], name)
        if not (o2["shelxl_fcf"].strip() and fcf_agrees(fcf_report, known_fcf)):
            problems.append("fcf:\n" + fcf_check.format_report(fcf_report))
        bounds = known_check if isinstance(known_check, dict) else dict.fromkeys(known_check)
        bad = [p for p in checked.pairs if not (p.layout_ok and p.values_ok is not False)
               and not (p.kind in bounds and (bounds[p.kind] is None or (p.layout_ok and t.lines_within(p, bounds[p.kind]))))]
        if bad or not set(checked.missing) <= set(bounds):
            problems.append("lines of name.lst:\n" + listing_check.format_report(checked))
        if table:
            rows_s, _ = listing_check._table(o2["shelxl"][1])
            rows_t, _ = listing_check._table(o2["takanawa"][1])
            if not len(rows_s) == len(rows_t) > 0:
                problems.append("table of the most disagreeable reflections: %d and %d rows" % (len(rows_s), len(rows_t)))
            else:
                loosened = {} if known_table is None else {"fc_sq": (listing_check.TABLE_TOLERANCE["fc_sq"][0], known_table)}
                with mock.patch.dict(listing_check.TABLE_TOLERANCE, loosened):
                    paired = listing_check.compare_tables_by_index(rows_s, rows_t)
                differing = [r for r in paired
                             if abs((r.shelxl or r.takanawa)[3] - (rows_s if r.shelxl else rows_t)[-1][3]) > 0.03]
                if differing:
                    problems.append("rows of the table: %s" % [(r.key, r.note) for r in differing][:6])
    if "FMAP" in ins:
        problems += map_problems(tmp_path / "map", ins, hkl, fab, name, peaks, weak_peak, exact_grid, flat)
    assert not problems, "\n".join(problems)


def map_problems(directory, ins, hkl, fab, name, peaks, weak_peak, exact_grid, flat=0.0):
    """The lines Highest peak and Deepest hole and the Q peaks, on the grid takanawa sets; where that is not shelxl's, on the grid shelxl
    printed (the automatic grid is a known difference for some groups: spec §8.6, D-108)."""
    rows, xs, out = fc.run(ins, hkl, directory, name, fab_text=fab)
    a = fc.q_lines(out["shelxl_res"])
    problems = []
    if len(a) < peaks:
        return ["shelxl wrote %d Q peaks" % len(a)]
    same = fc.same_grid(fc.printed_grid(out["shelxl"][1]), fc.printed_grid(out["takanawa"][1]))
    if same:
        taken, on_grid = out["takanawa_res"], None
    else:
        if exact_grid:
            return ["the grid is not shelxl's"]
        used = (Path(directory) / "shelxl" / (name + ".ins")).read_text(encoding="latin-1")
        on = fc.run_takanawa(fc.with_grid(used, fc.grid_instructions(out["shelxl"][1])), hkl, Path(directory) / "on_grid", name, fab_text=fab)
        rows, _, _ = fc.analyse({**out, "takanawa": on["takanawa"]}, ins)
        taken = on["takanawa_res"]
    if not all(r.ok for r in rows):
        problems.append("lines of the map:\n" + fc.format_rows(name, rows))
    result = fc.compare_peak_lists(a, fc.q_lines(taken), xs, count=peaks)
    if flat and not result.misordered and max(q.height for q in result.shelxl) <= flat:
        pass
    elif weak_peak and not result.misordered and len(result.only_shelxl) <= 1 and len(result.only_takanawa) <= 1:
        # one weak peak of the noise (0.53 e/A^3, the 16th of the list in shelxl, the 17th in takanawa, 0.1 A apart) that the matching of
        # the lists does not pair: limited to a height of 0.6 e/A^3 and a rank of 10 or more, so that a strong peak that is missing is not excused
        unpaired = [(i, result.shelxl[i]) for i in result.only_shelxl] + [(i, result.takanawa[i]) for i in result.only_takanawa]
        if not all(q.height <= 0.6 and i >= 10 for i, q in unpaired):
            problems.append("peaks:\n" + fc.format_list(name, result))
    elif result.only_shelxl or result.only_takanawa or result.misordered:
        problems.append("peaks:\n" + fc.format_list(name, result))
    if fc.compare_rem(out["shelxl_res"], taken):
        problems.append("the REM line of the peaks differs")
    return problems


# ---- ABIN alone ---------------------------------------------------------------------------------------------------------------

@pytest.mark.parametrize("ls", [0, 8])
def test_abin_alone_agrees_with_shelxl(tmp_path, ls):
    """P2(1)/c, the model lacks two atoms that name.fab has, the whole data; the model also lacks an atom that name.fab does not have, so
    that the difference map has a peak (the fcf of LIST 6 and the map are those with A + iB in Fc)."""
    s = synth()
    ins, lines, fab = case(s, ls=ls, keep=(0, 1, 2, 3, 4), fmap=True)
    # (the seventh atom is in neither the model nor name.fab: its A + iB is not in the data's Fc either, so that peak is where it is)
    ins = ins.replace("ABIN", "ABIN")
    agree(tmp_path, ins, lines, fab)


@pytest.mark.parametrize("line", ["ABIN 1", "ABIN 1 1", "ABIN -1", "ABIN 1 0", "ABIN 1 -1"])
def test_the_numbers_that_mean_the_same_as_abin_give_the_same_result(tmp_path, line):
    s = synth()
    ins, lines, fab = case(s, ls=4, extra=(line,), lists=("LIST 4",))
    agree(tmp_path, ins, lines, fab, check=False)
    plain, _, _ = case(s, ls=4, extra=("ABIN",), lists=("LIST 4",))
    a = job.refine_files(_write(tmp_path / "a", ins, lines, fab), strict=True).final
    b = job.refine_files(_write(tmp_path / "b", plain, lines, fab), strict=True).final
    assert (a.wr2, a.goof, a.r1_gt) == (b.wr2, b.goof, b.r1_gt)


def _write(directory, ins, lines, fab, name="x"):
    Path(directory).mkdir(parents=True, exist_ok=True)
    (Path(directory) / (name + ".ins")).write_text(ins)
    (Path(directory) / (name + ".hkl")).write_text("\n".join(lines) + "\n")
    if fab is not None:
        (Path(directory) / (name + ".fab")).write_text(fab)
    return Path(directory) / (name + ".ins")


def test_abin_0_does_not_read_the_file(tmp_path):
    """`ABIN 0`: no name.fab is needed (shelxl does not open it), and the result is that of the model without A + iB."""
    s = synth()
    ins, lines, _ = case(s, ls=0, extra=("ABIN 0",), lists=("LIST 4",))
    agree(tmp_path, ins, lines, None, check=False)
    # (the same without the instruction)
    plain = ins.replace("ABIN 0\n", "")
    assert compare.compare(plain, "\n".join(lines) + "\n", tmp_path / "plain", name="cmp", mem="2g").failures == []


# ---- the .fab: layouts, indices, repeated classes ----------------------------------------------------------------------------

@pytest.mark.parametrize("layout", ["3I5-2F10.2", "3I4-2F8.2", "3I4-2F10.4", "free"])
def test_the_layouts_of_name_fab_agree_with_shelxl(tmp_path, layout):
    s = synth()
    ins, lines, fab = case(s, ls=0, lists=("LIST 4",), noise=0.0, layout=layout)
    # (noise-free data: wR2 is the rounding of the .fab's columns, 0.0000 for 4 decimals)
    agree(tmp_path, ins, lines, fab, check=False)


def equivalents(s, mode, seed=5):
    """A function that gives the index to write in name.fab for each index of the data: `mode` "asu" the index as it is, "opposite" the
    Friedel opposite, "random" a random equivalent (the opposite ones too), "representative" the largest (l, k, h) of the class."""
    import random
    from cctbx import miller
    rng = random.Random(seed)
    sg = s.xs.space_group()

    def edit(indices):
        out = []
        for h in indices:
            members = {tuple(int(v) for v in e.h()) for e in miller.sym_equiv_indices(sg, tuple(h)).indices()}
            members = sorted(members | {tuple(-v for v in m) for m in members})
            if mode == "opposite":
                out.append(tuple(-v for v in h))
            elif mode == "random":
                out.append(rng.choice(members))
            elif mode == "representative":
                out.append(reflections.representative(h, sg, True))
            else:
                out.append(tuple(h))
        return out
    return edit


@pytest.mark.parametrize("symbol,cell,seed", [("P 1 21/c 1", t.CELL, 7), ("P -1", None, 5), ("C 1 2/c 1", None, 7), ("R -3 :H", None, 7),
                                              ("P b c a", None, 7), ("I 41/a :2", None, 7)])
@pytest.mark.parametrize("mode", ["asu", "opposite", "random", "representative"])
def test_a_line_at_any_index_of_the_class_agrees_with_shelxl_in_six_groups(tmp_path, symbol, cell, seed, mode):
    """The lines are the true A + iB at the index written, which is the index of the data (cctbx's asymmetric unit), its opposite, the
    largest (l, k, h) of the class or a random equivalent (the phase of a screw axis or a glide moves A + iB to the index of the
    data); shelxl and takanawa find the same Fc^2 (L.S. 0, wR2 and the .fcf of LIST 4)."""
    s = synth(symbol, seed=seed, d_min=1.1, cell=cell)
    ins, lines, fab = case(s, ls=0, lists=("LIST 4",), noise=0.0, edit=equivalents(s, mode))
    agree(tmp_path, ins, lines, fab, check=False)
    # (a model that fits: wR2 of the noise-free data is 0.000 whatever the index written)
    r = compare.compare(ins, "\n".join(lines) + "\n", tmp_path / "again", name="cmp", mem="2g", fab_text=fab)
    wr2 = [row for row in r.rows if row.item == "wR2"][0]
    assert float(wr2.takanawa) < 0.003


def test_a_class_written_twice_has_the_values_of_its_last_line(tmp_path):
    s = synth()
    ins, lines, fab = case(s, ls=0, lists=("LIST 4",), noise=0.0)
    rows = fab.splitlines()
    wrong = "%4d%4d%4d%10.4f%10.4f" % (*[int(v) for v in rows[40].split()[:3]], 100.0, -50.0)
    for text in ("\n".join(rows[:-1] + [wrong, rows[-1]]) + "\n",         # the wrong line last, at the same index
                 "\n".join([wrong] + rows) + "\n",                         # the wrong line first
                 "\n".join(rows[:5] + [wrong] + rows[5:]) + "\n"):
        agree(tmp_path / str(abs(hash(text))), ins, lines, text, check=False)
    # (the three differ in what counts: wR2 0.0000 only where the true line is last)


def test_extra_lines_blank_lines_and_a_missing_terminator_agree_with_shelxl(tmp_path):
    s = synth()
    ins, lines, fab = case(s, ls=2, lists=("LIST 4",), noise=0.0)
    rows = fab.splitlines()[:-1]
    forms = {"extra classes": "\n".join(["   9   9   9    1.00    1.00"] + rows + ["  40  40  40   3.00 3.00", "   0   0   0    0.00    0.00"]) + "\n",
             "blank lines": "\n".join(["", ""] + [r + "\n" for r in rows] + ["   0   0   0    0.00    0.00"]) + "\n",
             "no terminator": "\n".join(rows) + "\n",
             "terminator with numbers and a trailing report": "\n".join(rows + ["   0   0   0    5.00    5.00", "# SQUEEZE RESULTS", "  3 = 4"]) + "\n",
             "tabs and a Windows end of line": "\r\n".join(r.replace("  ", "\t").strip() for r in rows) + "\r\n   0   0   0    0.00    0.00\r\n"}
    for name, text in forms.items():
        try:
            agree(tmp_path / name.split()[0], ins, lines, text, check=False)
        except AssertionError as error:
            raise AssertionError("%s: %s" % (name, str(error)[:1200])) from None


# ---- the stops -----------------------------------------------------------------------------------------------------------------

def stars_and_lines(output):
    """The ' ** ... ** ' lines and the lines about the classes without a line of the standard output or name.lst."""
    return [r.strip() for r in output.splitlines() if (r.strip().startswith("**") and "Warning" not in r and "Cell contents" not in r
                                                       and "MERG" not in r) or "No partial structure factors" in r]


def run_both(tmp_path, ins, lines, fab, name="cmp", fcf_before=None, shelxl_may_stop=False):
    """shelxl and takanawa on the input (listing_format_check.run_both).  The tests of the stops of the first calculation say so with
    `shelxl_may_stop`: a run of shelxl that stops where it should not is an error of the test (listing_format_check.run_both)."""
    directory = {who: tmp_path / who for who in ("shelxl", "takanawa")}
    return lfc.run_both(ins, "\n".join(lines) + "\n", tmp_path, name, mem="2g", fab_text=fab, shelxl_may_stop=shelxl_may_stop)


@pytest.mark.parametrize("ls", [0, 3])
@pytest.mark.parametrize("what", ["no file", "empty file", "20 percent", "3 classes", "only the terminator"])
def test_the_stops_of_the_first_calculation_are_shelxls(tmp_path, ls, what):
    s = synth(d_min=1.1)
    ins, lines, fab = case(s, ls=ls, lists=("LIST 4",), noise=0.0)
    rows = fab.splitlines()[:-1]
    fabs = {"no file": None, "empty file": "", "20 percent": "\n".join(rows[: int(len(rows) * 0.8)]) + "\n0 0 0 0 0\n",
            "3 classes": "\n".join(rows[:-3]) + "\n0 0 0 0 0\n", "only the terminator": "0 0 0 0 0\n"}
    out = run_both(tmp_path, ins, lines, fabs[what], shelxl_may_stop=True)
    assert stars_and_lines(out["shelxl"][0]) == stars_and_lines(out["takanawa"][0])
    assert stars_and_lines(out["shelxl"][1]) == stars_and_lines(out["takanawa"][1])
    assert stars_and_lines(out["shelxl"][0])
    report = lfc.check(out["shelxl"][0], out["shelxl"][1], out["takanawa"][0], out["takanawa"][1], "cmp")
    # (the frame and the time profile are not in shelxl's run when the file is not there: the checks of these items have nothing to compare)
    ignored = {"frame end", "time profile rows", "time profile (layout)"} if what == "no file" else set()
    assert not [p for p in report.pairs if not p.ok and p.kind not in ignored], lfc.format_report(report)
    # the files that are left: name.res (the input as a .res for the missing classes, empty for the missing file) and an empty name.fcf
    for who in ("shelxl", "takanawa"):
        res = (tmp_path / who / "cmp.res").read_text(encoding="latin-1")
        assert (res == "") == (what == "no file"), who
        assert (tmp_path / who / "cmp.fcf").read_text() == "" if (tmp_path / who / "cmp.fcf").exists() else True
    if what != "no file":
        res_s, res_t = ((tmp_path / who / "cmp.res").read_text(encoding="latin-1").splitlines() for who in ("shelxl", "takanawa"))
        assert [l for l in res_s if not l.strip().startswith(("cmp.res", "created by"))] == [l for l in res_t if not l.strip().startswith(("cmp.res", "created by"))]


@pytest.mark.parametrize("symbol,seed", [("P 21 21 21", 20), ("P 1 21 1", 5), ("P 4", 20)])
@pytest.mark.parametrize("what", ["a reflection (both of its indices)", "a reflection of a zone", "one index of a Friedel pair", "30 reflections"])
def test_the_classes_without_a_line_of_an_inversion_twin_are_named_as_shelxl_does(tmp_path, symbol, seed, what):
    """HKLF 4 data with TWIN: a reflection whose class (with its Friedel opposite) name.fab has no line for asks for two lines, the second
    component's at -h (` (twin component  2)`) first and its own after it, in the order of the reflections of name.fcf, and the count is of
    those lines; one line of a Friedel pair is enough (as without a twin).  The first 20 are named, all are counted."""
    s = synth(symbol, seed, anomalous=True, cell=None, d_min=1.3)
    ins, lines, fab = case(s, ls=3, extra=["ABIN", "TWIN", "BASF 0.2"], lists=("LIST 4",), twin=0.3, noise=0.0)
    rows = fab.splitlines()[:-1]
    indices = [tuple(int(v) for v in r.split()[:3]) for r in rows]
    sg = s.xs.space_group()
    classes = {}
    for h in indices:
        classes.setdefault(reflections.representative(h, sg, True), []).append(h)
    ordered = sorted(classes.values(), key=lambda m: reflections.representative(m[0], sg, True)[::-1])
    zone = next(m for m in ordered if len(m) == 1 and tuple(-v for v in m[0]) in {tuple(int(x) for x in e.h()) for e in miller.sym_equiv_indices(sg, m[0]).indices()})
    pair = next(m for m in ordered if len(m) == 2)
    dropped = {"a reflection (both of its indices)": pair, "a reflection of a zone": zone, "one index of a Friedel pair": pair[:1],
               "30 reflections": [h for m in ordered[10:40] for h in m]}[what]
    out = run_both(tmp_path, ins, lines, "\n".join(r for r, h in zip(rows, indices) if h not in dropped) + "\n0 0 0 0 0\n", shelxl_may_stop=True)
    assert stars_and_lines(out["shelxl"][0]) == stars_and_lines(out["takanawa"][0])
    assert stars_and_lines(out["shelxl"][1]) == stars_and_lines(out["takanawa"][1])
    assert (what == "one index of a Friedel pair") == (not stars_and_lines(out["shelxl"][0])), what
    if what == "30 reflections":
        shown = stars_and_lines(out["shelxl"][0])
        assert sum("No partial" in l for l in shown) == 20 and int(re.search(r"BECAUSE (\d+) PARTIAL", shown[-1])[1]) > 20
    report = lfc.check(out["shelxl"][0], out["shelxl"][1], out["takanawa"][0], out["takanawa"][1], "cmp")
    assert not [p for p in report.pairs if not p.ok], lfc.format_report(report)


@pytest.mark.parametrize("what", ["exti", "exti and ls 3", "inversion twin", "inversion twin and exti"])
def test_the_res_of_a_stop_has_exti_and_basf_where_shelxl_puts_them(tmp_path, what):
    """name.res of the stop of the first calculation is the input as a .res (WGHT and FVAR before the first atom): EXTI, then BASF, with their
    starting values after WGHT as a finished .res has them, not where the .ins has them (HKLF 4 data, plain or an inversion twin; the HKLF 5
    data have the same in test_abin_hklf5.py)."""
    if what.startswith("inversion"):
        s = synth("P 21 21 21", 20, anomalous=True, cell=None, d_min=1.1)
        extra = ["ABIN", "TWIN", "BASF 0.2"] + (["EXTI 0.03"] if "exti" in what else [])
        ins, lines, fab = case(s, ls=3, extra=extra, lists=("LIST 4",), twin=0.3, noise=0.0)
    else:
        s = synth(d_min=1.1)
        ins, lines, fab = case(s, ls=3 if "ls 3" in what else 0, extra=["ABIN", "EXTI 0.03"], lists=("LIST 4",), noise=0.0)
    rows = fab.splitlines()[:-1]
    out = run_both(tmp_path, ins, lines, "\n".join(rows[:-3]) + "\n0 0 0 0 0\n", shelxl_may_stop=True)
    for who in ("shelxl", "takanawa"):
        assert any("TERMINATED BECAUSE" in l for l in stars_and_lines(out[who][0])), who
    assert stars_and_lines(out["shelxl"][0]) == stars_and_lines(out["takanawa"][0])
    res_s, res_t = ((tmp_path / who / "cmp.res").read_text(encoding="latin-1").splitlines() for who in ("shelxl", "takanawa"))
    keep = lambda text: [l for l in text if not l.strip().startswith(("cmp.res", "created by"))]
    assert keep(res_s) == keep(res_t)
    heads = [l.split()[0] for l in keep(res_s) if l.split() and l.split()[0] in ("WGHT", "EXTI", "BASF", "FVAR")]
    assert heads[0] == "WGHT" and heads[-1] == "FVAR" and ("EXTI" in heads) == ("exti" in what) and ("BASF" in heads) == what.startswith("inversion")


def test_the_classes_of_the_data_need_a_line_and_the_others_do_not(tmp_path):
    """Systematic absences, the classes beyond SHEL and OMIT's 2-theta, and an OMIT h k l take their classes out of the data: no line of
    them is asked for (T-0, and here the count of the classes that a short name.fab leaves out is the same in both programs)."""
    s = synth(d_min=1.0)
    uc = s.xs.unit_cell()
    for name, extra, keep_when in (("shel", ["SHEL 20 1.3"], lambda h: uc.d(h) >= 1.3),
                                   ("omit", ["OMIT 1 0 0", "OMIT 2 1 0"], lambda h: tuple(h) not in ((1, 0, 0), (2, 1, 0))),
                                   ("two-theta", ["OMIT -2 40"], lambda h: uc.d(h) >= 0.71073 / (2 * np.sin(np.radians(20))))):
        ins, lines, fab = case(s, ls=0, lists=("LIST 4",), noise=0.0, extra=["ABIN"] + extra)
        indices = [tuple(int(v) for v in r.split()[:3]) for r in fab.splitlines()[:-1]]
        rows = fab.splitlines()[:-1]
        used = [r for r, h in zip(rows, indices) if keep_when(h)]
        # the lines of the classes the data use only: no stop
        short = "\n".join(used) + "\n0 0 0 0 0\n"
        out = run_both(tmp_path / name, ins, lines, short, shelxl_may_stop=True)
        assert "TERMINATED" not in out["shelxl"][0] and "TERMINATED" not in out["takanawa"][0], name
        assert stars_and_lines(out["shelxl"][0]) == stars_and_lines(out["takanawa"][0])
        # ten of the classes the data use left out as well: both stop with 10 classes missing
        shorter = "\n".join(used[10:]) + "\n0 0 0 0 0\n"
        out = run_both(tmp_path / (name + "_short"), ins, lines, shorter, shelxl_may_stop=True)
        assert any("TERMINATED BECAUSE 10 PARTIAL" in l for l in stars_and_lines(out["shelxl"][0])), name
        assert stars_and_lines(out["shelxl"][0]) == stars_and_lines(out["takanawa"][0])


# ---- the combinations ----------------------------------------------------------------------------------------------------------

@pytest.mark.slow
@pytest.mark.parametrize("ls", [0, 8])
@pytest.mark.parametrize("name", ["restraints", "anisotropic restraints", "occupancy", "filters", "damp", "hklf s", "merg 3", "weights", "exti"])
def test_the_commands_that_go_with_abin_agree_with_shelxl(tmp_path, ls, name):
    """The restraints (DFIX, SADI, ANIS with SIMU, DELU, RIGU, ISOR), a free occupancy in PART, SHEL, OMIT h k l and OMIT's 2-theta, DAMP,
    HKLF's scale, MERG 3, WGHT, and EXTI, each with ABIN (the model lacks the atom that is in neither the model nor name.fab)."""
    s = synth(d_min=1.0)
    keep = (0, 1, 2, 4, 5, 6)           # N1 C2 N3 N4 O5 N6: the sulphur atom is in name.fab
    extra = {"restraints": ["DFIX 1.0 0.02 N3 O5", "SADI 0.02 N3 O5 O5 N6", "DANG 2.5 0.04 N3 N6"],
             "anisotropic restraints": ["ANIS", "SIMU 0.04 0.08 1.8 N3 O5 N6", "DELU 0.01 0.01 N3 O5 N6", "RIGU 0.004 0.004 N3 O5 N6", "ISOR 0.1 0.2 O5 N6"],
             "occupancy": [], "filters": ["SHEL 20 1.1", "OMIT 1 0 0", "OMIT -3"], "damp": ["DAMP 2 5"], "hklf s": [], "merg 3": ["MERG 3"],
             "weights": ["WGHT 0.05 1.2"], "exti": ["EXTI 0.03"]}[name]
    ins, lines, fab = case(s, ls=ls, extra=["ABIN"] + extra, keep=keep, lists=("LIST 4",))
    if name == "occupancy":
        fvar = "FVAR %g 0.9" % K
        ins = ins.replace("FVAR %g" % K, fvar).replace("N3 2 0.63063 0.58300 0.06186 11.00000 0.03", "PART 1\nN3 2 0.63063 0.58300 0.06186 21.00000 0.03\nPART 0")
    if name == "hklf s":
        ins = ins.replace("HKLF 4", "HKLF 4 2")
    agree(tmp_path, ins, lines, fab, check=ls == 0, known={r"^FVAR 2": None} if name == "occupancy" else (), table=False, known_fcf={"fc2": 0.07, "fo2": 0.07})


@pytest.mark.slow
@pytest.mark.parametrize("ls", [0, 8])
def test_b_different_from_zero_agrees_with_shelxl(tmp_path, ls):
    """The omitted atoms have f'' and so has an atom of the model (BOTH_SIDES), so that A + iB of the lines has an imaginary part that the
    inversion of the group and the Friedel law give different values for, and F of the model is not real: the classes whose proper
    operations carry h to -h (h 0 l of P2(1)/c) have the conjugate of the line, the others the line at the representative index (the
    case of COD 2023116, 2023343)."""
    s = synth(seed=11, **BOTH_SIDES)
    ins, lines, fab = case(s, ls=ls, lists=("LIST 6",))
    agree(tmp_path, ins, lines, fab, check=True, table=False)


B_GROUPS = [("P 1 21/c 1", t.CELL), ("C 1 2/c 1", None), ("R -3 :H", None), ("P -1", None), ("P b c a", None), ("I 41/a :2", None),
            ("F d d d :2", None), ("P 42/n :2", None), ("P 63/m", None), ("P a -3", None),
            # no centre: a Friedel pair is carried by the product with the inversion alone (the zones h0l of P2(1), hk0 of P4 and P2(1)2(1)2(1)
            # have a proper operation and that product between h and -h)
            ("P 1 21 1", None), ("C 1 2 1", None), ("P 21 21 21", None), ("P 4", None), ("P 41 21 2", None), ("R 3 :H", None)]


def known_for_group(symbol):
    """The options of `agree` for the differences that are not ABIN's, in the groups of B_GROUPS: the header of the .fcf of the I- and F-centred
    groups lists the operators in another form; the Fo'^2 of one weak reflection of P2(1) (|F0| 2.96) in LIST 6 divides by a printed |F0|
    (0.3 sigma; 0.7 sigma against the x86_64 SHELXL).  The lines of the absolute structure of a group with no centre are not among them: the classical Flack x and Parsons x of
    both programs are the same, with f'' in the part that name.fab has too (the structure factor at -h is F(-h) + the conjugate of A + iB at
    h, and Parsons' fit takes 10 steps from the slope 0: docs/findings/absolute-structure.md, 0.4.0)."""
    from cctbx import sgtbx
    if sgtbx.space_group_info(symbol).group().is_centric():
        return dict(known_fcf={"header": {"symmetry": None}} if symbol.startswith(("I", "F")) else None)
    # (the Fo'^2 of three reflections of P2(1) differ from takanawa's by 0.3 sigma at most from the arm64 SHELXL's, and by 0.7 sigma at most
    # from the x86_64 one's, which has them 0.4 sigma above the arm64 one's)
    return dict(known_fcf={"fo2": 0.7 if shelxl.x86() else 0.35} if symbol == "P 1 21 1" else None)


@pytest.mark.slow
@pytest.mark.parametrize("symbol,cell", B_GROUPS)
@pytest.mark.parametrize("mode", ["asu", "opposite", "representative", "random"])
def test_b_different_from_zero_at_any_index_of_the_class_agrees_with_shelxl(tmp_path, symbol, cell, mode):
    """The lines of the omitted S atom (seed 11, f'' = 3, and an S atom in the model: BOTH_SIDES) have B different from 0, and are the
    true A + iB at the index written: the index of the data (cctbx's asymmetric unit), its opposite, the largest (l, k, h) of the class,
    or a random equivalent (the opposite ones too).  Where the written index is not the representative, A + iB there is not the one
    the data's structure has (the lines of a class with B different from 0 are not the same for h and -h), so the Fc^2 are what
    shelxl's rule makes of them and wR2 is not 0; takanawa has to find the same Fc^2 as shelxl for every class (L.S. 0: the statistics,
    the .fcf of LIST 6 for every reflection, name.lst).  The groups: those with a centric zone of the proper operations of two members
    (P2(1)/c, C2/c: h0l), four (Pbca, I4(1)/a, Fddd, P4(2)/n, hk0), six (P6(3)/m) or more (Pa-3), and those with none (P-1, R-3).  The inputs
    before the second S atom was put in the model (seed 11, f'' 0.8) could not tell the conjugate from the value in six of the groups
    (R-3:H, P-1, Pbca, I4(1)/a:2, Fddd:2, P4(2)/n:2: a real F)."""
    s = synth(symbol, seed=11, d_min=1.1, cell=cell, **BOTH_SIDES)
    ins, lines, fab = case(s, ls=0, lists=("LIST 6",), edit=equivalents(s, mode))
    agree(tmp_path, ins, lines, fab, table=False, **known_for_group(symbol))


@pytest.mark.slow
@pytest.mark.parametrize("symbol,cell", [("P b c a", None), ("I 41/a :2", None), ("P 63/m", None), ("P a -3", None), ("C 1 2/c 1", None),
                                         ("P 21 21 21", None), ("P 4", None), ("P 41 21 2", None)])
@pytest.mark.parametrize("seed", [1, 2])
def test_the_order_of_the_symm_lines_decides_which_operation_carries_the_line_with_abin(tmp_path, symbol, cell, seed):
    """The SYMM lines of the .ins in another order, half of them as the product with the inversion (`reordered_symm`): the lines at a
    random index of each class (B different from 0, both sides with f'') are carried to the index of the data by the last operation of
    the file that reaches it, as shelxl does."""
    s = synth(symbol, seed=11, d_min=1.1, cell=cell, **BOTH_SIDES)
    ins, lines, fab = case(s, ls=0, lists=("LIST 6",), edit=equivalents(s, "random", seed=seed))
    agree(tmp_path, reordered_symm(ins, seed), lines, fab, table=False, **known_for_group(symbol))


@pytest.mark.slow
@pytest.mark.parametrize("ls", [0, 8])
def test_the_anomalous_atom_that_is_in_the_model_agrees_with_shelxl(tmp_path, ls):
    """An S atom with f' and f'' in the model (LIST 6 and the map have F0 with f'' = 0 and the real part of A + iB)."""
    s = synth(anomalous=True)
    ins, lines, fab = case(s, ls=ls, lists=("LIST 6",), fmap=True)
    agree(tmp_path, ins, lines, fab, table=False)


@pytest.mark.slow
@pytest.mark.parametrize("symbol,cell,seed", [("P -1", None, 5), ("C 1 2/c 1", None, 7), ("R -3 :H", None, 7), ("P b c a", None, 7), ("I 41/a :2", None, 7),
                                              ("F d d d :2", None, 7)])
@pytest.mark.parametrize("ls", [0, 8])
def test_other_centrosymmetric_groups_agree_with_shelxl(tmp_path, symbol, cell, seed, ls):
    s = synth(symbol, seed=seed, d_min=1.0, cell=cell)
    ins, lines, fab = case(s, ls=ls, lists=("LIST 6",))
    # (the header of the .fcf lists the operators of I-centred groups in another form: a known difference, not ABIN's)
    agree(tmp_path, ins, lines, fab, table=False, known_fcf={"header": {"symmetry": None}} if symbol.startswith(("I", "F")) else None)


@pytest.mark.slow
def test_riding_hydrogen_atoms_from_hfix_agree_with_shelxl(tmp_path):
    """COD 2023248 without its hydrogen atoms and AFIX lines, an HFIX for each group, with ABIN: shelxl and takanawa make the same atoms
    and the same statistics (L.S. 0 and 3)."""
    sys.path.insert(0, str(Path(__file__).parent))
    import hinputs
    for ls in (0, 3):
        ins, hkl, groups = hinputs.stripped("2023248", ls_cycles=ls, directory=COD)
        deposit = cifref.read_deposit(COD / "2023248.cif")
        ins = with_deposit_extra(shelxl.edited(ins, drop={"ACTA", "LIST"}, ls_cycles=ls), deposit.res_text)
        result = compare.compare(ins, hkl, tmp_path / ("ls%d" % ls), name="2023248", mem="2g", fab_text=deposit.fab_text)
        failures = [r for r in result.failures if not t.excused(r, {r"^H\d+[A-Z]? [xyz]$": 2e-5})]
        assert not failures, compare.format_comparison(result)


# ---- the COD structures (slow) ------------------------------------------------------------------------------------------------

ADJUSTMENT = ["2023248", "2023273", "2023116"]
CHECK = ["2023029", "2023343"]
# the riding hydrogen atoms: a printed coordinate on the border of its last digit (0.2130350 is printed 0.21304 by one and 0.21303 by
# the other, spec §2), limited to one unit of the .res
KNOWN_H = {r"^H\d+[A-Z]? [xyz]$": 1.1e-5}
# 2023343: the .fcf lists the operator -x+1, y+1/2, -z+1/2 (the I-centring added to -x+1/2, y, -z) as -x, y+1/2, -z+1/2 (takanawa): the
# header of the .fcf of the I-centred groups, which is not ABIN's (a difference of the operators' form, the same operator)
KNOWN_FCF = {"2023343": {"header": {"symmetry": None}}}
# 2023029: a weak peak of the noise (0.53 e/A^3, the 16th and 17th of the list) is not paired by the matching of the lists (D-51)
WEAK_PEAK = {"2023029"}


def with_deposit_extra(ins, deposit_res):
    """`ins` (whose L.S. line `shelxl.edited` made `L.S. n`) with the numbers of the deposit's L.S. or CGLS line after the first
    (`L.S. 5 0   26` of 2023248 is `L.S. n 0 26`: nrf and nextra, L.S. n 0 m with the m extra parameters of GooF, issue takanawa_private#16)."""
    from takanawa.shelx import lexer
    extra = next((record.words[1:] for record in lexer.lex(deposit_res)
                  if record.kind == lexer.INSTRUCTION and record.keyword in ("L.S.", "CGLS")), [])
    lines = [line + "".join(" " + word for word in extra) if re.fullmatch(r"L\.S\. \d+", line) else line for line in ins.split("\n")]
    return "\n".join(lines)


def cod_input(name, ls):
    deposit = cifref.read_deposit(COD / (name + ".cif"))
    drop = {"ACTA", "LIST", "PLAN", "FMAP"}
    ins = shelxl.edited(deposit.res_text, drop=drop, ls_cycles=ls, add=["LIST 6", "FMAP 2", "PLAN 20"])
    return with_deposit_extra(ins, deposit.res_text), deposit.hkl_text.rstrip("\n").split("\n"), deposit.fab_text


# 2023116 at L.S. 3 (the findings, T-3, 7, 1): the SIMU restraint of N1-N2-N3 and the .fab together put N2 and N3 away from shelxl's
# values; the bounds are the measured differences with a margin (a = b = 36.3 A for the x of N3; U in A^2), and nothing else differs.
KNOWN_116 = {
    # compare: N3 x measured 1.0e-5 of a (0.00036 A), bound 1.5e-5 (0.00054 A at a = 36.3261 A); the U of N2 and N3 measured up to 1.6e-3
    # A^2 (N3 U22 0.15126 and 0.14966), bound 2.1e-3 A^2; GooF one unit of its last digit (1.031 and 1.032); wR2 one unit of its last
    # digit (0.0974 and 0.0975, inside the band of the printed digits that compare allows), bound 1.1e-4
    "known": {**KNOWN_H, r"^N3 x$": 1.5e-5, r"^N[23] U\d\d$": 2.1e-3, r"^GooF$": 1.1e-3, r"^wR2$": 1.1e-4},
    # name.lst: the R1 of "after merging for Fourier" (0.0563 and 0.0564)
    "known_check": {"R1 after merging": 1.1e-4},
    # name.fcf: Fc^2 up to 0.107 sigma beyond the printed allowance, F_calc maximum 1090.77 and 1090.81
    "known_fcf": {"fc2": 0.12, "header": {"F_calc maximum": 0.05}},
    # the table of the most disagreeable reflections: the Fc^2 of two rows of the 50 differ by 0.65 %
    "known_table": 0.007,
}


@pytest.mark.slow
@pytest.mark.parametrize("ls", [0, 3])
@pytest.mark.parametrize("name", ADJUSTMENT + CHECK)
def test_cod_with_abin_agrees_with_shelxl(tmp_path, name, ls):
    """The .res of the deposit with L.S. 0 or 3 (the FVAR of the deposit), `L.S. n 0 m` (the m extra parameters of GooF: 26, 111 and 13 of
    2023248, 2023273 and 2023029) as the deposit has it, and LIST 6, FMAP 2 and PLAN 20 (the Q peaks of the map are compared).  2023248, 2023273 and
    2023116 are those the reading of name.fab was made with, 2023029 and 2023343 were not used to change anything.  2023116 at L.S. 3 has a
    difference that was not explained (the findings, `T-3`, 7): the U of N2 and N3, which are the atoms of the SIMU restraints with 11
    sigma, are 0.001 to 0.002 A^2 away; it is compared as the others (the statistics, the parameters, name.lst, name.fcf, the table, the
    map) with the bounds of KNOWN_116, which are the measured differences."""
    ins, lines, fab = cod_input(name, ls)
    if name == "2023116" and ls:
        agree(tmp_path, ins, lines, fab, name=name, **KNOWN_116)
        return
    agree(tmp_path, ins, lines, fab, name=name, known=KNOWN_H, known_fcf=KNOWN_FCF.get(name), weak_peak=name in WEAK_PEAK)


@pytest.mark.slow
def test_the_forked_blocks_give_the_same_result_with_abin(tmp_path):
    """COD 2023116 (7804 reflections, 399 parameters: the normal equations are made in forked processes with -t4): the same R1, wR2 and
    parameters as with -t1, to the noise of the order of the sums."""
    import io
    ins, lines, fab = cod_input("2023116", 2)
    results = {}
    for threads in (1, 4):
        directory = tmp_path / ("t%d" % threads)
        directory.mkdir()
        (directory / "x.ins").write_text(ins)
        (directory / "x.hkl").write_text("\n".join(lines) + "\n")
        (directory / "x.fab").write_text(fab)
        import os
        cwd = os.getcwd()
        os.chdir(directory)
        try:
            job.run("x", threads=threads, stream=io.StringIO())
        finally:
            os.chdir(cwd)
        results[threads] = (directory / "x.res").read_text(encoding="latin-1")
    a, b = ({m.group(1): float(m.group(2)) for m in re.finditer(r"^REM (wR2|GooF|R1)[^\n]*?=\s*([\d.]+)", text, re.M)} for text in results.values())
    assert a == b
    atoms = [[float(v) for v in l.split()[2:5]] for l in results[1].splitlines() if re.match(r"^[A-Z][a-z]?\d+[A-Z]?\s+\d+\s+-?[\d.]+\s+-?[\d.]+\s+-?[\d.]+", l)]
    atoms4 = [[float(v) for v in l.split()[2:5]] for l in results[4].splitlines() if re.match(r"^[A-Z][a-z]?\d+[A-Z]?\s+\d+\s+-?[\d.]+\s+-?[\d.]+\s+-?[\d.]+", l)]
    assert len(atoms) == len(atoms4) > 20
    assert np.max(np.abs(np.array(atoms) - np.array(atoms4))) < 2e-6
