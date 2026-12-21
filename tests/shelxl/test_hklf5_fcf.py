"""The .fcf (LIST 4 and 6), the difference map and the Q peaks of HKLF 5 data against shelxl (step T-1b, D-130, issue takanawa_private#11,
docs/findings/hklf5-abin-twst.md `T-1b`).

What shelxl does with HKLF 5 data, as these tests hold takanawa to it (spec §2: Fc^2, Fo^2 and sigma within 0.05 sigma, the phase
within 1 degree; the Q peaks and the lines Highest peak and Deepest hole):

- LIST 4: one row for each measurement, in the order of the file, under the index of the measurement (the observation's, or, when
  that is systematically absent, the last line of the group that is not), however many times an index is there; Fc^2 is the mixed
  intensity of the group (a negative one is written 0.00), Fo^2 and sigma are divided by the scale of the .fcf;
- LIST 6: one row for each class of the measurements (the symmetry equivalents, Friedel opposites together), Fo'^2 of a
  measurement is Fo^2/K |F0|^2/I of its index (F0 with f'' = 0, I the mixed intensity), the classes are averaged with the weights of
  SHELX's merging (w = Fo^2/sigma^2 when Fo^2 > 3 sigma, else 3/sigma; sigma' = (sum 1/sigma^2)^(-1/2)), a measurement whose mixed
  intensity is not positive being left out of its class (a class of those only is not written), Fc is |F0| and the phase that of F0;
- both: `_shelx_F_calc_maximum` is the square root of the largest mixed intensity, `_reflns_d_resolution_high` is the smallest d of
  all the lines that are kept and not systematically absent, the components' too; with no LIST the .fcf is LIST 6;
- the difference map is the one of LIST 6's Fo' and F0 (FMAP 2): the same grid, peaks and holes.

The synthetic inputs of test_hklf5.py (seven atoms, two to four domains, lines that repeat an index, equivalents, absent
observations, OMIT and SHEL) in a few forms; the COD structures with their .res and .hkl (`-m slow`).  The grid of the automatic
FMAP is a fit (grids.py) that is not shelxl's for some structures (3 of the 12 COD ones); for them the lists of Q peaks are compared
on shelxl's grid (takanawa run again with the FMAP and GRID lines shelxl printed), as test_qpeaks_compare.py does.
"""

import pytest

import test_hklf5 as t
from takanawa.dev import cifref, fcf_check, fourier_check as fc, listing_check, shelxl

hs = t.hs
pytestmark = t.pytestmark

COD = t.COD
LAW2, LAW3 = t.LAW2, t.LAW3


def synthetic_forms():
    """{name: (structure, ins_for arguments, lines)} of the forms the .fcf is compared on."""
    forms = {}
    s = t.synth(d_min=1.0)
    forms["two domains"] = (s, dict(basf=[0.3]), t.lines_of(s, [LAW2], [0.3], seed=1))
    sa = t.synth("P 21 21 21", seed=6, d_min=1.0, anomalous=True, cell=(7.9, 6.4, 10.8, 90.0, 90.0, 90.0))
    forms["P212121 with f'', two domains"] = (sa, dict(basf=[0.3]), t.lines_of(sa, [LAW2], [0.3], seed=2))
    sp = t.synth("P 1 21 1", seed=7, d_min=1.0, anomalous=True)
    forms["P21 with f'', three domains"] = (sp, dict(basf=[0.3, 0.2]), t.lines_of(sp, [LAW2, LAW3], [0.3, 0.2], seed=3))
    forms["three domains"] = (s, dict(basf=[0.3, 0.2]), t.lines_of(s, [LAW2, LAW3], [0.3, 0.2], seed=3))
    forms["no BASF"] = (s, dict(), t.lines_of(s, [LAW2], [0.5], seed=4))
    x = [0.3]
    scale_of = lambda b: (1 - sum(x)) if abs(b) == 1 else x[abs(b) - 2]
    groups = [[(s.indices[i], -1), (hs.apply_law(LAW2, s.indices[i]), 2)] if i % 2 else [(hs.apply_law(LAW2, s.indices[i]), -2), (s.indices[i], 1)]
              for i in range(150)]
    forms["component -1, observation 2"] = (s, dict(basf=[0.3]), hs.raw_lines(s, groups, scale_of, noise=1.0))
    groups = [[(hs.apply_law(LAW2, h), -1), (h, 1)] if i % 3 else [(h, 1)] for i, h in enumerate(s.indices[:150])]
    forms["one domain with components"] = (s, dict(), hs.raw_lines(s, groups, lambda b: 1.0, noise=1.0, seed=4))
    return forms


def repeated_indices(s, seed=5, n=120):
    """HKLF 5 lines (singles of batch 1) whose indices repeat: a class has one to four lines, each at a random symmetry equivalent
    of it (Friedel opposites too), with its own Fo^2 and sigma."""
    import random
    from cctbx import miller
    from takanawa import reflections
    rng = random.Random(seed)
    sg = s.xs.space_group()
    classes = {}
    for h in s.indices:
        classes.setdefault(reflections.representative(h, sg, True), h)
    chosen = list(classes)
    rng.shuffle(chosen)
    top = float(hs.intensities(s, list(classes.values())).max())
    lines = []
    for c in chosen[:n]:
        members = {tuple(int(v) for v in e.h()) for e in miller.sym_equiv_indices(sg, c).indices()}
        members = sorted(members | {tuple(-v for v in m) for m in members})
        for h in [rng.choice(members) for _ in range(rng.randint(1, 4))]:
            truth = float(hs.intensities(s, [h])[0]) * 3000.0 / top
            sigma = rng.uniform(0.5, 6.0)
            lines.append(hs.hklf_line(h, truth + rng.gauss(0, sigma), sigma, 1))
    rng.shuffle(lines)
    return lines + [hs.hklf_line((0, 0, 0), 0.0, 0.0, 0)]


def run_fcf(tmp_path, s, kw, lines, ls, lst, name="cmp", osf=True):
    """shelxl and takanawa on the input with LIST `lst` (None: no LIST): the comparison of the .fcf (a fcf_check.Report), and the
    outputs of listing_check.run_both."""
    kw = dict(kw)
    ins = hs.ins_for(s, ls=ls, lists=("LIST %d" % lst,) if lst else (), **kw)
    if osf and not ls:
        ins = ins.replace("FVAR 1.0", "FVAR " + t.osf_of(ins, lines, tmp_path))
    out = listing_check.run_both(ins, "\n".join(lines) + "\n", tmp_path / "check", name)
    assert out["shelxl_fcf"].strip() and out["takanawa_fcf"].strip()
    return fcf_check.compare(out["shelxl_fcf"], out["takanawa_fcf"], name), out


def assert_fcf(report, out, lst, known=None):
    assert t.fcf_agrees(report, known), fcf_check.format_report(report)
    assert report.n_rows > 20
    # the list the .fcf is: the one asked for, LIST 6 when there is none
    assert fcf_check.read(out["shelxl_fcf"]).list_code == fcf_check.read(out["takanawa_fcf"]).list_code == (lst or 6)


# ---- LIST 4 and LIST 6 ------------------------------------------------------------------------------------------------------

@pytest.mark.parametrize("lst", [4, 6, None], ids=["LIST 4", "LIST 6", "no LIST"])
@pytest.mark.parametrize("ls", [0, 15])
def test_the_fcf_of_two_domains_agrees_with_shelxl(tmp_path, ls, lst):
    s, kw, lines = synthetic_forms()["two domains"]
    report, out = run_fcf(tmp_path, s, kw, lines, ls, lst)
    assert_fcf(report, out, lst)


@pytest.mark.slow
@pytest.mark.parametrize("lst", [4, 6])
@pytest.mark.parametrize("ls", [0, 15])
@pytest.mark.parametrize("form", list(synthetic_forms()), ids=list(synthetic_forms()))
def test_the_fcf_of_the_synthetic_forms_agrees_with_shelxl(tmp_path, form, ls, lst):
    s, kw, lines = synthetic_forms()[form]
    report, out = run_fcf(tmp_path, s, kw, lines, ls, lst)
    # (the polar axis of P2(1) moves the whole structure along y at L.S. 15: Fc^2 differs by far less than 0.05 sigma)
    assert_fcf(report, out, lst)


@pytest.mark.slow
@pytest.mark.parametrize("lst", [4, 6])
@pytest.mark.parametrize("ls", [0, 15])
def test_a_negative_mixed_intensity_is_written_0_in_list_4_as_shelxl_does(tmp_path, ls, lst):
    """BASF 0.8 and 0.7 (1 - 1.5 for the first domain): Fc^2 of the mixture is negative for the lines that have its components
    in the first domain; SHELXL writes 0.00 in LIST 4 (and `*` in the table of the most disagreeable reflections).  At L.S. 15
    policy takes sums of BASF up to 1.1 only (D-132 (c)): the run is at L.S. 0."""
    if ls:
        pytest.skip("a sum of BASF above 1.1 is refused at L.S. > 0")
    s = t.synth(d_min=1.0)
    x = [0.8, 0.7]
    scale_of = lambda b: (1 - sum(x)) if abs(b) == 1 else x[abs(b) - 2]
    groups = [[(hs.apply_law(LAW3, h), -3), (hs.apply_law(LAW2, h), -2), (h, 1)] for h in s.indices[:200]]
    lines = hs.raw_lines(s, groups, scale_of, noise=1.0)
    report, out = run_fcf(tmp_path, s, dict(basf=[0.8, 0.7]), lines, 0, lst)
    assert_fcf(report, out, lst)
    rows = fcf_check.read(out["shelxl_fcf"]).rows
    if lst == 4:
        assert any(r.values["fc2"] == 0.0 for r in rows) and all(r.values["fc2"] >= 0 for r in fcf_check.read(out["takanawa_fcf"]).rows)


@pytest.mark.parametrize("lst", [4, 6])
def test_a_class_with_a_measurement_of_a_non_positive_mixed_intensity_has_only_the_others_in_list_6(tmp_path, lst):
    """BASF 0.8 and 0.7 (1 - 1.5 for the first domain, L.S. 0): a single line of domain 1 has a mixed intensity below 0, a composite
    one of the same class (the Friedel opposite) above it.  SHELXL leaves the first out of the class (its weight in Fo'^2 and in
    sigma'), and a class that has no other is not written; R1 after merging is of the classes that are.  (takanawa had them in the
    class with Fo'^2 = Fo^2/K, 31 sigma off and R1 0.35 against 0.42: findings `T-1b fix`, L5.)"""
    s = t.synth(d_min=0.9)
    x = [0.8, 0.7]
    scale_of = lambda b: (1 - sum(x)) if abs(b) == 1 else x[abs(b) - 2]
    groups = []
    for h in s.indices[:160]:
        groups.append([(h, 1)])
        groups.append([(hs.apply_law(LAW3, h), -3), (hs.apply_law(LAW2, h), -2), (tuple(-v for v in h), 1)])
    lines = hs.raw_lines(s, groups, scale_of, noise=1.0)
    ins = hs.ins_for(s, basf=[0.8, 0.7], lists=("LIST %d" % lst,))
    ins = ins.replace("FVAR 1.0", "FVAR " + t.osf_of(ins, lines, tmp_path / "osf"))
    out = listing_check.run_both(ins, "\n".join(lines) + "\n", tmp_path / "check", "cmp")
    report = fcf_check.compare(out["shelxl_fcf"], out["takanawa_fcf"], "cmp")
    assert out["shelxl_fcf"].strip() and t.fcf_agrees(report), fcf_check.format_report(report)
    assert report.n_rows == (320 if lst == 4 else 115)
    check = listing_check.check(out["shelxl"][0], out["shelxl"][1], out["takanawa"][0], out["takanawa"][1], "cmp",
                                symmetry=out["symmetry"], ties=out["ties"])
    merged = [p for p in check.pairs if p.kind == "R1 after merging"]
    assert merged and all(p.layout_ok and p.values_ok is not False for p in merged), listing_check.format_report(check)


@pytest.mark.parametrize("lst", [4, 6])
@pytest.mark.parametrize("finest", ["absent observation", "absent component", "component"])
def test_the_resolution_of_the_header_does_not_count_an_absent_line_as_shelxl_does(tmp_path, finest, lst):
    """The finest line of the file (d 0.48, the data have 0.90) is an observation that is systematically absent (h0l, l odd) in a
    group that has a present component, or a component that is: shelxl's `_reflns_d_resolution_high` is that of the finest line that
    is not absent (0.8033, a component of the fine line of the other group), and where the finest line is a present component it is
    its d (0.4983).  (takanawa counted the absent line: 0.4834.)"""
    s = t.synth(d_min=0.9)
    idx = list(s.indices)
    absent, present = (12, 0, 13), (12, 0, 12)
    groups = [[(hs.apply_law(LAW2, h), -2), (h, 1)] for h in idx[:150]]
    groups += {"absent observation": [[(idx[3], -2), (absent, 1)]], "absent component": [[(absent, -2), (idx[5], 1)]],
               "component": [[(present, -2), (idx[5], 1)]]}[finest]
    lines = hs.raw_lines(s, groups, lambda b: 0.7 if abs(b) == 1 else 0.3, noise=1.0)
    ins = hs.ins_for(s, basf=[0.3], lists=("LIST %d" % lst,))
    ins = ins.replace("FVAR 1.0", "FVAR " + t.osf_of(ins, lines, tmp_path / "osf"))
    out = listing_check.run_both(ins, "\n".join(lines) + "\n", tmp_path / "check", "cmp")
    report = fcf_check.compare(out["shelxl_fcf"], out["takanawa_fcf"], "cmp")
    assert out["shelxl_fcf"].strip() and t.fcf_agrees(report), fcf_check.format_report(report)
    assert fcf_check.read(out["shelxl_fcf"]).d_high == pytest.approx(0.4983 if finest == "component" else 0.8033, abs=1e-4)


@pytest.mark.parametrize("lst", [4, 6])
def test_lines_that_repeat_an_index_have_a_row_each_in_list_4_and_are_merged_in_list_6(tmp_path, lst):
    """Singles (batch 1) at random symmetry equivalents of a class, one to four of them, each with its own Fo^2 and sigma: LIST 4
    has a row for each line in the order of the file, with the index as written (a Friedel opposite or an equivalent, or the
    same index again); LIST 6 has the class once, averaged with the weights of SHELX's merging."""
    s = t.synth(d_min=1.0)
    lines = repeated_indices(s)
    report, out = run_fcf(tmp_path, s, dict(), lines, 0, lst)
    assert_fcf(report, out, lst)
    rows = fcf_check.read(out["shelxl_fcf"]).rows
    indices = [r.hkl for r in rows]
    if lst == 4:
        assert len(rows) == len(lines) - 1 and len(set(indices)) < len(indices)
        assert indices == [tuple(int(l[i:i + 4]) for i in (0, 4, 8)) for l in lines[:-1]]
    else:
        assert 0 < len(rows) < len(lines) - 1


@pytest.mark.slow
@pytest.mark.parametrize("lst", [4, 6])
def test_lines_that_repeat_an_index_agree_with_shelxl_in_a_group_with_f_double_prime(tmp_path, lst):
    """The Friedel opposites of P2(1)2(1)2(1) with f'' are two lines of one class of LIST 6 (their |F| differ), two rows of LIST 4."""
    s = t.synth("P 21 21 21", seed=6, d_min=1.0, anomalous=True, cell=(7.9, 6.4, 10.8, 90.0, 90.0, 90.0))
    report, out = run_fcf(tmp_path, s, dict(), repeated_indices(s, seed=6), 0, lst)
    assert_fcf(report, out, lst)


@pytest.mark.slow
@pytest.mark.parametrize("lst", [4, 6])
def test_the_rows_of_the_groups_that_are_dropped_or_have_an_absent_observation_agree_with_shelxl(tmp_path, lst):
    """The rows of LIST 4 and the classes of LIST 6 for groups with an absent observation (the measurement is the last component
    that is not absent: its index, Fo^2 and sigma), groups dropped by OMIT h k l, SHEL and absence, and the components they
    leave."""
    s = t.synth(d_min=0.9)
    N = ["p-", "p+"]
    forms = {
        "absent observation": [N, ["p-", "a+"], N, ["p-", "p-", "a+"], N],
        "dropped": [N, ["p-", "p+!"], ["a+"], N, ["p-", "f+"], ["a-", "p+"], ["f-", "p+"], N],
        "more input": None,
    }
    for name, spec in forms.items():
        if spec is None:
            lines, extra = t.more_input(s)
        else:
            lines, omits = t.stream_input(s, spec, seed=3)
            extra = omits + ["SHEL 20 1.0"]
        report, out = run_fcf(tmp_path / name.replace(" ", "_"), s, dict(basf=[0.3], extra_lines=extra), lines, 0, lst)
        assert t.fcf_agrees(report), "%s: %s" % (name, fcf_check.format_report(report))


@pytest.mark.slow
@pytest.mark.parametrize("extra", [["OMIT -3"], ["OMIT 0 55"], ["MERG 0"], ["MERG 4"]], ids=lambda e: e[0])
@pytest.mark.parametrize("lst", [4, 6])
def test_the_filters_do_not_change_the_fcf_from_shelxls(tmp_path, extra, lst):
    s = t.synth(d_min=1.0)
    report, out = run_fcf(tmp_path, s, dict(basf=[0.3], extra_lines=extra), t.lines_of(s, [LAW2], [0.3], seed=1), 0, lst)
    assert_fcf(report, out, lst)
    report, out = run_fcf(tmp_path / "hklf", s, dict(basf=[0.3], hklf="HKLF 5 2 1 0 0 0 1 0 0 0 1 3"),
                          t.lines_of(s, [LAW2], [0.3], seed=1), 0, lst)
    assert_fcf(report, out, lst)


# ---- a model that does not fit, at L.S. 0 -------------------------------------------------------------------------------------

@pytest.mark.parametrize("lst", [4, 6])
def test_the_scale_of_the_fcf_at_l_s_0_is_the_scale_of_one_pass_of_the_least_squares(tmp_path, lst):
    """A model that lacks an atom, with the overall scale of the input (FVAR 0.99) far from the least-squares scale: shelxl's
    Fo^2/K and Fo'^2 are those of one pass of the least squares at osf^2 (the scale that fourier.one_pass_scale gives), not of the
    fixed point of the least squares (4.6 % lower in the HKLF 4 data of the same model before the fix of T-1b; the HKLF 4 test is in
    test_ls0.py)."""
    s = t.synth(d_min=0.9)
    keep = [0, 1, 2, 3, 4, 6]
    lines = hs.hklf5(s, [LAW2], [0.3], noise=1.0, seed=7)[0]
    ins = hs.subset_ins(s, keep, ls=0, hklf="HKLF 5", extra_lines=["BASF 0.3"], fvar="0.99", lists=("LIST %d" % lst,))
    out = listing_check.run_both(ins, "\n".join(lines) + "\n", tmp_path, "cmp")
    report = fcf_check.compare(out["shelxl_fcf"], out["takanawa_fcf"], "cmp")
    assert t.fcf_agrees(report), fcf_check.format_report(report)


# ---- the difference map and the Q peaks --------------------------------------------------------------------------------------

def map_forms():
    """{name: (structure, BASF values, lines)}: the data of the complete structure; the model given lacks its seventh atom."""
    forms = {}
    s = t.synth(d_min=0.9)
    forms["two domains"] = (s, [0.3], t.lines_of(s, [LAW2], [0.3], seed=2))
    s3 = t.synth(d_min=0.8, seed=9)
    forms["three domains"] = (s3, [0.3, 0.2], t.lines_of(s3, [LAW2, LAW3], [0.3, 0.2], seed=4))
    forms["no BASF"] = (s, [], t.lines_of(s, [LAW2], [0.5], seed=6))
    forms["repeated indices"] = (s, [], repeated_indices(s, seed=8, n=150))
    so = t.synth("P 21 21 21", seed=6, d_min=0.9, anomalous=True, cell=(7.9, 6.4, 10.8, 90.0, 90.0, 90.0))
    forms["P212121 with f'', two domains"] = (so, [0.3], t.lines_of(so, [LAW2], [0.3], seed=3))
    forms["P212121 with f'', three domains"] = (so, [0.3, 0.2], t.lines_of(so, [LAW2, LAW3], [0.3, 0.2], seed=5))
    return forms


def assert_map_agrees(tmp_path, ins, hkl, name, peaks=20, grid_known=False, known_fcf=None, known_r1=None, weak_peak=False, known_flack=False):
    """The lines Highest peak and Deepest hole (takanawa's against shelxl's, and the map of shelxl's own .fcf against them), the REM
    line and the first `peaks` Q peaks of the .res (spec §2: positions 0.02 A, heights 0.02 e/A^3 or 2 %, the same order), on the grid
    takanawa sets; where that is not shelxl's (`grid_known`), takanawa is run again on the grid shelxl printed and the lists are
    compared there.  `known_r1`: the largest difference that the line of the final R1 of name.lst may have (a printed unit)."""
    rows, xs, out = fc.run(ins, hkl, tmp_path, name)
    report = fcf_check.compare(out["shelxl_fcf"], out["takanawa_fcf"], name)
    assert out["shelxl_fcf"].strip() and t.fcf_agrees(report, known_fcf), fcf_check.format_report(report)
    own, _ = fc.shelxl_own_rows(out)
    assert own is not None and all(r.ok for r in own), fc.format_rows(name + ", shelxl's own .fcf", own)
    res_t = (tmp_path / "takanawa" / (name + ".res")).read_text(encoding="latin-1")
    a = fc.q_lines(out["shelxl_res"])
    assert len(a) >= peaks
    want, got = fc.printed_grid(out["shelxl"][1]), fc.printed_grid(out["takanawa"][1])
    same = want is not None and got is not None and fc.same_grid(want, got)
    if same:
        assert all(r.ok for r in rows), fc.format_rows(name, rows)
        # the sections and lines of name.lst and the standard output that the map writes: the grid lines, `Electron density
        # synthesis`, the table of the peaks, the line of the Fourier merging (the lines of the absolute structure are named, D-107)
        check = listing_check.check(out["shelxl"][0], out["shelxl"][1], out["takanawa"][0], out["takanawa"][1], name,
                                    symmetry=out["symmetry"], ties=out["ties"])
        # (the R1 line of the statistics is compared in test_hklf5.py; here, for the inputs that are named, a printed unit of it may
        # differ, where the model lacks an atom and R1 is on the border of the printing of its last digit)
        bad = [p for p in check.pairs if not (p.layout_ok and p.values_ok is not False) and not t.named_absolute(p)
               and not (known_r1 and p.kind == "final R1" and p.layout_ok and t.lines_within(p, known_r1))
               and not (known_flack and t.flack_near(p))]
        assert not bad, listing_check.format_report(check)
        assert set(check.missing) <= t.ABSOLUTE, check.missing
        assert any(p.kind == "R1 after merging" for p in check.pairs)
        result = fc.compare_peak_lists(a, fc.q_lines(res_t), xs, count=peaks)
        if weak_peak and (result.only_shelxl or result.only_takanawa) and not result.misordered:
            # (`weak_peak`: one weak peak of the noise that shelxl's own .fcf, at its two decimals, does not give back either: takanawa's list
            # is the list of that .fcf's map, which is checked here)
            assert len(result.only_shelxl) <= 1 and len(result.only_takanawa) <= 1, fc.format_list(name, result)
            # (the peak without a partner is a weak one: the 6th of the list, 0.73 e/A^3 where it was looked at; it is limited to 1.1 e/A^3,
            # one and a half times that, and to a rank of 4 or below, so that a strong peak that is missing is not excused)
            unpaired = [(i, result.shelxl[i]) for i in result.only_shelxl] + [(i, result.takanawa[i]) for i in result.only_takanawa]
            assert all(q.height <= 1.1 and i >= 3 for i, q in unpaired), fc.format_list(name, result)
            from_own = fc.takanawa_peaks_against_own(out, peaks)
            assert from_own is not None and not (from_own.only_shelxl or from_own.only_takanawa or from_own.misordered), fc.format_list(name, from_own)
        else:
            assert not (result.only_shelxl or result.only_takanawa or result.misordered), fc.format_list(name, result)
        assert fc.compare_rem(out["shelxl_res"], res_t) == []
        assert fc.q_lines(res_t) and "Q1 " in res_t
    else:
        assert grid_known, "the grid is not shelxl's: %s / %s" % (want, got)
        used = (tmp_path / "shelxl" / (name + ".ins")).read_text(encoding="latin-1")     # (with the DISP lines that run_both learned)
        on = fc.run_takanawa(fc.with_grid(used, fc.grid_instructions(out["shelxl"][1])), hkl, tmp_path / "on_grid", name)
        # the lines Highest peak and Deepest hole of the run on shelxl's grid, against shelxl's
        rows_on, _, _ = fc.analyse({**out, "takanawa": on["takanawa"]}, ins)
        assert all(r.ok for r in rows_on), fc.format_rows(name + ", on shelxl's grid", rows_on)
        result = fc.compare_peak_lists(a, fc.q_lines(on["takanawa_res"]), xs, count=peaks)
        # (a peak at the end of a list that the other list has just after its end is tied, in the matching of the lists: COD 2023094
        # only, where the 20th and 21st peaks have the same height)
        ties = 1 if name in TIED_PEAK else 0
        assert len(result.only_shelxl) <= ties and len(result.only_takanawa) <= ties and not result.misordered, fc.format_list(name, result)
        assert fc.compare_rem(out["shelxl_res"], on["takanawa_res"]) == []
    return rows, result


# the printed unit of the final R1 (0.0001), where R1 is on the border of the printing of its last digit: the input of the three domains of
# P2(1)2(1)2(1) with f'' at L.S. 0 (shelxl 0.1389, takanawa 0.1390 for 952 reflections of Fo > 4 sigma) and COD 2023092 at L.S. 15
# (0.0675 against 0.0674, the R1(Fo>4sigma) of D-132 (f)); the other 39 inputs of the map have the line as shelxl prints it
KNOWN_R1 = {("P212121 with f'', three domains", 0): 1.1e-4, ("2023092", 15): 1.1e-4}


def map_ins(s, basf, ls, lines):
    """The .ins of the model that lacks the seventh atom, with the BASF values, FMAP 2 and PLAN 20 (FVAR 1.0: the caller puts the
    scale of the least squares in at L.S. 0)."""
    keep = [0, 1, 2, 3, 4, 6]
    extra = (["BASF " + " ".join("%g" % b for b in basf)] if basf else []) + ["FMAP 2", "PLAN 20"]
    return hs.subset_ins(s, keep, ls=ls, hklf="HKLF 5", extra_lines=extra, fvar="1.0", lists=("LIST 6",))


@pytest.mark.parametrize("ls", [0, 15])
def test_the_difference_map_of_two_domains_agrees_with_shelxl(tmp_path, ls):
    s, basf, lines = map_forms()["two domains"]
    ins = map_ins(s, basf, ls, lines)
    if not ls:
        ins = ins.replace("FVAR 1.0", "FVAR " + t.osf_of(ins, lines, tmp_path / "osf"))
    assert_map_agrees(tmp_path, ins, "\n".join(lines) + "\n", "cmp")


@pytest.mark.slow
@pytest.mark.parametrize("ls", [0, 15])
@pytest.mark.parametrize("form", list(map_forms()), ids=list(map_forms()))
def test_the_difference_map_of_the_synthetic_forms_agrees_with_shelxl(tmp_path, form, ls):
    s, basf, lines = map_forms()[form]
    ins = map_ins(s, basf, ls, lines)
    if not ls:
        ins = ins.replace("FVAR 1.0", "FVAR " + t.osf_of(ins, lines, tmp_path / "osf"))
    assert_map_agrees(tmp_path, ins, "\n".join(lines) + "\n", "cmp", known_r1=KNOWN_R1.get((form, ls)))


@pytest.mark.slow
def test_the_difference_map_of_a_model_that_does_not_fit_agrees_with_shelxl_at_l_s_0(tmp_path):
    """FVAR 0.99 against a least-squares scale of 0.5: the scale of the Fo' of the map is that of one pass of the least squares at
    osf^2 (as in HKLF 4 data), and so is the scale of the .fcf (fcf_scale)."""
    s, basf, lines = map_forms()["two domains"]
    ins = map_ins(s, basf, 0, lines).replace("FVAR 1.0", "FVAR 0.99")
    assert_map_agrees(tmp_path, ins, "\n".join(lines) + "\n", "cmp")


# ---- the polar axis of P2(1) with f'' -------------------------------------------------------------------------------------------

# The model that lacks an atom, refined for 15 cycles in P2(1) with f'' (structure seed 11, the data of seed 3: two domains in HKLF 5,
# one in HKLF 4), has the whole structure shifted along the polar axis b against shelxl's, by the same amount for every atom: the
# origin along the axis is free, and the two programs leave it at another place (I-9, D-132 (e); a shift of 0.0004 A for the complete
# model, 0.009 to 0.011 A where the model lacks an atom, HKLF 4 as well as HKLF 5: findings `T-1b fix`).  The phases of the .fcf
# differ by that shift (360 degrees x k x dy: 3.7 and 4.3 degrees at k = 7), and the Q peaks of the noise, which are flat, move
# by more than their position tolerance (the weakest of the first 20; the ones that are not paired are listed).  What was seen
# (HKLF 5 / HKLF 4): the shift 0.0092 / 0.0107 A (the atoms differ by 0.0001 / 0.001 A among themselves), x and z of the atoms
# 0.0002 / 0.0008 A, Q peaks not paired 1 / 0, the largest position 0.0115 / 0.0119 A and height 0.05 / 0.03 e/A^3 of the pairs,
# the phases 3.7 / 4.3 degrees; the limits are about 1.5 times that
POLAR_MAP = {
    "HKLF 5": dict(shift=0.014, spread=0.0005, other=0.0004, unpaired=2, position=0.0175, height=0.075, phase=5.6),
    "HKLF 4": dict(shift=0.0165, spread=0.0015, other=0.0012, unpaired=1, position=0.018, height=0.045, phase=6.5),
}


@pytest.mark.slow
@pytest.mark.parametrize("seeds", [(11, 3), (12, 8)], ids=["structure 11, data 3", "structure 12, data 8"])
@pytest.mark.parametrize("kind", ["HKLF 5", "HKLF 4"])
def test_the_difference_map_of_p21_with_f_double_prime_differs_by_the_shift_along_the_polar_axis_as_hklf_4_data_do(tmp_path, kind, seeds):
    """The map of HKLF 5 data of P2(1) with f'', after 15 cycles of a model that lacks an atom, and the same structure's HKLF 4 data
    (one domain): the grid is shelxl's (the resolution of all the lines, the components': the fix of T-1b), the lines Highest peak
    and Deepest hole agree, and the rest is the shift of the whole structure along b (limits in POLAR_MAP, about 1.5 times what was
    seen) with the Q peaks and phases that follow from it.  The second structure has a shift of 0.0006 A and, in HKLF 5 data, the
    components that are finer than the measurements: the grid of the map, 17 nodes along the first axis, was 16 before the fix."""
    want = POLAR_MAP[kind]
    structure, data = seeds
    s = t.synth("P 1 21 1", seed=structure, d_min=0.9, anomalous=True)
    if kind == "HKLF 5":
        lines = t.lines_of(s, [LAW2], [0.3], seed=data)
        ins = map_ins(s, [0.3], 15, lines)
    else:
        lines = [line[:28] for line in hs.raw_lines(s, [[(h, 1)] for h in s.indices], lambda b: 1.0, noise=1.0, seed=data)]
        ins = hs.subset_ins(s, [0, 1, 2, 3, 4, 6], ls=15, hklf="HKLF 4", extra_lines=["FMAP 2", "PLAN 20"], fvar="1.0", lists=("LIST 6",))
    rows, xs, out = fc.run(ins, "\n".join(lines) + "\n", tmp_path, "cmp")
    assert fc.same_grid(fc.printed_grid(out["shelxl"][1]), fc.printed_grid(out["takanawa"][1]))
    assert all(r.ok for r in rows), fc.format_rows(kind, rows)
    # the atoms: the same shift of all of them along b, the rest of the coordinates the same
    sites = {p: {a.label: a.site for a in fc.fourier.output_structure(fc.build.build(out[p + "_res"])).scatterers()} for p in ("shelxl", "takanawa")}
    cell = xs.unit_cell().parameters()
    assert sites["shelxl"].keys() == sites["takanawa"].keys() and len(sites["shelxl"]) == 6
    delta = {n: [(sites["shelxl"][n][i] - sites["takanawa"][n][i]) * cell[i] for i in range(3)] for n in sites["shelxl"]}
    along_b = [d[1] for d in delta.values()]
    assert abs(sum(along_b) / len(along_b)) <= want["shift"], delta
    assert max(along_b) - min(along_b) <= want["spread"], delta
    assert max(abs(d[i]) for d in delta.values() for i in (0, 2)) <= want["other"], delta
    # the Q peaks
    result = fc.compare_peak_lists(fc.q_lines(out["shelxl_res"]), fc.q_lines(out["takanawa_res"]), xs, count=20)
    assert result.n_shelxl == result.n_takanawa == 20
    assert len(result.only_shelxl) <= want["unpaired"] and len(result.only_takanawa) <= want["unpaired"] and not result.misordered, fc.format_list(kind, result)
    assert result.max_d_position <= want["position"] and result.max_d_height <= want["height"], fc.format_list(kind, result)
    # the .fcf: the same rows, and the phases that differ by the shift
    report = fcf_check.compare(out["shelxl_fcf"], out["takanawa_fcf"], kind)
    assert report.same_reflections and not report.header and report.phase_max <= want["phase"], fcf_check.format_report(report)


# ---- the COD structures ------------------------------------------------------------------------------------------------------

# the structures whose automatic grid (grids.py: a fit) is not shelxl's: 2023253, 2022754, 2023094 (a triclinic and two monoclinic
# cells; the rule has the same limit with HKLF 4 data: 7 of 34, docs/findings/qpeaks.md).  Their lists are compared on shelxl's grid
GRID_NOT_SHELXLS = {"2023253", "2022754", "2023094"}
# the structure whose 20 peaks on shelxl's grid are 19 and a tie at the end of the list (1 of 20 differs: the 20th and the 21st have the
# same height); the other two have 20 of 20
TIED_PEAK = {"2023094"}
# the printed unit of Fc^2 (0.01) is more than 0.05 sigma where sigma is 0.1 to 0.2 (2022754: Cu K-alpha data of small
# intensities; 0.143 sigma at most at L.S. 0, 0.111 at L.S. 15): in this test only, Fc^2 of LIST 4 may differ by one printed unit
# (|dFc^2| <= 0.01, and 1e-6 of Fc^2 over it: the strongest reflection, 18812.21 against 18812.23, is two printed units and 1e-6 of its
# value, 0.001 sigma), and everything else is judged as it is
FC2_PRINTED_UNIT = {"2022754"}
PRINTED_UNIT = 0.01
PRINTED_RELATIVE = 1e-6


@pytest.mark.slow
@pytest.mark.parametrize("ls", [0, 15])
@pytest.mark.parametrize("name", t.ADJUSTMENT + t.CHECK + t.RESTRAINED)
def test_cod_hklf5_fcf_list_4_agrees_with_shelxl(tmp_path, name, ls):
    """LIST 4 of the deposit's .res and .hkl with L.S. 0 or 15 (the first of them at the FVAR of the deposit)."""
    if ls == 0 and name in t.RESTRAINED:
        pytest.skip("the structures with restraints are compared at L.S. 15")
    dep = cifref.read_deposit(COD / (name + ".cif"))
    ins = shelxl.edited(dep.res_text, drop={"ACTA", "LIST", "FMAP", "PLAN", "GRID"}, ls_cycles=ls, add=["LIST 4"])
    out = listing_check.run_both(ins, dep.hkl_text, tmp_path, name)
    report = fcf_check.compare(out["shelxl_fcf"], out["takanawa_fcf"], name)
    known = {**t.KNOWN_FCF.get(name, {}), **(t.KNOWN_FCF_15.get(name, {}) if ls else {})}
    if name in FC2_PRINTED_UNIT:
        known["fc2"] = float("inf")
        rows = list(zip(fcf_check.read(out["shelxl_fcf"]).rows, fcf_check.read(out["takanawa_fcf"]).rows))
        worst = max(abs(x.values["fc2"] - y.values["fc2"]) - PRINTED_RELATIVE * abs(x.values["fc2"]) for x, y in rows)
        assert worst <= PRINTED_UNIT + 1e-6, "Fc^2 differs by more than a printed unit: %s" % worst
    assert out["shelxl_fcf"].strip() and t.fcf_agrees(report, known), fcf_check.format_report(report)
    assert report.n_rows > 1000 and fcf_check.read(out["takanawa_fcf"]).list_code == 4


@pytest.mark.slow
@pytest.mark.parametrize("ls", [0, 15])
@pytest.mark.parametrize("name", t.ADJUSTMENT + t.CHECK + t.RESTRAINED)
def test_cod_hklf5_fcf_list_6_and_difference_map_agree_with_shelxl(tmp_path, name, ls):
    """LIST 6, FMAP 2 and PLAN 20 with the deposit's model (L.S. 0 or 15): the .fcf, the Highest peak and Deepest hole lines, the REM
    line and the 20 Q peaks; and the sections of name.lst that the map writes."""
    if ls == 0 and name in t.RESTRAINED:
        pytest.skip("the structures with restraints are compared at L.S. 15")
    dep = cifref.read_deposit(COD / (name + ".cif"))
    ins = shelxl.edited(dep.res_text, drop={"ACTA", "LIST", "FMAP", "PLAN", "GRID"}, ls_cycles=ls, add=["LIST 6", "FMAP 2", "PLAN 20"])
    known = {**t.KNOWN_FCF.get(name, {}), **(t.KNOWN_FCF_15.get(name, {}) if ls else {})}
    assert_map_agrees(tmp_path, ins, dep.hkl_text, name, grid_known=name in GRID_NOT_SHELXLS, known_fcf=known,
                      known_r1=KNOWN_R1.get((name, ls)))
