"""R_free: `L.S. n -m`, `L.S. n -1` and the positive nrf of `L.S. n nrf` (docs/findings/rfree.md).

Which reflections are free (every m-th of the .fcf's order; those whose measurements all have a negative batch number), what the
statistics, the lines and the files say about them, and the delayed ANIS of a positive nrf.  The agreement with shelxl is in
tests/shelxl/test_rfree.py.
"""
import re
import sys
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest
from cctbx import crystal, miller
from cctbx.array_family import flex

from takanawa import fcf, job, refine, reflections, rfree
from takanawa.shelx import insfile, lexer, policy, write_res

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts" / "dev"))
import probe_lsx_nextra as probe          # noqa: E402


def array(symbol, indices, anomalous=True):
    symmetry = crystal.symmetry((10, 11, 12, 90, 90, 90), symbol)
    return miller.array(miller.set(symmetry, flex.miller_index(indices), anomalous_flag=anomalous),
                        data=flex.double([1.0] * len(indices)), sigmas=flex.double([0.1] * len(indices)))


def read(line):
    return insfile.read("TITL t\nCELL 0.71 10 11 12 90 90 90\nZERR 1 0 0 0 0 0 0\nLATT 1\nSFAC C\nUNIT 1\n%s\nFVAR 1\n"
                        "C1 1 0.1 0.2 0.3 11 0.05\nHKLF 4\nEND\n" % line)


# ---- the last L.S. or CGLS line decides --------------------------------------------------------------------------------------------

@pytest.mark.parametrize("lines, cycles, extra, keyword", [
    (["L.S. 4 -10", "L.S. 5"], 5, (), "L.S."),                    # a number left out is 0: the nrf of the line before is not kept
    (["L.S. 5", "L.S. 4 -10"], 4, (-10.0,), "L.S."),
    (["CGLS 4 -10", "L.S. 5"], 5, (), "L.S."),
    (["L.S. 4 -10", "CGLS 5"], 5, (), "CGLS"),
    (["L.S. 4 -10 6", "L.S. 5 -3"], 5, (-3.0,), "L.S."),          # and the nextra neither
    (["L.S. 4 -10", "L.S."], 0, (), "L.S."),                      # a bare line is L.S. 0 0 0
    (["L.S. 4 -10", "CGLS"], 0, (), "CGLS"),
    (["L.S."], 0, (), "L.S."),
])
def test_the_last_l_s_or_cgls_line_decides_the_cycles_the_nrf_and_the_nextra(lines, cycles, extra, keyword):
    ins = read("\n".join(lines))
    assert (ins.ls_cycles, ins.ls_extra) == (cycles, extra)
    assert (ins.nrf, ins.nextra) == ((extra[0] if extra else 0.0), (extra[1] if len(extra) > 1 else 0.0))
    from takanawa import listing_values
    assert listing_values.conjugate_gradient(ins) == (keyword == "CGLS")


# ---- which reflections are free ---------------------------------------------------------------------------------------------

@pytest.mark.parametrize("line, every, batches", [("L.S. 4", 0, False), ("L.S. 4 0", 0, False), ("L.S. 4 -10", 10, False),
                                                  ("CGLS 4 -2 5", 2, False), ("L.S. 4 -1", 0, True), ("L.S. 4 3", 0, False)])
def test_the_number_of_the_free_reflections_and_the_batch_flags_come_from_nrf(line, every, batches):
    ins = read(line)
    assert (rfree.free_every(ins), rfree.flags_from_batches(ins)) == (every, batches)


def test_every_mth_reflection_in_the_order_of_the_fcf_is_free():
    """The index that the .fcf writes is the largest (l, k, h) of the class; with no symmetry and the Friedel opposites apart that
    is the index itself, so the free ones are the m-th, 2m-th ... in ascending (l, k, h)."""
    indices = [(1, 0, 0), (0, 0, 1), (0, 1, 0), (2, 0, 0), (0, 0, 2), (1, 1, 0), (0, 2, 0), (-1, 0, 1), (1, 0, 1), (0, 1, 1)]
    fo = array("P1", indices)
    order = sorted(range(len(indices)), key=lambda i: (indices[i][2], indices[i][1], indices[i][0]))
    mask = rfree.free_mask(fo, 3)
    assert [i for i in range(len(indices)) if mask[i]] == sorted(order[2::3])
    assert mask.sum() == len(indices) // 3
    assert not rfree.free_mask(fo, 11).any()                       # fewer reflections than m: none is free
    assert rfree.free_mask(fo, 2).sum() == 5


def test_the_order_is_that_of_the_representative_of_the_class():
    """P-1: (-1, 0, 1) and (1, 0, -1) are one class, and the .fcf writes the one of the larger l: (-1, 0, 1)."""
    indices = [(1, 0, -1), (0, 0, 1), (0, 1, 0), (1, 0, 0)]       # the asymmetric unit may hold either of a class
    fo = array("P-1", indices, anomalous=False)
    order, keys = rfree.order_of_the_fcf(fo)
    assert keys[0] == (-1, 0, 1)
    ranks = [keys[i] for i in order]
    assert ranks == sorted(ranks, key=lambda k: (k[2], k[1], k[0]))


def test_split_gives_the_refinement_the_work_set_and_keeps_the_rest():
    fo = array("P1", [(h, k, l) for h in range(4) for k in range(3) for l in range(1, 4)])
    free = rfree.split(fo, 4)
    assert free.work.size() + free.free.size() == fo.size() == 36 and free.n_free == 9
    assert set(map(tuple, free.work.indices())).isdisjoint(set(map(tuple, free.free.indices())))


# ---- the batch numbers of the file -----------------------------------------------------------------------------------------------

def hkl_text(rows):
    return "".join("%4d%4d%4d%8.2f%8.2f%s\n" % (*h, 100.0, 5.0, batch) for h, batch in rows) + "   0   0   0    0.00    0.00\n"


@pytest.mark.parametrize("field, number", [("%4d" % -1, -1), ("-1  ", -1), (" -1", -1), ("\t-1", -1), ("%4d" % -2, -2), ("%4d" % 5, 5),
                                           ("", None), ("   %4d" % -1, None)])
def test_the_batch_number_is_the_i4_of_columns_29_to_32(field, number):
    """As iotbx and shelxl read them (docs/findings/rfree.md): blanks do not count, and a number that starts in column 31 or later
    is none (the line has no batch number then)."""
    numbers = reflections.read_batch_numbers(hkl_text([((1, 0, 0), field), ((2, 0, 0), field)]))
    assert (None if numbers is None else list(numbers)) == (None if number is None else [number, number])


def test_a_reflection_is_free_only_when_every_measurement_of_it_has_a_negative_batch_number():
    """P-1: (1, 0, 0) and (-1, 0, 0) are the same reflection, and (0, 1, 0) is another."""
    rows = [((1, 0, 0), -1), ((-1, 0, 0), -1), ((0, 1, 0), -1), ((0, -1, 0), 1), ((0, 0, 1), 1), ((0, 0, -1), 1)]
    symmetry = crystal.symmetry((10, 11, 12, 90, 90, 90), "P-1")
    raw = reflections.read_hklf4(hkl_text([(h, "%4d" % b) for h, b in rows]), symmetry)
    numbers = reflections.read_batch_numbers(hkl_text([(h, "%4d" % b) for h, b in rows]))
    merged = array("P-1", [(1, 0, 0), (0, 1, 0), (0, 0, 1)], anomalous=False).map_to_asu()
    mask = rfree.batch_free_mask(raw, numbers, merged)
    assert {tuple(h): bool(m) for h, m in zip(merged.indices(), mask)} == {
        tuple(h): h in ((1, 0, 0), (-1, 0, 0)) for h in merged.indices()}


def test_no_batch_numbers_leave_nothing_free():
    merged = array("P-1", [(1, 0, 0)], anomalous=False)
    assert not rfree.batch_free_mask(None, None, merged).any()


# ---- the statistics and the lines ---------------------------------------------------------------------------------------------------

def test_free_statistics_are_r1_of_the_free_reflections_with_sums_on_the_scale_of_fc():
    fo_sq = np.array([400.0, 100.0, 25.0, -5.0])
    sigma = np.array([4.0, 4.0, 4.0, 4.0])
    fc_sq = np.array([16.0, 4.0, 2.0, 0.0])
    free = rfree.statistics(fo_sq, sigma, fc_sq, 25.0)
    fo = np.array([4.0, 2.0, 1.0, 0.0])               # Fo on the scale of Fc: sqrt(Fo^2 / K) (a negative Fo^2 is 0)
    fc = np.array([4.0, 2.0, np.sqrt(2.0), 0.0])
    assert (free.n_gt, free.n_all) == (3, 4)          # Fo^2 above 2 sigma(Fo^2) = 8 for the first three, not for the last
    assert free.sum_fo_all == pytest.approx(fo.sum()) and free.sum_diff_all == pytest.approx(np.abs(fo - fc).sum())
    assert free.r1_all == pytest.approx(np.abs(fo - fc).sum() / fo.sum())
    assert free.r1_gt == pytest.approx(np.abs(fo - fc)[:3].sum() / fo[:3].sum())


def test_free_statistics_of_no_reflection_are_zero():
    free = rfree.statistics([], [], [], 1.0)
    assert (free.n_gt, free.n_all, free.r1_gt, free.r1_all) == (0, 0, 0.0, 0.0)
    assert rfree.r1_free_line(free) == "R1(Free) = 0.0000 for 0 Fo > 4sig(Fo) and 0.0000 for all 0 data"
    assert rfree.nfree_lines(free) == (" Nfree(I>2sig)      0   Sum|Fo-Fc| 0.000000E+00   Sum(Fo) 0.000000E+00",
                                       " Nfree(all)         0   Sum|Fo-Fc| 0.000000E+00   Sum(Fo) 0.000000E+00")


@pytest.mark.parametrize("value, text", [(0.0, "0.000000E+00"), (123.456, "0.123456E+03"), (3012.34, "0.301234E+04"),
                                         (0.5, "0.500000E+00"), (0.05, "0.500000E-01"), (999.9999996, "0.100000E+04"),
                                         (1e-7, "0.100000E-06")])
def test_the_sums_are_written_as_fortran_writes_an_e_format(value, text):
    assert rfree.fortran_e(value) == text


def test_the_free_lines_are_shelxls_form():
    free = rfree.FreeStatistics(n_gt=300, sum_diff_gt=123.456, sum_fo_gt=3012.34, n_all=310, sum_diff_all=126.789, sum_fo_all=3043.21)
    assert rfree.nfree_lines(free) == (" Nfree(I>2sig)    300   Sum|Fo-Fc| 0.123456E+03   Sum(Fo) 0.301234E+04",
                                       " Nfree(all)       310   Sum|Fo-Fc| 0.126789E+03   Sum(Fo) 0.304321E+04")
    assert rfree.r1_free_line(free) == "R1(Free) = 0.0410 for 300 Fo > 4sig(Fo) and 0.0417 for all 310 data"


def test_the_rem_line_of_the_res_is_in_front_of_r1():
    free = rfree.FreeStatistics(n_gt=97, sum_diff_gt=2.0, sum_fo_gt=100.0, n_all=105, sum_diff_all=2.5, sum_fo_all=105.0)
    stats = SimpleNamespace(wr2=0.0572, goof=1.002, r1_gt=0.0196, n_gt=883, r1_all=0.0221, n_all=946, n_parameters=67, free=free)
    lines = write_res.tail_lines("t", stats=stats, n_restraints=0, restrained_goof=1.002)
    at = [i for i, line in enumerate(lines) if line.startswith("REM R1")]
    assert [lines[i][:10] for i in at] == ["REM R1(Fre", "REM R1 = 0"]
    assert lines[at[0]] == "REM R1(Free) = 0.0200 for 97 Fo > 4sig(Fo) and 0.0238 for all 105 data" and at[1] == at[0] + 1
    stats.free = None
    assert not any("Free" in line for line in write_res.tail_lines("t", stats=stats, n_restraints=0, restrained_goof=1.002))


def test_the_fcf_has_the_status_x_for_a_free_reflection():
    document = fcf.Document(name="t", title="t", list_code=4, f_calc_max=1.0, f000=1.0, d_high=1.0,
                            reflections=[fcf.Reflection(hkl=(1, 0, 0), f_sq_calc=1.0, f_sq_meas=1.0, f_sq_sigma=0.1),
                                         fcf.Reflection(hkl=(2, 0, 0), f_sq_calc=2.0, f_sq_meas=2.0, f_sq_sigma=0.1, status="x")])
    rows = [line for line in fcf.write(document).splitlines() if re.match(r"\s+\d+\s+0\s+0 ", line)]
    assert [line.split()[-1] for line in rows] == ["o", "x"]


def test_the_worst_row_of_a_free_reflection_has_the_star():
    from takanawa import listing
    assert listing.worst_row((3, 1, 2), 412.38, 301.20, 5.67, 0.041, 1.98, starred=True) == (
        " *   3   1   2        412.38        301.20       5.67       0.041       1.98")


# ---- Sigma-A ----------------------------------------------------------------------------------------------------------------------

def hand_sigma_a(fo_sq, fc_sq, shell, free):
    """sqrt(S(ab) / sqrt(S(aa) S(bb))) of a = Eo^2 - 1, b = Ec^2 - 1 over each set, the shell means over every reflection, written out
    the long way (the function takes the shells from the spacings, this one is given them)."""
    fo_sq, fc_sq, shell, free = (np.asarray(v) for v in (fo_sq, fc_sq, shell, free))
    a = np.array([fo_sq[i] / fo_sq[shell == shell[i]].mean() - 1 for i in range(len(fo_sq))])
    b = np.array([fc_sq[i] / fc_sq[shell == shell[i]].mean() - 1 for i in range(len(fc_sq))])
    out = []
    for part in (free, ~free):
        out.append(np.sqrt((a[part] * b[part]).sum() / np.sqrt((a[part] ** 2).sum() * (b[part] ** 2).sum())))
    return out


def test_sigma_a_is_the_root_of_the_correlation_of_the_normalised_intensities_with_the_shell_means_over_all_reflections():
    """Eight reflections: four shells of two; two of them are free."""
    d = np.array([2.0, 1.9, 1.8, 1.7, 1.6, 1.5, 1.4, 1.3])
    fo_sq = np.array([10.0, 14.0, 8.0, 12.0, 3.0, 5.0, 2.0, 6.0])
    fc_sq = np.array([11.0, 13.0, 9.0, 11.0, 3.5, 4.0, 2.5, 5.0])
    free = np.array([True, False, False, False, False, True, False, False])
    shell = rfree.sigma_a_shells(d)
    assert shell.tolist() == [0, 0, 1, 1, 2, 2, 3, 3]
    assert rfree.sigma_a(fo_sq, fc_sq, d, free) == pytest.approx(tuple(hand_sigma_a(fo_sq, fc_sq, shell, free)), rel=1e-12)
    # the means of a shell are those of both of its reflections, the free one too: with the mean of the work reflection alone the
    # normalised intensities are all zero
    assert rfree.sigma_a(fo_sq, fc_sq, d, free)[0] != 1.0


@pytest.mark.parametrize("n, count", [(0, 0), (1, 1), (3, 1), (8, 4), (30, 15), (31, 15), (1000, 15)])
def test_the_shells_hold_equal_numbers_of_reflections_in_order_of_resolution(n, count):
    d = 1.0 + np.arange(n)[::-1] / 10.0                    # the first reflection has the lowest resolution
    shell = rfree.sigma_a_shells(d)
    assert (shell.max() + 1 if n else 0) == count
    if n:
        sizes = np.bincount(shell)
        assert sizes.max() - sizes.min() <= 1 and (np.diff(shell) >= 0).all()      # the lowest-resolution (largest d) reflections come first
        assert shell[0] == 0 and shell[-1] == count - 1


def test_the_free_reflections_are_in_the_shell_means_not_only_in_their_own_sums():
    """A free reflection far from the mean of its shell moves that mean, and so the normalised intensities of the working reflections."""
    d = np.array([2.0, 1.9, 1.8, 1.7, 1.6, 1.5])
    fo_sq = np.array([100.0, 10.0, 11.0, 9.0, 10.0, 10.0])
    fc_sq = np.array([90.0, 11.0, 10.0, 10.0, 9.0, 11.0])
    free = np.array([True, False, False, False, False, False])
    shell = rfree.sigma_a_shells(d)
    assert shell.tolist() == [0, 0, 1, 1, 2, 2]
    with_free = rfree.sigma_a(fo_sq, fc_sq, d, free)
    assert with_free[1] == pytest.approx(hand_sigma_a(fo_sq, fc_sq, shell, free)[1])
    # the same with the shell of the free reflection holding its work neighbour alone: the work value is that of a normalisation
    # that did not see the free reflection, and it is not the same
    a = fo_sq / np.array([fo_sq[:2].mean()] * 2 + [fo_sq[2:4].mean()] * 2 + [fo_sq[4:].mean()] * 2) - 1
    b = fc_sq / np.array([fc_sq[:2].mean()] * 2 + [fc_sq[2:4].mean()] * 2 + [fc_sq[4:].mean()] * 2) - 1
    assert with_free[1] == pytest.approx(np.sqrt((a[1:] * b[1:]).sum() / np.sqrt((a[1:] ** 2).sum() * (b[1:] ** 2).sum())))
    a0, b0 = fo_sq[1] / fo_sq[1] - 1, fc_sq[1] / fc_sq[1] - 1
    assert a0 == b0 == 0.0 and with_free[1] != 0.0                       # without the free reflection that shell would give zeros
    assert with_free[0] == pytest.approx(1.0)                           # one free reflection: the sign of a b only


def test_sigma_a_of_perfect_agreement_is_one_and_of_opposite_trends_is_nan():
    rng = np.random.default_rng(3)
    d = np.linspace(2.0, 0.8, 200)
    fc_sq = rng.exponential(100.0, 200)
    free = np.zeros(200, dtype=bool)
    free[::10] = True
    assert rfree.sigma_a(fc_sq, fc_sq, d, free) == pytest.approx((1.0, 1.0))
    # Fo^2 high where Fc^2 is low within each shell: the correlation is negative, and SHELXL writes NaN
    reference, working = rfree.sigma_a(fc_sq.max() - fc_sq + 1.0, fc_sq, d, free)
    assert np.isnan(reference) and np.isnan(working)


@pytest.mark.parametrize("fo_sq, fc_sq, free, expected", [
    ([], [], [], (np.nan, np.nan)),                                                                     # nothing at all
    ([5.0, 5.0, 5.0, 5.0], [1.0, 2.0, 3.0, 4.0], [True, False, False, False], (np.nan, np.nan)),       # Fo^2 on the mean everywhere
    ([0.0, 0.0, 0.0, 0.0], [1.0, 2.0, 3.0, 4.0], [True, False, False, False], (np.nan, np.nan)),       # a shell mean of zero
    ([1.0, 2.0, 3.0, 4.0], [1.0, 2.0, 3.0, 4.0], [False] * 4, (np.nan, 1.0)),                            # no free reflection
])
def test_sigma_a_of_degenerate_sets_is_nan_and_not_an_error(fo_sq, fc_sq, free, expected):
    assert rfree.sigma_a(fo_sq, fc_sq, np.linspace(2, 1, len(fo_sq)), free) == pytest.approx(expected, nan_ok=True)


def test_the_sigma_a_line_is_shelxls_form_with_nan_and_the_ratio_of_the_unrounded_values():
    assert (rfree.sigma_a_line(0.98691, 0.98249) == "Sigma-A = 0.9869 for reference set and 0.9825 for working set, ratio = 1.0045")
    # 0.99957 / 0.99973 = 0.99984 prints 0.9998, though the two values print 0.9996 and 0.9997 (0.9999 as a ratio of the printed ones): the
    # ratio is that of the unrounded values, as SHELXL's is
    assert rfree.sigma_a_line(0.99957, 0.99973) == "Sigma-A = 0.9996 for reference set and 0.9997 for working set, ratio = 0.9998"
    assert rfree.sigma_a_line(0.3939, float("nan")) == "Sigma-A = 0.3939 for reference set and    NaN for working set, ratio =    NaN"
    assert rfree.sigma_a_line(float("nan"), 0.1073) == "Sigma-A =    NaN for reference set and 0.1073 for working set, ratio =    NaN"
    assert rfree.sigma_a_line(1.0, 0.9997) == "Sigma-A = 1.0000 for reference set and 0.9997 for working set, ratio = 1.0003"


def listing_of(tmp_path, tag, ins_text, hkl_text_):
    """name.lst and the standard output of the run of the command."""
    import io
    directory = tmp_path / tag
    directory.mkdir()
    (directory / "x.ins").write_text(ins_text)
    (directory / "x.hkl").write_text(hkl_text_)
    stream = io.StringIO()
    job.run(str(directory / "x"), stream=stream)
    return (directory / "x.lst").read_text(encoding="latin-1"), stream.getvalue()


def test_the_listing_has_the_sigma_a_line_after_the_principal_displacements(tmp_path, micro):
    ins, hkl = micro
    lst, out = listing_of(tmp_path, "free", with_nrf(ins, -3), hkl)
    for text in (lst, out):
        lines = text.splitlines()
        at = [i for i, line in enumerate(lines) if line.startswith(" Sigma-A = ")]
        assert len(at) == 1 and re.fullmatch(r" Sigma-A = [\d.]+ for reference set and [\d.]+ for working set, ratio = [\d.]+", lines[at[0]])
        assert "atoms may be split and" in lines[at[0] - 2 if text is lst else at[0] - 1]
    assert "Analysis of variance" in lst[lst.index(" Sigma-A = "):] and lst.index(" Sigma-A = ") > lst.index("R1(Free)")
    plain, plain_out = listing_of(tmp_path, "plain", ins, hkl)
    assert "Sigma-A" not in plain and "Sigma-A" not in plain_out


def test_the_sigma_a_line_is_missing_where_no_free_reflection_has_i_above_two_sigma(tmp_path, micro):
    """SHELXL writes none then (single free reflections of Fo^2 below 2 sigma gave no line, those above it gave one).  `-N` with N the
    number of the merged reflections leaves out the last of them in the order of the .fcf, which is of the largest l: with every
    reflection of that l far below 2 sigma the free one is weak, and far above it the free one is strong."""
    ins, hkl = micro
    lst, out = listing_of(tmp_path, "none", with_nrf(ins, -1), hkl)
    assert "Sigma-A" not in lst and "Sigma-A" not in out and "R1(Free)" in lst          # no batch number: no free reflection
    n = int(re.search(r"(\d+)\s+Unique reflections", lst).group(1))
    lines = [line for line in hkl.splitlines() if len(line) >= 28 and line[:12].split() != ["0", "0", "0"]]
    l_max = max(abs(int(line[8:12])) for line in lines)
    for weak in (False, True):
        fo, sigma = (1.0, 50.0) if weak else (900.0, 5.0)
        changed = ["%s%8.2f%8.2f%s" % (line[:12], fo, sigma, line[28:]) if abs(int(line[8:12])) == l_max else line for line in lines]
        lst, out = listing_of(tmp_path, "weak%s" % weak, with_nrf(ins, -n), "\n".join(changed + ["   0   0   0    0.00    0.00"]) + "\n")
        assert re.search(r"R1\(Free\) = [\d.]+ for %d Fo > 4sig\(Fo\) and [\d.]+ for all 1 data" % (0 if weak else 1), lst), lst[-3000:]
        assert ("Sigma-A" in lst) == ("Sigma-A" in out) == (not weak)


# ---- runs ----------------------------------------------------------------------------------------------------------------------

def run(tmp_path, tag, ins_text, hkl_text_):
    directory = tmp_path / tag
    directory.mkdir()
    (directory / "x.ins").write_text(ins_text)
    (directory / "x.hkl").write_text(hkl_text_)
    result = job.refine_files(directory / "x.ins", strict=True)
    return result, directory


def fcf_rows(result):
    """The rows of the LIST 4 .fcf that takanawa writes for the run (job.run writes it; refine_files does not)."""
    text = job._fcf_text(result, "x")
    return [line.split() for line in text.splitlines()
            if re.match(r"\s*-?\d+\s+-?\d+\s+-?\d+\s+[-\d.]+\s+[-\d.]+\s+[\d.]+\s+\S$", line)]


@pytest.fixture(scope="module")
def micro():
    return probe.micro(dmin=1.6, relative=0.06, cycles=3)


def with_nrf(ins, nrf, keyword=None):
    return re.sub(r"(?m)^(L\.S\.|CGLS) (\d+)( .*)?$", lambda m: "%s %s %s" % (keyword or m.group(1), m.group(2), nrf), ins, count=1)


@pytest.mark.parametrize("m", [2, 7, 10])
def test_r_free_runs_on_the_rest_and_counts_the_free_reflections(tmp_path, micro, m):
    ins, hkl = micro
    ins = ins.replace("FVAR", "LIST 4\nFVAR", 1)
    base, _ = run(tmp_path, "base", ins, hkl)
    free, directory = run(tmp_path, "free", with_nrf(ins, -m), hkl)
    n = base.final.n_all
    n_free = n // m
    assert free.final.n_all == n - n_free and free.final.free.n_all == n_free
    assert free.refinement.free.n_free == n_free and free.refinement.free.all.size() == n
    # the su follow n_F of all the reflections (n - p) with the divisor of the work set: (su_free / su_base)^2 = (n_work - q) / (n - q)
    assert free.final.n_parameters == base.final.n_parameters
    q = free.refinement.reparametrisation.n_independents
    ratio = free.refinement.su_scale() / base.refinement.su_scale()
    assert ratio ** 2 == pytest.approx((n - n_free - q) / (n - q))
    # the .res has the line in front of R1 and keeps the L.S. line
    text = (directory / "x.res").read_text()
    assert "L.S. 3 -%d" % m in text.splitlines()
    lines = text.splitlines()
    at = next(i for i, line in enumerate(lines) if line.startswith("REM R1(Free)"))
    assert lines[at + 1].startswith("REM R1 = ")
    assert lines[at] == "REM " + rfree.r1_free_line(free.final.free)
    # the .fcf has every reflection, the free ones with x
    rows = fcf_rows(free)
    assert len(rows) == n and [r[-1] for r in rows].count("x") == n_free


def test_the_free_r1_agrees_with_the_rows_of_the_fcf(tmp_path, micro):
    """R1(Free) from the Fo^2 and Fc^2 that the .fcf lists for the reflections with the status x (the scale is that of the .fcf)."""
    ins, hkl = micro
    result, directory = run(tmp_path, "free", with_nrf(ins, -5).replace("FVAR", "LIST 4\nFVAR", 1), hkl)
    x = [r for r in fcf_rows(result) if r[-1] == "x"]
    fo = np.sqrt(np.maximum([float(r[4]) for r in x], 0))
    fc = np.sqrt(np.maximum([float(r[3]) for r in x], 0))
    free = result.final.free
    assert free.r1_all == pytest.approx(np.abs(fo - fc).sum() / fo.sum(), abs=2e-4)
    assert free.sum_fo_all == pytest.approx(fo.sum(), rel=1e-4)


def test_a_free_set_changes_nothing_in_the_input_that_has_none(tmp_path, micro):
    ins, hkl = micro
    a, da = run(tmp_path, "a", ins, hkl)
    b, db = run(tmp_path, "b", with_nrf(ins, 0), hkl)
    assert (a.final.wr2, a.final.goof, a.final.r1_all) == (b.final.wr2, b.final.goof, b.final.r1_all)
    assert a.final.free is None and b.final.free is None
    assert "Free" not in (da / "x.res").read_text()


def test_every_reflection_free_by_batch_numbers_is_left_out_of_the_refinement(tmp_path, micro):
    """The lines of even h have the batch number -1 and the others 1: in P-1 a class has the parity of h of all its measurements, so the
    classes of even h are free."""
    ins, hkl = micro
    flagged = []
    for line in hkl.splitlines():
        if len(line) >= 28 and line[:12].split() != ["0", "0", "0"]:
            line = "%s%4d" % (line[:28], -1 if int(line[:4]) % 2 == 0 else 1)
        flagged.append(line)
    result, _ = run(tmp_path, "batch", with_nrf(ins, -1), "\n".join(flagged) + "\n")
    free = result.refinement.free
    even = sum(1 for h in free.all.indices() if h[0] % 2 == 0)
    assert 0 < free.n_free == even
    assert result.final.n_all == free.all.size() - even and result.final.free.n_all == even


def test_batch_numbers_that_are_all_positive_leave_none_free_and_the_lines_are_written(tmp_path, micro):
    ins, hkl = micro
    result, directory = run(tmp_path, "batch0", with_nrf(ins, -1), hkl)
    assert result.final.free.n_all == 0 and result.final.n_all == result.refinement.free.all.size()
    text = (directory / "x.res").read_text()
    assert "REM R1(Free) = 0.0000 for 0 Fo > 4sig(Fo) and 0.0000 for all 0 data" in text


def test_the_free_reflections_enter_the_table_of_the_most_disagreeable_with_the_star(tmp_path, micro):
    ins, hkl = micro
    result, _ = run(tmp_path, "free", with_nrf(ins, -3), hkl)
    rows = result.refinement.most_disagreeable(50, with_free_flag=True)
    assert any(row[-1] for row in rows) and not all(row[-1] for row in rows)
    assert [row[3] for row in rows] == sorted((row[3] for row in rows), reverse=True)
    # the six values of a row are those of the call without the flag
    assert [row[:6] for row in rows] == result.refinement.most_disagreeable(50)


def truncated(hkl, n):
    lines = [line for line in hkl.splitlines() if len(line) >= 28 and line[:12].split() != ["0", "0", "0"]]
    return "\n".join(lines[:n] + ["   0   0   0    0.00    0.00"]) + "\n"


@pytest.mark.parametrize("n, nrf, left", [(108, -2, 54), (110, -2, 55), (112, -2, 56), (116, -2, 58), (600, -1, 0)])
def test_too_few_reflections_in_the_refinement_are_named_where_shelxl_prints_goof_99_999(tmp_path, micro, n, nrf, left):
    """The micro structure has 55 parameters.  With R_free the reflections that are left must outnumber them by 2 at least; SHELXL runs on
    with GooF 99.999 where they do not, and with none left it stops with REFINEMENT UNSTABLE - CANNOT INVERT L.S. MATRIX
    (-1 with every measurement of a negative batch number); the input without R_free is not looked at."""
    ins, hkl = micro
    if nrf == -1:
        hkl = "\n".join(line if len(line) < 28 or line[:12].split() == ["0", "0", "0"] else "%s%4d" % (line[:28], -1)
                         for line in hkl.splitlines()) + "\n"
    else:
        hkl = truncated(hkl, n)
    lst, out = listing_of(tmp_path, "few", with_nrf(ins, nrf), hkl)
    refused = re.search(r"takanawa does not support L\.S\./CGLS nrf < 0 \(R_free\) with (\d+) reflections in the refinement and 55 parameters: "
                        r"n - p = (-?\d+) is not more than 1", out)
    if left - 55 <= 1:
        assert refused and (int(refused.group(1)), int(refused.group(2))) == (left, left - 55) and "GooF = S" not in out, out[-1500:]
        assert ("REFINEMENT UNSTABLE" in refused.string) == (left == 0)
    else:
        assert not refused and "GooF = S" in out


def test_the_refusal_names_the_count_that_is_too_small():
    """70 reflections (n - p = 15) that are 50 with Friedel opposites counted once (n_F - p = -5): the text has n_F, not n."""
    def words(n, n_f, free=object()):
        return refine.Refinement.extra_parameters_refusal(SimpleNamespace(
            n_extra=0, free=free, fo_sq=SimpleNamespace(size=lambda: n), _n_f_of_su=lambda: n_f, n_parameters=55))
    assert "with 70 reflections in the refinement (n_F = 50, the reflections the su counts) and 55 parameters: n_F - p = -5 is" in words(70, 50)
    assert "with 54 reflections in the refinement and 55 parameters: n - p = -1 is" in words(54, 54)
    assert words(57, 57) is None and words(54, 54, free=None) is None


def test_without_r_free_the_few_reflections_are_not_refused_by_this_rule(tmp_path, micro):
    ins, hkl = micro
    _, out = listing_of(tmp_path, "few", ins, truncated(hkl, 56))
    assert "R_free" not in out and "GooF = S" in out


def test_cgls_takes_the_free_reflections_as_l_s_does(tmp_path, micro):
    ins, hkl = micro
    a, _ = run(tmp_path, "ls", with_nrf(ins, -4), hkl)
    b, _ = run(tmp_path, "cgls", with_nrf(ins, -4, keyword="CGLS"), hkl)
    assert b.final.free.n_all == a.final.free.n_all and b.final.n_all == a.final.n_all


# ---- the delayed ANIS of a positive nrf ------------------------------------------------------------------------------------------

def isotropic_with_anis(ins):
    """The atoms of the micro structure with one U (the mean of their U11, U22, U33) and an ANIS line before the first."""
    out = []
    for record in lexer.lex(ins):
        if record.kind == lexer.ATOM and len(record.words) >= 9:
            if "ANIS" not in out:
                out.append("ANIS")
            w = record.words
            out.append("%-4s %s %s %s %s %s %.5f" % (record.keyword, w[0], w[1], w[2], w[3], w[4],
                                                     (float(w[5]) + float(w[6]) + float(w[7])) / 3))
        else:
            out.extend(record.lines)
    return "\n".join(out) + "\n"


def test_anis_waits_for_nrf_cycles(tmp_path):
    ins, hkl = probe.micro(dmin=1.6, relative=0.06, cycles=4)
    text = isotropic_with_anis(ins)
    counts = {}
    for nrf in (0, 2, 9):
        result, directory = run(tmp_path, "n%d" % nrf, text.replace("L.S. 4", "L.S. 4 %d" % nrf), hkl)
        counts[nrf] = ([c.stats.n_parameters for c in result.cycles], result.final.n_parameters,
                       (directory / "x.res").read_text())
    aniso, iso = counts[0][1], counts[9][1]
    assert aniso > iso
    assert counts[0][0] == [aniso] * 4 and counts[9][0] == [iso] * 4 and counts[9][1] == iso
    # two cycles of isotropic atoms, then the anisotropic ones, and the final calculation is anisotropic
    assert counts[2][0] == [iso, iso, aniso, aniso] and counts[2][1] == aniso
    assert re.search(r"^REM %d parameters" % aniso, counts[2][2], re.M) and re.search(r"^REM %d parameters" % iso, counts[9][2], re.M)
    # the atoms of the .res: six U where ANIS has acted, one where it has not (nrf above the cycles)
    first = lambda text: next(line for line in text.splitlines() if line.startswith("C1 "))
    assert first(counts[2][2]).endswith("=") and not first(counts[9][2]).endswith("=")


def test_a_positive_nrf_without_anis_changes_nothing(tmp_path, micro):
    ins, hkl = micro
    a, _ = run(tmp_path, "a", ins, hkl)
    b, _ = run(tmp_path, "b", with_nrf(ins, 2), hkl)
    assert (a.final.wr2, a.final.goof, a.final.r1_all) == (b.final.wr2, b.final.goof, b.final.r1_all)


def test_anis_with_nrf_is_read_as_isotropic_until_the_refinement_makes_it_anisotropic():
    ins, _ = probe.micro(dmin=1.6, relative=0.06, cycles=4)
    text = isotropic_with_anis(ins)
    now = insfile.read(text)
    later = insfile.read(text.replace("L.S. 4", "L.S. 4 2"))
    assert all(not a.is_isotropic for a in now.atoms) and not any(a.anis_delayed for a in now.atoms)
    assert all(a.is_isotropic and a.anis_delayed for a in later.atoms)
    assert all(a.is_or_becomes_anisotropic for a in now.atoms) and all(a.is_or_becomes_anisotropic for a in later.atoms)


NEAR_SPECIAL = ("TITL near\nCELL .71073 10 10 10 90 90 90\nZERR 1 0 0 0 0 0 0\nLATT -1\nSYMM -X,Y,-Z\nSFAC C\nUNIT 4\n%s"
                "FVAR 1 .5 .5\nPART -1\nC1 1 %s 11 .03\nPART 0\nC2 1 .2 .2 .2 11 .03\nC3 1 .3 .2 .2 11 .03\n"
                "C4 1 .3 .3 .2 11 .03\nHKLF 4\nEND\n")


@pytest.mark.parametrize("instructions, site, refused", [
    ("L.S. 6\nANIS C1\n", ".021 .2 0", True),         # anisotropic from the start (the image 0.42 A away): stopped by name
    ("L.S. 6 2\nANIS C1\n", ".021 .2 0", True),       # anisotropic from the third cycle on: stopped as well, not silently
    ("L.S. 6 2\nANIS C1\n", ".009 .2 0", True),
    ("L.S. 6 2\nANIS C1\n", ".03 .2 0", False),       # the image farther than that is a general position
    ("L.S. 6 2\n", ".021 .2 0", False),                # no ANIS: isotropic throughout
])
def test_a_negative_part_atom_near_a_special_position_with_a_delayed_anis_is_stopped_as_without_the_delay(instructions, site, refused):
    from takanawa.shelx import build
    model = build.build(NEAR_SPECIAL % (instructions, site))
    assert any("anisotropic negative PART" in u and "C1" in u for u in model.unsupported) == refused, model.unsupported


@pytest.mark.parametrize("extra, nrf, refused", [("", 2, False), ("", 4, True), ("DELU C1 C2", 2, True), ("ISOR C1", 2, True),
                                                 ("EADP C1 C2", 2, True), ("", 5, False)])
def test_the_forms_of_a_delayed_anis_that_are_refused(extra, nrf, refused):
    ins, _ = probe.micro(dmin=1.6, relative=0.06, cycles=4)
    text = isotropic_with_anis(ins).replace("L.S. 4", "L.S. 4 %d" % nrf)
    if extra:
        text = text.replace("FVAR", extra + "\nFVAR", 1)
    errors = policy.check(insfile.read(text)).errors
    assert bool([e for e in errors if "nrf" in e]) == refused, errors
