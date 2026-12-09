"""Free variables that no parameter carries are counted as parameters, as SHELXL counts them
(decisions D64; docs/findings/unused-fvar.md).  Made-up structure: two carbon atoms in P1, no
restraints, L.S. 0 (no cycle), so only the count is under test.  C2's U differs from C1's: in P1
two like atoms with one U make U(C1) - U(C2) a null direction of the normal matrix, and its
Cholesky factorisation then fails or not by rounding (it failed on Windows only)."""

import pytest

import oh_synth
from takanawa import job

TEXT = """TITL unused free variables
CELL .71073 14 15 16 90 90 90
ZERR 2 .001 .001 .001 0 0 0
LATT {latt}
SFAC C
UNIT 8
L.S. 0
WGHT .03 .5
{extra}FVAR .8 {fvar}
{afix1}C1 1 0.1428 0.1333 0.1250 {sof1} 0.03
{post1}{afix2}C2 1 0.2464 0.1333 0.1250 {sof2} 0.04
{afix_end}HKLF 4
END
"""


@pytest.fixture
def hkl_file(tmp_path):
    path = tmp_path / "x.hkl"
    path.write_text(oh_synth.random_hkl(n=400))
    return path


def refined(tmp_path, hkl_file, fvar, sof1="11", sof2="11", afix1="", post1="", afix2="",
            afix_end="", ls="0", latt="1", extra=""):
    ins = tmp_path / "x.ins"
    text = TEXT.format(fvar=fvar, sof1=sof1, sof2=sof2, afix1=afix1, post1=post1,
                       afix2=afix2, afix_end=afix_end, latt=latt, extra=extra)
    ins.write_text(text.replace("L.S. 0", "L.S. " + ls))
    return job.refine_files(ins, hkl_path=hkl_file, strict=True)


@pytest.mark.parametrize("fvar, sofs, n_unused", [
    (".6", ("21", "21"), 0),              # FVAR 2 is the occupancy of C1 and C2
    (".6", ("11", "11"), 1),              # FVAR 2 named by no atom
    (".6 .5", ("21", "21"), 1),           # FVAR 3 named by no atom
    (".6 .5", ("11", "11"), 2),
    (".5 .5", ("11", "11"), 2),
    (".5 .3 .5", ("11", "21"), 2),        # FVAR 2 is the occupancy of C2; FVAR 3 and 4 are not
    ("0 -.5 10.5", ("11", "11"), 3),     # the value does not matter: 0, negative, 10 or more
])
def test_unused_free_variables_are_counted(tmp_path, hkl_file, fvar, sofs, n_unused):
    tk = refined(tmp_path, hkl_file, fvar, *sofs)
    r = tk.refinement
    assert r.n_unused_free_variables == n_unused
    assert r.n_parameters == r.reparametrisation.n_independents + 1 + n_unused


def test_no_free_variables_beyond_the_scale(tmp_path, hkl_file):
    tk = refined(tmp_path, hkl_file, "", "11", "11")
    assert tk.refinement.n_unused_free_variables == 0


DFIX = "DFIX 1.5 .02 C1 C2\n"
NON_CENTRIC = "MERG 2\nDISP C 0 0 0\n"     # Friedel opposites kept apart: n_F < n


@pytest.mark.parametrize("fvar, sofs, latt, extra", [
    (".6 .5", ("11", "11"), "1", ""),                        # u = 2
    (".6 .5", ("11", "11"), "1", DFIX),
    (".6 .5", ("11", "11"), "-1", NON_CENTRIC),
    (".6 .5", ("11", "11"), "-1", NON_CENTRIC + DFIX),
    (".6", ("21", "21"), "-1", NON_CENTRIC + DFIX),          # u = 0
])
def test_effective_su_denominator_is_n_F_minus_p(tmp_path, hkl_file, fvar, sofs, latt, extra):
    # the su as printed is (normal matrix)^-1 sum w D^2 / (n_F - p): smtbx's su times su_scale
    # (docs/findings/unused-fvar.md).  Checked on the covariance itself: its normalised and raw
    # forms give the denominator, which must be n_F - p, not n - n_independents.
    tk = refined(tmp_path, hkl_file, fvar, *sofs, latt=latt, extra=extra)
    r = tk.refinement
    r.build_covariance()
    n = r.fo_sq.size()
    n_f = n - r.fo_sq.n_bijvoet_pairs() if r.fo_sq.anomalous_flag() else n
    assert (n_f < n) == (latt == "-1")
    norm = r.ls.covariance_matrix().matrix_packed_u_diagonal()
    raw = r.ls.covariance_matrix(normalised_by_goof=False).matrix_packed_u_diagonal()
    # su^2 = norm * su_scale^2 = raw * Q / denominator
    denominator = raw[0] * r.ls.data_Q / (norm[0] * r.su_scale() ** 2)
    assert denominator == pytest.approx(n_f - r.n_parameters, rel=1e-9)


def test_mean_shift_divides_by_the_unused_free_variables(tmp_path, hkl_file):
    # FVAR 2 unused (u = 1) and FVAR 2, 3 unused (u = 2): the same parameters, so the same
    # shifts, and the su_scale is the only thing that changes.  The mean of the listing is the
    # sum over N + u parameters (SHELXL's denominator; and OSF, which is one more row of its table), so
    # mean * (N + u + 1) less the shift of OSF, times su_scale, is the same for both (docs/findings/unused-fvar.md)
    stats = {}
    for name, fvar in (("u1", ".6"), ("u2", ".6 .5")):
        sub = tmp_path / name
        sub.mkdir()
        r = refined(sub, hkl_file, fvar, "11", "11", ls="1").refinement
        cycle = r.cycles[0]
        osf = next(p.shift for p in cycle.parameters if p.label == "OSF")
        total = cycle.mean_shift_over_su * (r.reparametrisation.n_independents + r.n_unused_free_variables + 1)
        stats[name] = (total - abs(osf), r.reparametrisation.n_independents, r.n_unused_free_variables,
                       r.su_scale())
    total1, n, u1, su1 = stats["u1"]
    total2, n2, u2, su2 = stats["u2"]
    assert (u1, u2) == (1, 2) and n == n2
    assert total1 * su1 == pytest.approx(total2 * su2, rel=1e-9)


@pytest.mark.parametrize("name, fvar, afix1, post1, afix2, sofs", [
    # C1 in AFIX 1 with sof 21, C2 free with sof 21: FVAR 2 is refined on C2 and fixed on C1
    ("mixA", ".6", "AFIX 1\n", "AFIX 0\n", "", ("21", "21")),
    # C1 free, C2 in AFIX 1: the same form the other way round
    ("mixB", ".6", "", "", "AFIX 1\n", ("21", "21")),
    # the same with 1 - FVAR 2 (sof -21) on the fixed atom
    ("mixC", ".6", "", "", "AFIX 1\n", ("21", "-21")),
])
def test_occupancy_refined_and_fixed_on_one_free_variable_is_an_error(
        tmp_path, hkl_file, name, fvar, afix1, post1, afix2, sofs):
    with pytest.raises(ValueError, match=r"FVAR 2 is the occupancy of .*refined.*not verified"):
        refined(tmp_path, hkl_file, fvar, *sofs, afix1=afix1, post1=post1, afix2=afix2,
                afix_end="AFIX 0\n" if afix2 else "")


def test_free_variable_fixed_on_every_atom_it_names_is_accepted(tmp_path, hkl_file):
    # fixonly: no refined occupancy takes FVAR 2, so it is an unused free variable (as shelxl)
    tk = refined(tmp_path, hkl_file, ".6", "21", "11", afix1="AFIX 1\n", post1="AFIX 0\n")
    assert tk.refinement.n_unused_free_variables == 1


def test_dfix_target_whose_occupancy_is_not_refined_is_an_error(tmp_path, hkl_file):
    # FVAR 2 is the occupancy of C1 (fixed by AFIX 1) and the DFIX target: no refined occupancy
    # carries it, so shelxl refines it and takanawa would not (docs/findings/unused-fvar.md)
    with pytest.raises(ValueError, match=r"FVAR 2 is a DFIX, DANG or CHIV target and the occupancy "
                                         r"of C1, not refined; not verified"):
        refined(tmp_path, hkl_file, ".6", "21", "11", afix1="AFIX 1\n", post1="AFIX 0\n",
                extra="DFIX 22.5 .01 C1 C2\n")


def test_dfix_target_whose_occupancy_is_refined_is_accepted(tmp_path, hkl_file):
    # the same with C1 free: FVAR 2 is refined through C1, so it is carried, not unused
    tk = refined(tmp_path, hkl_file, ".6", "21", "11", extra="DFIX 22.5 .01 C1 C2\n")
    assert tk.refinement.n_unused_free_variables == 0
