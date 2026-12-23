"""TWST against shelxl (step T-2, issue takanawa_private#13, D-130, docs/findings/hklf5-abin-twst.md, `T-2`).

TWST chooses the twin component that `Reflection statistics` count (and the n_F of the su).  HKLF 4 inputs: the inversion twin
(`TWIN` alone and with its matrix), the general twins (A: 0 1 0 1 0 0 0 0 -1 with n = 2 and n = -4, B: 0 -1 0 1 -1 0 0 0 1 with
n = 3), with and without BASF, whose data are an incomplete share of the indices (the reflections that the other components make
are not in the data, so the counts differ); HKLF 5 inputs of two to four domains, with and without BASF, and with EXTI.  Compared:
the lines of the sections about the reflections (the heading and the numbers of the statistics included), the su of the parameters
and of the atoms, the stop of a component without reflections (the heading, the error, the time profile, the files that are
written), the TWST line and the order of the instructions of the .res.  The COD structures with HKLF 5 data (`-m slow`) at the end.
"""

import io
import re
import sys
from pathlib import Path

import pytest

import test_hklf5 as t
from takanawa import job
from takanawa.dev import cifref, listing_format_check as lfc, listing_reflections_check as lrc, shelxl

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts" / "dev"))
import probe_t2_twst as probe                                # noqa: E402

hs = t.hs
COD = t.COD
pytestmark = t.pytestmark

STOP = "No reflections with given TWST component number"


def stars(text):
    return [l.strip() for l in text.splitlines() if l.strip().startswith("**") and "Warning" not in l and "MERG code" not in l
            and "Cell contents" not in l]


def after_heading(lst):
    """The lines of name.lst from the heading of the statistics to the time profile, without the times."""
    lines = lst.splitlines()
    start = next(i for i, l in enumerate(lines) if "Reflection statistics for" in l)
    stop = next(i for i, l in enumerate(lines) if "Time profile" in l)
    return [l.rstrip() for l in lines[start:stop + 1]]


def su_differences(shelxl_lst, takanawa_lst, relative=0.01):
    """The su of the parameters and the atoms that differ by more than `relative` (and a unit of the printed digit)."""
    a, b = shelxl.read_listing(shelxl_lst), shelxl.read_listing(takanawa_lst)
    bad = []
    for key, (_, su) in a.parameters.items():
        other = b.parameters.get(key)
        if other is None or (su and abs(other[1] - su) > relative * su + 1.1e-5):
            bad.append(("parameter " + key, su, None if other is None else other[1]))
    for x, y in zip(a.atoms, b.atoms):
        for u, v in zip(x.su, y.su):
            if u is not None and v is not None and abs(u - v) > relative * abs(u) + 1.1e-5:
                bad.append(("atom " + x.name, u, v))
    if len(a.atoms) != len(b.atoms):
        bad.append(("atoms", len(a.atoms), len(b.atoms)))
    return bad


def su_by_key(listing):
    """The su of the parameters and of the atom components of a listing, by name."""
    su = {"parameter " + key: value for key, (_, value) in listing.parameters.items()}
    su.update({"atom %s %d" % (x.name, i): value for x in listing.atoms for i, value in enumerate(x.su) if value})
    return su


def su_ratio_differences(listings, relative=0.01):
    """The ratio of the su with TWST 0 to the su without TWST, shelxl's against takanawa's.  `listings[label][program]` with the label
    "none" or "0".  A ratio differs when it is more than `relative` (and the half unit of the fifth decimal of the four printed su
    that make it) away.  Returns the differences and the number of ratios compared."""
    su = {(program, label): su_by_key(listings[label][program]) for program in ("shelxl", "takanawa") for label in ("none", "0")}
    bad, compared = [], 0
    for key in su[("shelxl", "none")]:
        values = [su[(program, label)].get(key) for program in ("shelxl", "takanawa") for label in ("none", "0")]
        if not all(values):
            continue
        sh_none, sh_0, tk_none, tk_0 = values
        compared += 1
        r_sh, r_tk = sh_0 / sh_none, tk_0 / tk_none
        if abs(r_tk - r_sh) > r_sh * (relative + 0.5e-5 * sum(1 / v for v in values)):
            bad.append((key, r_sh, r_tk))
    return bad, compared


def instructions_of(res):
    return [l.split()[0] for l in res.splitlines() if l.split() and l.split()[0].upper() in ("TWIN", "TWST", "WGHT", "BASF", "FVAR", "EXTI", "HKLF")]


def agrees(tmp_path, ins, hkl_text, name="cmp", su=True, stops=None, su_relative=0.01):
    """shelxl and takanawa on the input: the reflection sections, the su, the stop and the TWST of the .res.  Returns
    the outputs.  `stops`: whether SHELXL stops for the component (None: either, as the input of the case says)."""
    out = lfc.run_both(ins, hkl_text, tmp_path, name, mem="2g", shelxl_may_stop=stops is not False)
    (sh_out, sh_lst), (tk_out, tk_lst) = out["shelxl"], out["takanawa"]
    stopped = STOP in sh_lst
    assert stops is None or stopped is stops
    assert stars(sh_out) == stars(tk_out) and stars(sh_lst) == stars(tk_lst)
    res = {who: (tmp_path / who / (name + ".res")).read_text(encoding="latin-1") for who in ("shelxl", "takanawa")}
    fcf = {who: (tmp_path / who / (name + ".fcf")) for who in ("shelxl", "takanawa")}
    if stopped:
        times = lambda lines: [l for l in lines if not re.match(r"\s+\d+\.\d\d:", l)]
        assert times(after_heading(sh_lst)) == times(after_heading(tk_lst))
        assert res["shelxl"] == res["takanawa"] == ""
        assert fcf["shelxl"].exists() == fcf["takanawa"].exists() is False
        return out
    diff = lrc.differences(sh_lst, tk_lst)
    assert lrc.block(sh_lst) and diff == [], "\n".join(diff)
    if su:
        assert su_differences(sh_lst, tk_lst, su_relative) == []
    twst = {who: [l for l in text.splitlines() if l.upper().startswith("TWST")] for who, text in res.items()}
    assert twst["shelxl"] == twst["takanawa"]
    assert instructions_of(res["shelxl"]) == instructions_of(res["takanawa"])
    return out


# ---- HKLF 4 with a TWIN ----------------------------------------------------------------------------------------------------------

# the inputs: (name, how it is made, BASF, the values of TWST).  The data are incomplete (`thin`), so the indices that the other
# components make are not in them; the number of cycles is 5 (the su are those of a converged model)
HKLF4_CASES = [
    ("inversion", lambda seed: probe.inversion(True, None, cycles=5, seed=seed), [None, 0, 1, 2, 3, -1, 1.5]),
    ("inversion without BASF", lambda seed: probe.inversion(False, None, cycles=5, seed=seed), [None, 0, 3]),
    ("inversion with its matrix", lambda seed: probe.inversion(True, "-1 0 0 0 -1 0 0 0 -1 2", cycles=5, seed=seed), [None, 0, 2, 3]),
    ("A, n = 2", lambda seed: probe.general("A2", True, cycles=5, seed=seed), [None, 0, 1, 2, 3, -2]),
    ("A, n = 2, without BASF", lambda seed: probe.general("A2", False, cycles=5, seed=seed), [None, 0, 2]),
    ("A, n = -4", lambda seed: probe.general("A-4", True, cycles=5, seed=seed), [None, 0, 1, 3, 5]),
    ("B, n = 3", lambda seed: probe.general("B3", True, cycles=5, seed=seed), [None, 0, 1, 2, 3, 4]),
    ("B, n = 3, without BASF", lambda seed: probe.general("B3", False, cycles=5, seed=seed), [None, 0, 4]),
]
# (the B law without BASF at L.S. 3, in the probe, has one su 2 % above shelxl's: the findings, T-2 4; at L.S. 5 as here, all the su
# agree within 1 %)


def hklf4_params(seed):
    return [pytest.param(name, make, twst, seed, id="%s-seed%d-TWST %s" % (name, seed, twst))
            for name, make, values in HKLF4_CASES for twst in values]


@pytest.mark.parametrize("name, make, twst, seed", hklf4_params(79))
def test_hklf4_twst_agrees_with_shelxl(tmp_path, name, make, twst, seed):
    ins, hkl = make(seed)
    hkl = probe.thin(hkl)
    agrees(tmp_path, probe.with_twst_line(ins, None if twst is None else "TWST %s" % twst), hkl)


@pytest.mark.parametrize("name, make, twst, seed",
                         [p for p in hklf4_params(11) if not p.values[0].endswith("without BASF") and p.values[2] in (None, 0, 2, 3, 4)])
def test_hklf4_twst_agrees_with_shelxl_for_another_structure(tmp_path, name, make, twst, seed):
    """The structure of another seed (a larger cell: the counts have other values), the rule of the first inputs unchanged."""
    ins, hkl = make(seed)
    hkl = probe.thin(hkl, keep=0.7, seed=3)
    agrees(tmp_path, probe.with_twst_line(ins, None if twst is None else "TWST %s" % twst), hkl)


# ---- the forms of the line --------------------------------------------------------------------------------------------------------

FORMS = ["TWST 0.4", "TWST -0.4", "TWST 0.5", "TWST 1.49", "TWST -1.5", "TWST 2.5", "TWST +2", "TWST 00002", "TWST 2.", "TWST .5",
         "TWST 9", "TWST 10", "TWST -10", "TWST 99", "TWST 100", "twst 0", "TWST 1.9999999"]


@pytest.mark.parametrize("line", FORMS)
def test_the_number_of_twst_is_rounded_and_without_its_sign_as_shelxl_does(tmp_path, line):
    ins, hkl = probe.inversion(True, None, cycles=1)
    agrees(tmp_path, probe.with_twst_line(ins, line), probe.thin(hkl), su=False)


@pytest.mark.parametrize("line, error", [("TWST", "WRONG NUMBER OF NUMERICAL PARAMETERS"), ("TWST 1 2", "WRONG NUMBER OF NUMERICAL PARAMETERS"),
                                        ("TWST 2(1)", "WRONG NUMBER OF NUMERICAL PARAMETERS"), ("TWST abc", "ATOM NAMES NOT ALLOWED")])
def test_a_twst_that_is_not_one_number_is_an_error_of_the_reading(tmp_path, line, error):
    ins, hkl = probe.inversion(True, None, cycles=1)
    out = lfc.run_both(probe.with_twst_line(ins, line), hkl, tmp_path, "cmp", mem="2g", shelxl_may_stop=True)
    assert stars(out["shelxl"][0]) == stars(out["takanawa"][0]) == ["** %s **" % error]
    assert stars(out["shelxl"][1]) == stars(out["takanawa"][1]) == ["** %s **" % error]


def test_twst_needs_the_unit_before_it_as_shelxl_has_it(tmp_path):
    ins, hkl = probe.inversion(True, None, cycles=1)
    out = lfc.run_both(ins.replace("UNIT", "TWST 0\nUNIT", 1), hkl, tmp_path, "cmp", mem="2g", shelxl_may_stop=True)
    assert stars(out["shelxl"][0]) == stars(out["takanawa"][0]) == ["** UNIT MISSING **"]


def test_the_last_twst_counts_and_one_after_hklf_is_not_read(tmp_path):
    ins, hkl = probe.inversion(True, None, cycles=1)
    hkl = probe.thin(hkl)
    for text in (ins.replace("FVAR", "TWST 0\nTWST 2\nFVAR", 1), ins.replace("FVAR", "TWST 2\nTWST 0\nFVAR", 1),
                 ins.replace("TWIN\n", "TWST 0\nTWIN\n"), ins.replace("HKLF 4", "HKLF 4\nTWST 0")):
        agrees(tmp_path / str(abs(hash(text))), text, hkl, su=False)


@pytest.mark.parametrize("twst", [0, 1, 3, -1])
def test_data_without_a_twin_ignore_twst_and_keep_the_flack_x_of_the_listing(tmp_path, twst):
    """No TWIN: TWST has no effect, also on the su of the Flack x that takanawa writes (shelxl's Flack su is another number with
    TWST for a twin: that is named, not written, for the twins)."""
    import probe_twin_synth
    ins, hkl = probe_twin_synth.case(79, 0.0, cycles=3)       # (the crystal is a single one: no warning of a possible twin)
    ins = ins.replace("TWIN\nBASF 0.2\n", "")
    hkl = probe.thin(hkl, keep=0.9)
    flack = lambda out: [l.strip() for l in out.splitlines() if re.match(r"\s*Flack x =.*by classical fit", l)]
    plain = lfc.run_both(ins, hkl, tmp_path / "plain", "cmp", mem="2g")
    with_twst = agrees(tmp_path / "twst", probe.with_twst_line(ins, "TWST %d" % twst), hkl)
    assert flack(with_twst["shelxl"][0]) == flack(plain["shelxl"][0]) != []
    assert flack(with_twst["takanawa"][0]) == flack(with_twst["shelxl"][0])


# ---- the stop of a component without reflections --------------------------------------------------------------------------------

def test_a_stop_leaves_an_old_fcf_as_it_was_and_empties_the_res(tmp_path):
    ins, hkl = probe.inversion(True, None, cycles=5)
    ins = probe.with_twst_line(ins, "TWST 3")
    for program in ("shelxl", "takanawa"):
        (tmp_path / program).mkdir()
        (tmp_path / program / "cmp.fcf").write_text("OLD FCF\n")
        (tmp_path / program / "cmp.res").write_text("OLD RES\n")
    lfc.run_both(ins, hkl, tmp_path, "cmp", mem="2g", shelxl_may_stop=True)        # (it removes the old files: put them back and run again)
    for program in ("shelxl", "takanawa"):
        (tmp_path / program / "cmp.fcf").write_text("OLD FCF\n")
        (tmp_path / program / "cmp.res").write_text("OLD RES\n")
    (tmp_path / "shelxl" / "cmp.ins").write_text(ins)
    (tmp_path / "takanawa" / "cmp.ins").write_text(ins)
    shelxl.run(tmp_path / "shelxl", "cmp", flags=("-t1",), mem="2g")
    job.run(str(tmp_path / "takanawa" / "cmp"), threads=1, stream=io.StringIO())
    for program in ("shelxl", "takanawa"):
        assert (tmp_path / program / "cmp.fcf").read_text() == "OLD FCF\n"
        assert (tmp_path / program / "cmp.res").read_text() == ""


# ---- HKLF 5 ------------------------------------------------------------------------------------------------------------------------

def h5_inputs(regions, basf, seed, ls, exti=None):
    s = t.synth(d_min=0.9, seed=seed)
    laws, fractions = [t.LAW2, t.LAW3, t.LAW4][:regions - 1], [0.3, 0.2, 0.1][:regions - 1]
    lines = hs.hklf5(s, laws, fractions, overlap=0.6, noise=1.0, seed=seed, extinction=exti)[0]
    extra = [] if exti is None else ["EXTI %g" % (exti * 0.6 if ls else exti)]
    return s, lines, hs.ins_for(s, ls=ls, basf=fractions if basf else None, lists=("LIST 4",), extra_lines=extra)


@pytest.mark.parametrize("ls", [0, 15])
@pytest.mark.parametrize("regions, basf, twst", [
    (2, True, None), (2, True, 0), (2, True, 1), (2, True, 2), (2, True, 3), (2, True, -2), (2, False, 2), (2, False, 3),
    (3, True, 0), (3, True, 1), (3, True, 4), (3, False, 5), (4, True, 0), (4, True, 5)])
def test_hklf5_twst_agrees_with_shelxl(tmp_path, regions, basf, twst, ls):
    if ls and (regions == 3 or twst in (3, -2, 5, 4) or (regions == 4)):
        pytest.skip("at L.S. 15 only the two-domain inputs with TWST none, 0, 1 or 2 are compared (the others at L.S. 0)")
    s, lines, ins = h5_inputs(regions, basf, 7, ls)
    if twst is not None:
        ins = probe.with_twst_line(ins, "TWST %d" % twst)
    out = t.assert_agrees(tmp_path, ins, lines) if not (twst is not None and twst > regions and basf) else None
    if out is None:
        agrees(tmp_path, ins, "\n".join(lines) + "\n", stops=True)


@pytest.mark.parametrize("twst", [None, 0, 2])
def test_hklf5_twst_with_exti_agrees_with_shelxl(tmp_path, twst):
    s, lines, ins = h5_inputs(2, True, 7, 15, exti=0.05)
    if twst is not None:
        ins = probe.with_twst_line(ins, "TWST %d" % twst)
    t.assert_agrees(tmp_path, ins, lines)


def test_hklf5_twst_of_another_structure_agrees_with_shelxl(tmp_path):
    """Another seed and the structure P2(1) with f'' (two regions: the components of the Friedel opposites are apart)."""
    s = t.synth(symbol="P 1 21 1", d_min=0.9, seed=11, anomalous=True)
    lines = hs.hklf5(s, [t.LAW2], [0.25], overlap=0.5, noise=1.0, seed=11)[0]
    for twst in (None, 0, 1, 2):
        ins = hs.ins_for(s, ls=0, basf=[0.25], lists=("LIST 4",))
        if twst is not None:
            ins = probe.with_twst_line(ins, "TWST %d" % twst)
        agrees(tmp_path / str(twst), ins, "\n".join(lines) + "\n", su=False)


@pytest.mark.parametrize("ls", [0, 15])
@pytest.mark.parametrize("twst", [0, 2, 3])
def test_hklf5_twst_of_three_domains_whose_observations_all_have_the_batch_1_agrees_with_shelxl(tmp_path, twst, ls):
    """The groups are composites (components of the batches -3 and -2, the observation of the batch 1): the lines of the component k
    are the components of the batch -k.  The su change with the number of reflections of the component (n_F)."""
    s = t.synth(d_min=0.9, seed=5)
    x = [0.3, 0.2]
    groups = [[(hs.apply_law(t.LAW3, h), -3), (hs.apply_law(t.LAW2, h), -2), (h, 1)] for i, h in enumerate(s.indices) if i % 3]
    lines = hs.raw_lines(s, groups, lambda b: (1 - sum(x)) if abs(b) == 1 else x[abs(b) - 2], noise=1.0, seed=5)
    ins = probe.with_twst_line(hs.ins_for(s, ls=ls, basf=[0.3, 0.2], lists=("LIST 4",)), "TWST %d" % twst)
    t.assert_agrees(tmp_path, ins, lines)


def test_hklf5_twst_of_a_component_without_lines_stops_as_shelxl_does(tmp_path):
    s = t.synth(d_min=0.9)
    groups = [[(hs.apply_law(t.LAW3, h), -3), (h, 1)] for h in s.indices[:100]]
    lines = hs.raw_lines(s, groups, lambda b: 0.7 if abs(b) == 1 else 0.2, noise=1.0)
    for twst, stops in ((2, True), (3, False), (4, True)):
        agrees(tmp_path / str(twst), probe.with_twst_line(hs.ins_for(s, basf=[0.3, 0.2], lists=("LIST 4",)), "TWST %d" % twst),
               "\n".join(lines) + "\n", su=False, stops=stops)


# ---- the COD structures (slow) -------------------------------------------------------------------------------------------------

# 2023298 (two domains) is one that the rules of the batch numbers were looked at with (T-1a); 2023215 and 2022754 (two domains) and
# 2023413 (four domains, components of the batches -2, -3, -4 and observations of the batch 1 only) were not used to find the
# rule of TWST; 2023092 (three domains, with observations of the batches 2 and 3) is the data that TWST 2 and 3 are refused for
COD_CASES = [("2023298", [None, 0, 1, 2, 3]), ("2023215", [None, 0, 2, 3]), ("2022754", [0, 2]), ("2023413", [None, 0, 1, 2, 3, 4, 5]),
             ("2023092", [None, 0, 1, 4])]


# the su of 2023092 are as far from shelxl's with and without TWST (the group form of D-132 (a): the su of BASF is 5 % below shelxl's
# and an atom's su 1 %): the comparison of the su is limited to 6 % for it; the change that TWST makes is 10 % and more
COD_SU = {"2023092": 0.06}


@pytest.mark.slow
@pytest.mark.parametrize("name, twst", [(n, v) for n, values in COD_CASES for v in values])
def test_cod_hklf5_twst_agrees_with_shelxl(tmp_path, name, twst):
    deposit = cifref.read_deposit(COD / (name + ".cif"))
    ins = shelxl.edited(deposit.res_text, drop={"ACTA"}, ls_cycles=2)  # (the su are compared too: at COD_SU's limit)
    if twst is not None:
        ins = re.sub(r"(?m)^(HKLF 5)", "TWST %d\n\\1" % twst, ins)
    agrees(tmp_path, ins, deposit.hkl_text, name=name, su_relative=COD_SU.get(name, 0.01))


@pytest.mark.slow
def test_cod_2023092_su_ratio_of_twst_0_to_none_agrees_with_shelxl(tmp_path):
    """The su of 2023092 are compared at COD_SU's 6 % (D-132 (a)).  The ratio of the su with TWST 0 to the su without TWST cancels the
    factor of D-132 (a) that both have: that ratio is compared at 1 %, and the printed digits are allowed for."""
    deposit = cifref.read_deposit(COD / "2023092.cif")
    base = shelxl.edited(deposit.res_text, drop={"ACTA"}, ls_cycles=2)
    listings = {}
    for label, ins in (("none", base), ("0", re.sub(r"(?m)^(HKLF 5)", "TWST 0\n\\1", base))):
        out = lfc.run_both(ins, deposit.hkl_text, tmp_path / label, "2023092", mem="2g")
        listings[label] = {who: shelxl.read_listing(lst) for who, (_, lst) in out.items()}
    bad, compared = su_ratio_differences(listings)
    assert compared > 0 and bad == [], (compared, bad)


@pytest.mark.slow
@pytest.mark.parametrize("name, twst", [("2023092", 2), ("2023092", 3)])
def test_cod_hklf5_twst_of_a_domain_with_observations_is_refused_for_three_domains(tmp_path, name, twst):
    from takanawa.shelx import policy
    deposit = cifref.read_deposit(COD / (name + ".cif"))
    ins = re.sub(r"(?m)^(HKLF 5)", "TWST %d\n\\1" % twst, shelxl.edited(deposit.res_text, drop={"ACTA"}, ls_cycles=0))
    (tmp_path / "x.ins").write_text(ins)
    (tmp_path / "x.hkl").write_text(deposit.hkl_text)
    with pytest.raises(policy.Refused, match="TWST %d for HKLF 5 data of 3 domains that have measurements of a batch other than 1" % twst):
        job.refine_files(tmp_path / "x.ins", tmp_path / "x.hkl", tmp_path / "x.res", strict=True)
