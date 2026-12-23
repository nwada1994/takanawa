"""ABIN with HKLF 5 data against shelxl (issue #9, the second of the 0.4.0 steps, docs/findings/hklf5-abin-twst.md, `ABIN and HKLF 5`).

shelxl adds A + iB of name.fab to the structure factor of every line of a group, at the index written on the line:
Fc^2 of a measurement is k^2 sum_j x_j |F(h_j) + A(h_j) + iB(h_j)|^2 (the components too: the .fab has a line for every class that a
line of the data is in).  These tests hold takanawa to what `test_abin.agree` holds it to for HKLF 4 (the statistics and the parameters
at L.S. 0 and 15, the sections and lines of name.lst and of the standard output, the table of the most disagreeable reflections, the
.fcf of LIST 4 and 6, the difference map and the Q peaks), for the groups of the synthetic inputs of test_hklf5.py: the data are those of
the whole structure, the model has some of the atoms and name.fab the others (scripts/dev/hklf5_synth.py).
"""

import numpy as np
import pytest
from cctbx import sgtbx

import test_abin as a
import test_hklf5 as t
from takanawa import job, reflections
from takanawa.dev import compare, listing_format_check as lfc, shelxl

hs = t.hs
pytestmark = t.pytestmark

K = a.K
KEEP = a.KEEP
LAW2, LAW3 = t.LAW2, t.LAW3
# the laws that keep a monoclinic b or an orthorhombic cell's metric (hklf5_synth makes the data of any integer law)
LAW_P4 = (0, 1, 0, 1, 0, 0, 0, 0, -1)
LAW_P21 = (-1, 0, 0, 0, -1, 0, 0, 0, 1)

FORMS = {
    "P2(1)/c": dict(symbol="P 1 21/c 1", cell=t.CELL, laws=[LAW2], fractions=[0.3], anomalous=False, seed=7),
    "P-1": dict(symbol="P -1", cell=(7.9, 6.4, 10.8, 88.0, 97.5, 91.0), laws=[LAW2], fractions=[0.3], anomalous=False, seed=5, data=2),
    "P2(1)2(1)2(1) with f''": dict(symbol="P 21 21 21", cell=(7.9, 6.4, 10.8, 90.0, 90.0, 90.0), laws=[LAW2], fractions=[0.3], anomalous=True, seed=6),
    "P2(1) with f''": dict(symbol="P 1 21 1", cell=t.CELL, laws=[LAW_P21], fractions=[0.3], anomalous=True, seed=7),
    "P4 with f''": dict(symbol="P 4", cell=(7.1, 7.1, 9.3, 90, 90, 90), laws=[LAW_P4], fractions=[0.3], anomalous=True, seed=7),
    # the omitted atoms have f'' (seed 11: S is one of them), so that B of A + iB is not 0 in a group with a centre
    "P2(1)/c with B": dict(symbol="P 1 21/c 1", cell=t.CELL, laws=[LAW2], fractions=[0.3], anomalous=True, seed=11),
    "P2(1)/c, three domains": dict(symbol="P 1 21/c 1", cell=t.CELL, laws=[LAW2, LAW3], fractions=[0.3, 0.2], anomalous=False, seed=7),
}
# The groups with a polar axis (P2(1): y, P4: z).  The origin along it is fixed by a row of each program that is not the same (spec D-127,
# I-9 (A)): shelxl's keeps the heavy atom's coordinate along the axis nearly where it was (its su 2e-5), takanawa's less.  Without ABIN the
# whole structure moves along the axis, the same for every atom (test_hklf5.POLAR_BOUNDS: 6e-5 at most); with ABIN the structure is no
# longer free to move (A + iB of name.fab is where it is), so the atoms differ by a different amount each, up to 0.3 su: the same structure as
# HKLF 4 data with ABIN does it by as much and with the other sign (`test_the_polar_axis_with_abin_differs_as_much_for_hklf4_data`; both
# programs converge: 40 and 100 cycles give the same).  What was seen (L.S. 15, HKLF 5 data; the HKLF 4 data of the control in brackets):
#   P2(1), along y: S4 y 1.3e-4 (2.4e-4), the other atoms' y 1.3e-4 (2.4e-4) = 0.0008 A (0.0015 A); su of S4 y 1.6e-4 (1.4e-4) (shelxl's
#   is 2e-5, takanawa's 1.8e-4); su of the other y up to 2.7e-5 (3.0e-5); x of the other atoms 3.1e-5 (3.7e-5), z 6e-6 (1.3e-5), the su of
#   x and z 5e-6 (4e-6);
#   P4, along z: S2 z 7.2e-5 (5.0e-5) = 0.0007 A (0.0005 A), the other atoms' z 6.0e-5 (4.3e-5); su of S2 z 1.9e-4 (9.7e-5) (shelxl 5e-5);
#   su of the other z up to 4.3e-5 (2.2e-5); x and y 7e-6 or less.
# The limits are 1.5 times those, to the nearest round number (the coordinates x and z of P2(1) 4e-5 and y 2e-4 are the values seen).  The
# sponge inputs of sponge-combinations.md (P2(1) with three S atoms in the model, seed 5) have 5e-6 along the axis with HKLF 4 data too (L.S.
# 6 and 15), and the P2(1) here with noise-free data 3e-7: the size of this difference goes with the noise of the data and the heavy atoms
# that hold the origin.
POLAR = {"P2(1) with f''": "y", "P4 with f''": "z"}
POLAR_BOUNDS = {"y": {r"^S\d y su$": 2.5e-4, r"^\w+ y su$": 4.5e-5, r"^\w+ y$": 2e-4, r"^\w+ [xz]$": 4e-5, r"^\w+ [xz] su$": 1e-5},
                "z": {r"^S\d z su$": 2.5e-4, r"^\w+ z su$": 6e-5, r"^\w+ z$": 1e-4}}
POLAR_FCF = {"fc2": 0.12}


def indices_of(lines):
    """The indices written on the lines of an HKLF 5 file (not the terminating line), in the order of the file."""
    return [(int(l[0:4]), int(l[4:8]), int(l[8:12])) for l in lines if l[:12].split() != ["0", "0", "0"]]


def structure_of(form, d_min=1.0):
    f = FORMS[form]
    return hs.structure(f["symbol"], seed=f["seed"], d_min=d_min, cell=f["cell"], anomalous=f["anomalous"])


def exti_scale(s, mixed, firsts, x):
    """The intensities m I of the mixed intensities I (before the correction) at the spacing of the index of each line `firsts`."""
    if x is None:
        return list(mixed)
    uc = s.xs.unit_cell()
    return [v * hs.exti_multiplier(x, v, uc.d(tuple(h))) for v, h in zip(mixed, firsts)]


def case(form, ls=0, noise=1.0, seed=1, lists=("LIST 6",), fmap=False, extra=("ABIN",), keep=KEEP, d_min=1.0, layout="3I4-2F10.4",
         exti=None, **kw):
    """(.ins, hkl lines, .fab text) for the form: the data are the whole structure's (the lines of `hs.hklf5` with the scale K^2: the
    intensity of every line is made of F of the atoms kept and F of the others at the index written on it), the model has the atoms `keep`,
    name.fab has A + iB of the others at every index that a line is written at, once.  `exti`: the extinction of the data (the mixed
    intensity I of a group is made m I, `hs.hklf5`), with the EXTI of the model at its value at L.S. 0 and at 0.6 of it at L.S. 15."""
    f = dict(FORMS[form], **kw)
    seed = f.pop("data", seed)          # (the seed of the noise of the data: a form may have one that avoids a border of a printed digit)
    s = hs.structure(f["symbol"], seed=f["seed"], d_min=d_min, cell=f["cell"], anomalous=f["anomalous"])
    options = dict(overlap=0.6, seed=seed, extinction=exti)
    lines, rows = hs.hklf5(s, f["laws"], f["fractions"], noise=noise, scale=_scale(s, f, options), **options)
    seen = sorted(set(indices_of(lines)))
    _, omitted = hs.partial_factors(s, list(keep), seen)
    extra = list(extra) + (["EXTI %g" % (exti * 0.6 if ls else exti)] if exti else []) + (["FMAP 2", "PLAN 20"] if fmap else []) \
        + ["BASF " + " ".join("%g" % x for x in f["fractions"])]
    ins = hs.subset_ins(s, list(keep), ls=ls, hklf="HKLF 5", extra_lines=extra, fvar="%g" % K, lists=lists)
    return ins, lines, hs.fab_text(seen, omitted, layout)


def _scale(s, f, options):
    """The `scale` of `hs.hklf5` that makes K^2 the scale of the data: it scales the lines so that the largest intensity is `scale`, so
    the data are K^2 m sum x_j |F|^2 when `scale` is K^2 times the largest m sum x_j |F|^2."""
    _, rows = hs.hklf5(s, f["laws"], f["fractions"], noise=0.0, scale=1.0, **dict(options, extinction=None))
    x = [1.0 - sum(f["fractions"])] + list(f["fractions"])
    # (the intensity of a measurement of a composite reflection is the sum over its domains, a single one has its domain's)
    keys = sorted({tuple(h) for r in rows for h in r["hs"]})
    values = dict(zip(keys, hs.intensities(s, keys)))
    mixed = [sum(x[k] * values[tuple(h)] for k, h in enumerate(r["hs"])) if r["kind"] == "composite" else x[r["batch"] - 1] * values[tuple(r["hs"][0])]
             for r in rows]
    return K * K * max(exti_scale(s, mixed, [r["hs"][0] for r in rows], options.get("extinction")))


def case_groups(s, groups, scale_of, ls=0, basf=(0.3,), extra=("ABIN",), keep=KEEP, lists=("LIST 6",), fmap=False, seed=1, noise=1.0, exti=None,
                fab_edit=None):
    """(.ins, hkl lines, .fab text) for explicit groups of (index, batch) (`hs.raw_lines`): the same as `case`.  The extinction of a group
    is made from the spacing of its last line that is not systematically absent (the label, test_hklf5_exti.py)."""
    keys = sorted({tuple(h) for g in groups for h, _ in g})
    fsq = dict(zip(keys, hs.intensities(s, keys)))
    uc = s.xs.unit_cell()

    def intensity(g, table):
        mixed = sum(scale_of(b) * table[tuple(h)] for h, b in g)
        if exti is None:
            return mixed
        label = next(h for h, _ in reversed(g) if not hs.is_absent(s, h))
        return mixed * hs.exti_multiplier(exti, mixed, uc.d(tuple(label)))
    top = max(intensity(g, fsq) for g in groups)
    # (the scale of the model is K; a structure with very many atoms has intensities that the 8.2 columns of the file cannot hold, so
    # that its scale is smaller)
    k = float("%g" % min(K, (90000.0 / top) ** 0.5))
    lines = hs.raw_lines(s, groups, scale_of, noise=noise, seed=seed, scale=k * k * top, transform=intensity)
    seen = sorted(set(indices_of(lines)))
    _, omitted = hs.partial_factors(s, list(keep), seen)
    extra = list(extra) + (["EXTI %g" % (exti * 0.6 if ls else exti)] if exti else []) + (["FMAP 2", "PLAN 20"] if fmap else []) \
        + (["BASF " + " ".join("%g" % x for x in basf)] if basf else [])
    ins = hs.subset_ins(s, list(keep), ls=ls, hklf="HKLF 5", extra_lines=extra, fvar="%g" % k, lists=lists)
    fab = hs.fab_text(seen, omitted, "3I4-2F10.4") if fab_edit is None else fab_edit(seen, omitted)
    return ins, lines, fab


def agree(tmp_path, form, ls, ins_lines_fab=None, **kw):
    """`test_abin.agree` for the form: the lines of the absolute structure that shelxl writes and takanawa does not (a group with no centre:
    D-107, D-145) and the origin along a polar axis are the known differences; a map as flat as 0.12 e/A^3 is noise."""
    ins, lines, fab = ins_lines_fab or case(form, ls=ls, fmap=True, **kw)
    polar = POLAR.get(form) if ls else None
    options = dict(known=POLAR_BOUNDS[polar] if polar else (), weak_peak=True, flat=0.12, table=not polar, known_fcf=POLAR_FCF if polar else None)
    if FORMS[form]["anomalous"]:
        options["known_check"] = dict.fromkeys(t.listing_check.ABSOLUTE)
    a.agree(tmp_path, ins, lines, fab, **options)


# ---- the groups of the domains, L.S. 0 and 15 ------------------------------------------------------------------------------------

@pytest.mark.parametrize("ls", [0, 15])
def test_two_domains_with_abin_agree_with_shelxl(tmp_path, ls):
    """P2(1)/c, two domains, the model lacks two atoms that name.fab has (the lines of the components have their own indices in it):
    the statistics, BASF and the atoms with their su, the sections and lines of name.lst, the table of the most disagreeable
    reflections, the .fcf of LIST 6, the difference map and the Q peaks."""
    agree(tmp_path, "P2(1)/c", ls)


@pytest.mark.slow
@pytest.mark.parametrize("ls", [0, 15])
@pytest.mark.parametrize("form", [f for f in FORMS if f != "P2(1)/c"])
def test_the_other_groups_and_three_domains_with_abin_agree_with_shelxl(tmp_path, form, ls):
    """P-1, P2(1)2(1)2(1), P2(1) and P4 (the last two polar, with f'': POLAR_BOUNDS) and three domains of P2(1)/c."""
    agree(tmp_path, form, ls)


@pytest.mark.slow
@pytest.mark.parametrize("ls", [0, 15])
@pytest.mark.parametrize("lst", [4, None], ids=["LIST 4", "no LIST"])
def test_the_fcf_of_list_4_and_without_a_list_agrees_with_shelxl(tmp_path, ls, lst):
    # (the map tool reads shelxl's .fcf as LIST 6, which is what an input with no LIST has)
    ins, lines, fab = case("P2(1)/c", ls=ls, lists=("LIST 4",) if lst else (), fmap=not lst)
    agree(tmp_path, "P2(1)/c", ls, (ins, lines, fab))


# ---- EXTI, TWST, the filters and the groups with an absent line -----------------------------------------------------------------------

EXTI = 0.05                     # the extinction of the data (test_hklf5_exti.py); the model starts from 0.6 of it at L.S. 15


@pytest.mark.slow
@pytest.mark.parametrize("ls", [0, 15])
@pytest.mark.parametrize("form", ["P2(1)/c", "P2(1)2(1)2(1) with f''", "P2(1)/c, three domains"])
def test_exti_with_abin_agrees_with_shelxl(tmp_path, form, ls):
    """EXTI with A + iB: the extinction multiplier is made from the mixed intensity of the group (A + iB of every line in it), the
    EXTI value and su, the .fcf (Fc^2 before the correction, Fo^2 and sigma divided by K m), LIST 6 and the map are shelxl's."""
    ins, lines, fab = case(form, ls=ls, fmap=True, exti=EXTI)
    agree(tmp_path, form, ls, (ins, lines, fab))
    res = {who: (tmp_path / "compare" / who / "cmp.res").read_text(encoding="latin-1") for who in ("shelxl", "takanawa")}
    heads = {who: [l.split()[0] for l in text.splitlines() if l.split() and l.split()[0] in ("WGHT", "EXTI", "BASF", "FVAR")] for who, text in res.items()}
    assert heads["shelxl"] == heads["takanawa"] and heads["shelxl"][:2] == ["WGHT", "EXTI"]


@pytest.mark.slow
@pytest.mark.parametrize("ls", [0, 15])
@pytest.mark.parametrize("form,twst", [("P2(1)/c", 0), ("P2(1)/c", 1), ("P2(1)/c", 2), ("P2(1)/c, three domains", 0), ("P2(1)/c, three domains", 1)])
def test_twst_with_abin_agrees_with_shelxl(tmp_path, form, twst, ls):
    """TWST n chooses the twin component that `Reflection statistics` and the su count; the lines of the sections of the reflections,
    the su and the other numbers are shelxl's with A + iB."""
    agree(tmp_path, form, ls, case(form, ls=ls, extra=("ABIN", "TWST %d" % twst)))


def groups_of(s, kind, n=150):
    """Explicit groups of (index, batch): `kind` "absent" the groups of `hs.absent_observation_groups` (an absent observation with a
    present component of batch -1 or -2) and ordinary ones of LAW2 beside them; the scale of a batch is 0.7 for |batch| 1 and 0.3 for 2."""
    law = t.LAW2
    scale_of = lambda b: 0.7 if abs(b) == 1 else 0.3
    if kind == "absent":
        return hs.absent_observation_groups(s, law, n_absent=40, n_normal=n), scale_of
    return [[(hs.apply_law(law, h), -2), (h, 1)] for h in s.indices[:n]], scale_of


@pytest.mark.slow
@pytest.mark.parametrize("ls", [0, 15])
def test_groups_with_an_absent_observation_with_abin_agree_with_shelxl(tmp_path, ls):
    """A group whose observation is systematically absent has its measurement at the last component that is not (its label): A + iB of
    the label's index is what the .fcf of LIST 6 and the map take, and the absent line itself takes none."""
    s = structure_of("P2(1)/c", d_min=0.9)
    groups, scale_of = groups_of(s, "absent")
    agree(tmp_path, "P2(1)/c", ls, case_groups(s, groups, scale_of, ls=ls, fmap=True, basf=(0.3,)))


@pytest.mark.slow
@pytest.mark.parametrize("ls", [0, 15])
def test_groups_with_an_absent_observation_and_exti_with_abin_agree_with_shelxl(tmp_path, ls):
    s = structure_of("P2(1)/c", d_min=0.9)
    groups, scale_of = groups_of(s, "absent")
    agree(tmp_path, "P2(1)/c", ls, case_groups(s, groups, scale_of, ls=ls, fmap=True, exti=EXTI))


@pytest.mark.slow
@pytest.mark.parametrize("name", ["shel", "omit an observation", "omit a component", "omit 2-theta", "omit s", "hklf s"])
def test_the_filters_with_abin_agree_with_shelxl_at_l_s_0(tmp_path, name):
    """SHEL, OMIT h k l (by the index of a line as written), OMIT's limit of 2-theta and OMIT s drop lines and groups: the components of a
    dropped group stay for the next one, and A + iB is added to the lines that are kept only."""
    s = structure_of("P2(1)/c", d_min=0.9)
    groups, scale_of = groups_of(s, "plain", n=300)
    uc = s.xs.unit_cell()
    if name == "shel":
        # (the groups that the limit splits, an observation inside and a component outside or the other way, leave their component
        # for the next group or leave it out: a misfit of the data that shelxl and takanawa carry alike, but which moves the scale of the
        # table of the most disagreeable reflections by 0.1 % in the two programs without ABIN too; the groups here are whole)
        groups = [g for g in groups if len({uc.d(tuple(h)) >= 1.2 for h, _ in g}) == 1]
    extra = {"shel": ["SHEL 20 1.2"], "omit an observation": ["OMIT %d %d %d" % groups[5][-1][0]], "omit a component": ["OMIT %d %d %d" % groups[7][0][0]],
             "omit 2-theta": ["OMIT 0 55"], "omit s": ["OMIT -3"], "hklf s": []}[name]
    ins, lines, fab = case_groups(s, groups, scale_of, ls=0, fmap=True, extra=["ABIN", *extra])
    if name == "hklf s":
        # (the intensities are multiplied by s = 2: the model's scale is K sqrt(2))
        ins = ins.replace("HKLF 5", "HKLF 5 2").replace("FVAR %g" % K, "FVAR %.6f" % (K * 2 ** 0.5))
    agree(tmp_path, "P2(1)/c", 0, (ins, lines, fab))


# ---- the classes that name.fab has no line for ---------------------------------------------------------------------------------------

def klass(s, h):
    """The class of an index in the group (Friedel opposites together for a group with a centre)."""
    sg = s.xs.space_group()
    return reflections.representative(tuple(h), sg, friedel=sg.is_centric() or not s.anomalous)


def special_groups(s, n=200):
    """(ordinary groups, indices that none of them uses, by class, nor does the image of one by LAW2): the groups [(component, -2),
    (observation, 1)] of LAW2 for the first `n` indices and the later indices that are left."""
    groups = [[(hs.apply_law(t.LAW2, h), -2), (h, 1)] for h in s.indices[:n]]
    used = {klass(s, h) for g in groups for h, _ in g}
    spare = [h for h in s.indices[n:] if klass(s, h) not in used and klass(s, hs.apply_law(t.LAW2, h)) not in used]
    return groups, spare


def equivalents_of(s, h):
    """The indices of the class of h (the operations of the group, and the Friedel opposite of each), in order."""
    from cctbx import miller
    members = {tuple(int(v) for v in e.h()) for e in miller.sym_equiv_indices(s.xs.space_group(), tuple(h)).indices()}
    return sorted(members | {tuple(-v for v in m) for m in members})


def without_classes(*dropped):
    """`fab_edit` of `case_groups`: name.fab without the lines of the classes of the indices `dropped`."""
    def edit(indices, factors):
        s = structure_of("P2(1)/c")
        gone = {klass(s, h) for h in dropped}
        rows = [(h, f) for h, f in zip(indices, factors) if klass(s, h) not in gone]
        return hs.fab_text([h for h, _ in rows], [f for _, f in rows], "3I4-2F10.4")
    return edit


def stop_case(s, groups, dropped, basf=(0.3,), extra=("ABIN",), scale_of=None, ls=0):
    scale_of = scale_of or (lambda b: {1: 0.7, 2: 0.2, 3: 0.1}[abs(b)] if len(basf) == 2 else {1: 0.7, 2: 0.3}[abs(b)])
    return case_groups(s, groups, scale_of, ls=ls, basf=basf, extra=extra, lists=("LIST 4",), noise=0.0, fab_edit=without_classes(*dropped))


def assert_the_same_stop(tmp_path, ins, lines, fab, ls=0, expect=None):
    """Both programs stop with the same lines (the classes named, the count), the same format of name.lst and standard output, the
    same name.res (the input as a .res) and an empty name.fcf.  `expect`: the count of ` ** TERMINATED BECAUSE n ...` (0: no stop)."""
    out = a.run_both(tmp_path, ins, lines, fab, shelxl_may_stop=bool(expect))
    assert a.stars_and_lines(out["shelxl"][0]) == a.stars_and_lines(out["takanawa"][0])
    assert a.stars_and_lines(out["shelxl"][1]) == a.stars_and_lines(out["takanawa"][1])
    stopped = [l for l in a.stars_and_lines(out["shelxl"][0]) if "TERMINATED" in l]
    if expect is None or expect == 0:
        assert not stopped
        return out
    assert stopped and ("TERMINATED BECAUSE %d PARTIAL" % expect) in stopped[0], stopped
    report = lfc.check(out["shelxl"][0], out["shelxl"][1], out["takanawa"][0], out["takanawa"][1], "cmp")
    assert not [p for p in report.pairs if not p.ok], lfc.format_report(report)
    res_s, res_t = ((tmp_path / who / "cmp.res").read_text(encoding="latin-1").splitlines() for who in ("shelxl", "takanawa"))
    assert [l for l in res_s if not l.strip().startswith(("cmp.res", "created by"))] == [l for l in res_t if not l.strip().startswith(("cmp.res", "created by"))]
    for who in ("shelxl", "takanawa"):
        assert not (tmp_path / who / "cmp.fcf").exists() or (tmp_path / who / "cmp.fcf").read_text() == ""
    return out


def test_a_class_that_only_a_component_has_is_named_with_its_twin_component_as_shelxl_does(tmp_path):
    """The .fab lacks the class of an index that is only written as a component: the group's other lines are all there, but shelxl asks
    for the line of each line of a group that is kept, and names it at the index written on the line, with ` (twin component 2)`."""
    s = structure_of("P2(1)/c")
    groups, spare = special_groups(s)
    other = list(s.indices[:200])
    groups = groups + [[(spare[0], -2), (other[0], 1)]]
    ins, lines, fab = stop_case(s, groups, [spare[0]])
    out = assert_the_same_stop(tmp_path, ins, lines, fab, expect=1)
    assert "(twin component  2)" in out["shelxl"][0]


@pytest.mark.slow
def test_the_res_of_a_stop_with_hklf5_data_has_exti_and_basf_after_wght_as_shelxl_does(tmp_path):
    """A stop with EXTI and BASF: name.res has EXTI and BASF with their starting values after WGHT (shelxl's order: EXTI, then BASF), not where
    the .ins has them."""
    s = structure_of("P2(1)/c")
    groups, spare = special_groups(s)
    other = list(s.indices[:200])
    groups = groups + [[(spare[0], -2), (other[0], 1)]]
    ins, lines, fab = case_groups(s, groups, lambda b: {1: 0.7, 2: 0.3}[abs(b)], ls=0, basf=(0.3,), extra=("ABIN", "EXTI 0.05"), lists=("LIST 4",), noise=0.0,
                                  fab_edit=without_classes(spare[0]))
    assert_the_same_stop(tmp_path, ins, lines, fab, expect=1)
    res = (tmp_path / "shelxl" / "cmp.res").read_text(encoding="latin-1")
    heads = [l.split()[0] for l in res.splitlines() if l.split() and l.split()[0] in ("WGHT", "EXTI", "BASF", "FVAR")]
    assert heads == ["WGHT", "EXTI", "BASF", "FVAR"], heads


@pytest.mark.slow
@pytest.mark.parametrize("what", ["one line", "two lines of one class, alike", "two lines of one class, written as equivalents", "as component 2 and component 3",
                                  "as a component and an observation", "two observations", "a later class first", "30 lines", "an observation of batch 2"])
def test_the_lines_that_name_fab_has_no_class_for_are_named_as_shelxl_does(tmp_path, what):
    """One entry for each line (not each class), at the index as written, in the order of the file, 20 named and all counted, the
    number of the domain (the batch) of the line behind the index when it is 2 or more."""
    s = structure_of("P2(1)/c")
    groups, spare = special_groups(s)
    other = list(s.indices[:200])
    t1, t2 = spare[0], spare[1]
    e1 = equivalents_of(s, t1)
    extra = {"one line": [[(t1, -2), (other[0], 1)]],
             "two lines of one class, alike": [[(t1, -2), (other[1], 1)], [(t1, -2), (other[2], 1)]],
             "two lines of one class, written as equivalents": [[(e1[0], -2), (other[1], 1)], [(e1[-1], -2), (other[2], 1)]],
             "as component 2 and component 3": [[(t1, -2), (other[1], 1)], [(t1, -3), (other[2], 1)]],
             "as a component and an observation": [[(t1, -2), (other[1], 1)], [(e1[-1], 1)]],
             "two observations": [[(e1[0], 1)], [(e1[-1], 1)]],
             "a later class first": [[(t2, -2), (other[1], 1)], [(t1, -2), (other[2], 1)]],
             "30 lines": [[(h, -2), (other[i], 1)] for i, h in enumerate(spare[:30])],
             "an observation of batch 2": [[(t1, 2)]]}[what]
    dropped = spare[:30] if what == "30 lines" else [t1, t2]
    basf = (0.2, 0.1) if what == "as component 2 and component 3" else (0.3,)
    ins, lines, fab = stop_case(s, groups + extra, dropped, basf=basf)
    count = {"two lines of one class, alike": 2, "two lines of one class, written as equivalents": 2, "as component 2 and component 3": 2,
             "as a component and an observation": 2, "two observations": 2, "a later class first": 1, "30 lines": 30}.get(what, 1)
    if what == "a later class first":
        count = 2          # (t2 has a line in the data too: [(t2, -2), ...])
    assert_the_same_stop(tmp_path, ins, lines, fab, expect=count)


@pytest.mark.slow
@pytest.mark.parametrize("what", ["SHEL drops the group, its component's class is missing", "SHEL drops the group, its observation's class is missing",
                                  "SHEL leaves a component out", "OMIT h k l drops the group, its observation's class is missing",
                                  "OMIT h k l drops the group, its component's class is missing",
                                  "absent lines have no class", "absent lines' neighbours have none"])
def test_the_lines_of_the_groups_that_are_dropped_or_absent_are_not_asked_for_as_in_shelxl(tmp_path, what):
    """What `prepare` of hklf5.py keeps: the lines of a group that SHEL, OMIT h k l or a systematic absence drops are not asked for,
    but its components that were not left out stay for the next group and are; a systematically absent line asks for no class."""
    s = structure_of("P2(1)/c")
    uc = s.xs.unit_cell()
    groups, spare = special_groups(s)
    other = list(s.indices[:200])
    inside = [h for h in other if uc.d(tuple(h)) > 1.5][:4]
    far = [h for h in spare if uc.d(tuple(h)) < 1.3]
    near = [h for h in spare if uc.d(tuple(h)) > 1.3]
    absent = [(h, 0, l) for l in (1, 3, 5) for h in (2, 3)]
    extra, dropped, expect = [], [], 0
    if what.startswith("SHEL drops the group, its component"):
        groups += [[(near[0], -2), (far[0], 1)], [(inside[0], -2), (inside[1], 1)]]
        extra, dropped, expect = ["SHEL 20 1.3"], [near[0]], 1
    elif what.startswith("SHEL drops the group, its observation"):
        groups += [[(near[0], -2), (far[0], 1)], [(inside[0], -2), (inside[1], 1)]]
        extra, dropped = ["SHEL 20 1.3"], [far[0]]
    elif what == "SHEL leaves a component out":
        groups += [[(far[0], -2), (near[0], 1)], [(inside[0], -2), (inside[1], 1)]]
        extra, dropped = ["SHEL 20 1.3"], [far[0]]
    elif what.startswith("OMIT h k l drops the group, its observation"):
        groups += [[(spare[2], -2), (spare[3], 1)], [(other[3], -2), (other[4], 1)]]
        extra, dropped = ["OMIT %d %d %d" % spare[3]], [spare[3]]
    elif what.startswith("OMIT h k l drops the group, its component"):
        groups += [[(spare[2], -2), (spare[3], 1)], [(other[3], -2), (other[4], 1)]]
        extra, dropped, expect = ["OMIT %d %d %d" % spare[3]], [spare[2]], 1
    elif what == "absent lines have no class":
        groups += [[(spare[4], -2), (absent[0], 1)], [(absent[1], -2), (spare[5], 1)]]
        dropped = [absent[0], absent[1]]
    else:
        groups += [[(spare[4], -2), (absent[0], 1)], [(absent[1], -2), (spare[5], 1)]]
        dropped, expect = [spare[4], spare[5]], 2
    ins, lines, fab = stop_case(s, groups, dropped, extra=("ABIN", *extra))
    assert_the_same_stop(tmp_path, ins, lines, fab, expect=expect)


# ---- name.fab: a class twice, a line at an absent index; TWIN; the polar axis --------------------------------------------------------

@pytest.mark.slow
@pytest.mark.parametrize("order", ["the wrong line first", "the wrong line last"])
def test_the_last_line_of_a_class_counts_for_the_index_of_a_component_as_shelxl_does(tmp_path, order):
    """A class that name.fab has twice (a wrong value 300 and the right one) and that only components are in: the last line of the
    class counts for them, as it does for the observations of HKLF 4 data (test_abin.py)."""
    s = structure_of("P2(1)/c")
    groups, spare = special_groups(s)
    scale_of = lambda b: 0.7 if abs(b) == 1 else 0.3
    groups = groups + [[(spare[0], -2), (s.indices[0], 1)], [(spare[0], -2), (s.indices[1], 1)]]

    def edit(indices, factors):
        rows = [(h, f) for h, f in zip(indices, factors) if h != spare[0]]
        right = [(h, f) for h, f in zip(indices, factors) if h == spare[0]][0]
        wrong = (spare[0], 300.0 + 0.0j)
        rows += [wrong, right] if order == "the wrong line first" else [right, wrong]
        return hs.fab_text([h for h, _ in rows], [f for _, f in rows], "3I4-2F10.4")
    ins, lines, fab = case_groups(s, groups, scale_of, ls=0, fab_edit=edit, lists=("LIST 4",), noise=0.0)
    a.agree(tmp_path, ins, lines, fab, check=False)
    # (the control: the wrong line last makes the model fit the data worse, in both programs; the right line last does not)
    result = compare.compare(ins, "\n".join(lines) + "\n", tmp_path / "again", name="cmp", mem="2g", fab_text=fab)
    r1 = next(r for r in result.rows if r.item == "R1(Fo>4sig)")
    assert (r1.shelxl > 0.01) == (r1.takanawa > 0.01) == (order == "the wrong line last"), r1


@pytest.mark.slow
@pytest.mark.parametrize("value", [300.0 + 0.0j, 300.0 + 40.0j])
def test_a_line_of_name_fab_for_a_systematically_absent_index_is_not_added_as_in_shelxl(tmp_path, value):
    """The class of an absent line of a group (F = 0) that name.fab has a line for, with a value that is not 0: neither program adds it."""
    s = structure_of("P2(1)/c")
    groups, spare = special_groups(s)
    scale_of = lambda b: 0.7 if abs(b) == 1 else 0.3
    absent = [(h, 0, l) for l in (1, 3, 5) for h in (2, 3)]
    groups = groups + [[(spare[4], -2), (absent[0], 1)], [(absent[1], -2), (spare[5], 1)]]

    def edit(indices, factors):
        values = [value if h in absent else f for h, f in zip(indices, factors)]
        return hs.fab_text(indices, values, "3I4-2F10.4")
    ins, lines, fab = case_groups(s, groups, scale_of, ls=0, fab_edit=edit, lists=("LIST 4",))
    a.agree(tmp_path, ins, lines, fab, check=False)
    # (and the value is not added: the fit is that of the noisy data, R1 of 3 % and not of 300)
    result = compare.compare(ins, "\n".join(lines) + "\n", tmp_path / "again", name="cmp", mem="2g", fab_text=fab)
    r1 = next(r for r in result.rows if r.item == "R1(Fo>4sig)")
    assert r1.shelxl < 0.05 and r1.takanawa < 0.05, r1


def test_a_twin_with_hklf5_and_abin_is_illegal_as_without_abin(tmp_path):
    for k, twin in enumerate(["TWIN", "TWIN -1 0 0 0 -1 0 0 0 -1", "TWIN 1 0 0 0 -1 0 0 0 -1 2"]):
        ins, lines, fab = case("P2(1)/c", extra=("ABIN", twin), lists=("LIST 4",))
        out = a.run_both(tmp_path / str(k), ins, lines, fab, shelxl_may_stop=True)
        for which in (0, 1):
            assert t.stars_and_ruler(out["shelxl"][which]) == t.stars_and_ruler(out["takanawa"][which]) == (["** ILLEGAL TWIN/HKLF COMBINATION **"], [])


@pytest.mark.slow
@pytest.mark.parametrize("kind", ["HKLF 5", "HKLF 4"])
def test_the_polar_axis_with_abin_differs_as_much_for_hklf4_data(tmp_path, kind):
    """The control of POLAR_BOUNDS: the structure of P2(1) with f'' as HKLF 4 data with ABIN (|F + A + iB|^2 of each index, the same
    noise) is refined 15 cycles by both programs; the coordinates and su differ by as much as those of HKLF 5 data (the other sign)."""
    if kind == "HKLF 5":
        ins, lines, fab = case("P2(1) with f''", ls=15)
        result = compare.compare(ins, "\n".join(lines) + "\n", tmp_path / "compare", name="cmp", mem="2g", fab_text=fab)
    else:
        s = structure_of("P2(1) with f''")
        ins, lines, fab = a.case(s, ls=15, keep=KEEP, lists=("LIST 6",))
        result = compare.compare(ins, "\n".join(lines) + "\n", tmp_path / "compare", name="cmp", mem="2g", fab_text=fab)
    bounds = POLAR_BOUNDS["y"] if kind == "HKLF 5" else {**POLAR_BOUNDS["y"], r"^\w+ y$": 3e-4}        # (HKLF 4: 2.5e-4 along y seen)
    failures = [r for r in result.failures if not t.excused(r, bounds)]
    assert not failures, compare.format_comparison(result)
    assert any(r.item.endswith(" y") for r in result.failures)           # the difference is there (the control is not vacuous)


# ---- the COD structures with HKLF 5 data (`-m slow`): a part of the structure moves to name.fab ---------------------------------------

# COD structure -> the atoms that go to name.fab (a solvent or a small ion or molecule, or a pair of atoms: what SQUEEZE would take
# out), with the reason for choosing them.  None of the structures was used to make a rule of ABIN (the rules were made with synthetic
# inputs and the HKLF 4 COD structures of tests/data/cod/abin).
COD_PARTS = {
    "2023283": ("NO3-", ["O4", "N3", "O5", "O6"]),                   # P2(1)/n, a nitrate beside a Ni complex, five batches
    "2023298": ("I-", ["I2"]),                                       # P2(1)/c, the iodide beside an iodoethylammonium (twice: with and without f', f'')
    "2022623": ("a guanidinium-like cation, 10 atoms", ["N1", "C5", "N6", "H6A", "H6B", "N4", "H4", "N3", "N2", "H1"]),  # P2(1)/c, EXTI
    "2022817": ("a molecule of 15 atoms", ["O2", "C21", "O3", "C22", "C23", "C24", "H24", "C25", "C26", "C27", "H27", "H26", "O4", "H4O", "H23"]),
    # P2(1): no centre, a polar axis; one of the two molecules (a pair of atoms in the middle of a molecule breaks the neighbours of its riding H)
    "2022814": ("one of the two molecules, 34 atoms", ["C15", "C16", "C17", "C20", "H24", "N2", "C21", "C28", "H34", "H33", "H32", "C22", "C27", "H31",
                                                       "C26", "C25", "H29", "C24", "H28", "C23", "H27", "H30", "H26", "H25", "C18", "O4", "C19", "H23",
                                                       "H22", "H21", "O3", "H20", "H19", "H18"]),
}


def without_atoms(res_text, names):
    """The .res without the atoms `names`, the restraints and the tables of hydrogen bonds and connectivity that name them, and the
    AFIX groups that nothing is left in."""
    from takanawa.shelx import lexer
    names = {n.upper() for n in names}
    out, pending, emitted = [], None, False
    for r in lexer.lex(res_text):
        if r.kind in (lexer.ATOM, lexer.Q_PEAK):
            if r.keyword.upper() in names:
                continue
            if pending is not None and not emitted:
                out.extend(pending.lines)
                emitted = True
        elif r.kind == lexer.INSTRUCTION and r.keyword == "AFIX":
            m = int(r.words[0]) if r.words and r.words[0].lstrip("-").isdigit() else 0
            if pending is not None and emitted and m == 0:
                out.extend(r.lines)
                pending, emitted = None, False
                continue
            if m == 0:
                pending, emitted = None, False
                continue
            pending, emitted = r, False
            continue
        elif r.kind == lexer.INSTRUCTION and r.keyword in ("DFIX", "DANG", "SADI", "SIMU", "ISOR", "DELU", "RIGU", "FLAT", "CHIV", "SAME", "EADP", "EXYZ",
                                                          "HTAB", "CONF", "RTAB", "MPLA", "BOND", "FREE", "BIND") \
                and any(w.split("_")[0].upper() in names for w in r.words):
            continue
        out.extend(r.lines)
    return "\n".join(out) + "\n"


COD_CASES = [("2023283", False), ("2023298", False), ("2023298", True), ("2022623", False), ("2022817", False), ("2022814", False)]


def cod_id(case):
    return case[0] + ("-with-f''" if case[1] else "")


def cod_input(name, ls, anomalous=False, lists=("LIST 6",)):
    """(.ins, hkl text, .fab text, the deposit's .res as .ins for the whole structure) of a COD structure whose part `COD_PARTS` moves to
    name.fab: the A + iB of the part at the final coordinates (the scattering of the atoms as they are, with f' and f'' when `anomalous`:
    what SQUEEZE writes has none) for every index that a line of the data is written at.  The data and the final values stay as they are."""
    from cctbx.array_family import flex
    from takanawa import fourier_data
    from takanawa.dev import cifref
    from takanawa.shelx import build
    import sponge_inputs as si
    deposit = cifref.read_deposit(t.COD / (name + ".cif"))
    # (2022623 has `FREE O2 H7`, which takanawa refuses with HKLF 5, and the .hkl of 2022814 has the direction cosines of the SADABS output after
    # the batch number: the lines are cut there; test_hklf5_exti.py compares them so too)
    hkl_text = deposit.hkl_text
    if name == "2022814":
        hkl_text = "\n".join(line[:32] for line in hkl_text.rstrip("\n").split("\n")) + "\n"
    names = {n.upper() for n in COD_PARTS[name][1]}
    model = build.build(deposit.res_text)
    selected = flex.bool([s.label.upper() in names for s in model.xray_structure.scatterers()])
    assert selected.count(True) == len(names), sorted(names)
    xs = model.xray_structure.select(selected)
    if not anomalous:
        for scatterer in xs.scatterers():
            scatterer.fp = scatterer.fdp = 0.0
    indices = si.hkl_indices(hkl_text)
    factors, _ = fourier_data.structure_factors(indices, xs.crystal_symmetry(), xs)
    drop = {"ACTA", "HTAB", "LIST", "FREE"}
    ins = shelxl.edited(without_atoms(deposit.res_text, names), drop=drop, ls_cycles=ls, add=["ABIN", *lists])
    whole = shelxl.edited(deposit.res_text, drop={"ACTA", "LIST", "FREE"}, ls_cycles=ls, add=list(lists))
    return ins, hkl_text, hs.fab_text(indices, np.asarray(factors), "free"), whole


# the differences that are known, as the HKLF 5 tests of these structures without ABIN have them (test_hklf5.py, test_hklf5_exti.py, the findings,
# `T-1c`).  2022814 L.S. 15: BASF 0.11497 in shelxl and 0.11507 in takanawa (0.078 of its su 0.0013; the same without EXTI, without f'' and without
# ABIN), which moves the mixed Fc^2 of a group by up to 0.5 where sigma is 0.5, `R1 after merging` by a printed unit, and Fo'^2 of LIST 6 (the
# mixed intensity is its divisor) by up to 5.5 sigma in 165 of 3535 rows (5.7 sigma in 182 rows for the whole structure without ABIN, run by the
# same test).  2023283: TEMP 19.85 is printed 19.8 by shelxl and 19.9 by takanawa (a rounding of the display, test_hklf5.KNOWN_FORMAT)
KNOWN_COD = {("2022814", 15): dict(known={r"^BASF$": 1.2e-4}, known_check={"R1 after merging": 1.1e-4}, known_fcf={"fc2": 1.0, "fo2": 6.0}),
             ("2023283", 0): dict(known_format=["X-H distances (name.lst)"]), ("2023283", 15): dict(known_format=["X-H distances (name.lst)"])}
# the largest differences between the R1 and wR2 of the model with the part in name.fab and of the whole structure (takanawa, L.S. 0): what
# the part's f' and f'' (not in name.fab: what SQUEEZE writes is a density) and the rounding of name.fab make
SAME_FIT = {("2023283", False): (1e-4, 1e-4), ("2023298", False): (6e-4, 6e-3), ("2023298", True): (4e-4, 4e-3), ("2022623", False): (8e-4, 1.2e-3),
            ("2022817", False): (1e-4, 1e-4), ("2022814", False): (1e-4, 1e-4)}


@pytest.mark.slow
@pytest.mark.parametrize("ls", [0, 15])
@pytest.mark.parametrize("case", COD_CASES, ids=cod_id)
def test_cod_hklf5_with_a_part_in_name_fab_agrees_with_shelxl(tmp_path, case, ls):
    """The final .res of the deposit with the atoms of `COD_PARTS` taken out and their A + iB in name.fab for every index that a line is
    written at (with the f' and f'' of the part where the case says so: B is then not 0 in a group with a centre), L.S. 0 or 15 from the
    final values: the statistics, parameters, name.lst, .fcf of LIST 6, the map and the Q peaks are shelxl's (the structures were not used
    to make a rule of ABIN)."""
    name, anomalous = case
    ins, hkl, fab, _ = cod_input(name, ls, anomalous=anomalous)
    known = KNOWN_COD.get((name, ls), {})
    known_check = {**(dict.fromkeys(t.listing_check.ABSOLUTE) if name == "2022814" else {}), **known.get("known_check", {})}
    a.agree(tmp_path, ins, hkl.rstrip("\n").split("\n"), fab, known=known.get("known", ()), known_fcf=known.get("known_fcf"),
            known_format=known.get("known_format", ()), known_check=known_check, peaks=5, weak_peak=True, flat=0.12)


@pytest.mark.slow
@pytest.mark.parametrize("case", COD_CASES, ids=cod_id)
def test_cod_hklf5_with_a_part_in_name_fab_fits_as_the_whole_structure_does(tmp_path, case):
    """What the part's A + iB gives back (takanawa alone, L.S. 0): R1 and wR2 of the model without the part and with name.fab are those of
    the whole structure, up to what SAME_FIT says (the f' and f'' of the part are not in name.fab unless the case says so; with them
    in a group with a centre the difference is what shelxl's rule for B makes of the lines at the opposite of the representative index)."""
    name, anomalous = case
    ins, hkl, fab, whole = cod_input(name, 0, anomalous=anomalous)
    final = {}
    for tag, text, fab_text in (("abin", ins, fab), ("whole", whole, None)):
        directory = tmp_path / tag
        directory.mkdir()
        (directory / "x.ins").write_text(text)
        (directory / "x.hkl").write_text(hkl)
        if fab_text is not None:
            (directory / "x.fab").write_text(fab_text)
        final[tag] = job.refine_files(directory / "x.ins", directory / "x.hkl", directory / "x.res", strict=True).final
    limit_r1, limit_wr2 = SAME_FIT[case]
    assert abs(final["abin"].r1_gt - final["whole"].r1_gt) <= limit_r1 + 1e-9, (final["abin"].r1_gt, final["whole"].r1_gt)
    assert abs(final["abin"].wr2 - final["whole"].wr2) <= limit_wr2 + 1e-9, (final["abin"].wr2, final["whole"].wr2)


# ---- B is not 0 in a group with a centre: the lines at the two indices of a class ---------------------------------------------------

@pytest.mark.slow
@pytest.mark.parametrize("order", ["the line at r first", "the line at -r first"])
@pytest.mark.parametrize("kind", ["general classes", "classes whose proper operations carry r to -r"])
def test_lines_at_both_indices_of_a_class_with_b_not_0_agree_with_shelxl(tmp_path, kind, order):
    """The omitted part has f'' (seed 11), so A + iB of the line at r is not that of the line at -r (shelxl gives the line at the index
    that is on the other side of the representative index of the class the conjugate of what the class has: the Friedel law of a density,
    which F of the structure does not have), and the lines of HKLF 5 data are at both.  The .fab has a line at r and one at -r for each of
    the classes, in both orders (the later counts): every Fc^2 of the .fcf is shelxl's (the single lines of the data are the structure's
    true intensities, so that the misfit is the rule's and not noise)."""
    s = structure_of("P2(1)/c with B")
    base = [h for h in s.indices if not hs.is_absent(s, h) and h[0] > 0]
    picks = [h for h in base if (h[1] == 0) == (kind != "general classes")][:20]
    both = [h for r in picks for h in (r, tuple(-v for v in r))]
    ins, lines, _ = case_groups(s, [[(h, 1)] for h in both], lambda b: 1.0, ls=0, basf=(), lists=("LIST 4",), noise=0.0)
    rows = [h for r in picks for h in ((r, tuple(-v for v in r)) if order == "the line at r first" else (tuple(-v for v in r), r))]
    _, omitted = hs.partial_factors(s, list(KEEP), rows)
    a.agree(tmp_path, ins, lines, hs.fab_text(rows, omitted, "3I4-2F10.4"), table=False, known_check=dict.fromkeys(t.listing_check.ABSOLUTE))


# ---- B is not 0 and a class has more than two indices (zones of four, six or more) ---------------------------------------------------
#
# shelxl carries the line of a class to the index of each line of the data by the last operation, in the order of the SYMM lines of the .ins,
# that takes the index of the .fab to it (a product of an operation with the inversion has the conjugate); a class of four indices or
# more (hk0 of Pbca, P4(2)/n, I4(1)/a, Fddd, hk0 and the like of P6(3)/m and Pa-3) has proper operations and operations with the inversion
# between all its indices, which the 2-index zones of P2(1)/c and C2/c do not show.  Only an input whose model and name.fab both have f''
# can tell it (a real F has |F + A + iB| = |F + A - iB|): BOTH_SIDES of test_abin.py.

BAND_GROUPS = [("C 1 2/c 1", None), ("P b c a", None), ("P 42/n :2", None), ("I 41/a :2", None), ("P 63/m", None), ("F d d d :2", None),
               ("P a -3", None),
               # no centre: the same list of operations with the Friedel opposite for the product with the inversion (the zones h0l of P2(1), hk0
               # of P4 and P2(1)2(1)2(1), where a proper operation and that product both take h to -h)
               ("P 1 21 1", None), ("C 1 2 1", None), ("P 21 21 21", None), ("P 4", None), ("P 41 21 2", None), ("R 3 :H", None), ("P 61", None)]


def known_absolute(symbol):
    """The lines of the absolute structure that shelxl writes for HKLF 5 data of a group with no centre and takanawa does not (D-107, D-145)."""
    return dict.fromkeys(t.listing_check.ABSOLUTE) if not sgtbx.space_group_info(symbol).group().is_centric() else ()


def one_line_per_class(s, anchor, seed):
    """`fab_edit` of `case_groups` with one line for each class of the indices of the lines (a class and its Friedel opposite are one), at an
    index of the class that `anchor` tells: "first" the smallest, "random" one of them (the value of the line is the true A + iB there)."""
    import random
    rng = random.Random(seed)
    sg = s.xs.space_group()

    def edit(indices, factors):
        by_class = {}
        for h, f in zip(indices, factors):
            by_class.setdefault(reflections.representative(tuple(h), sg, True), []).append((h, f))
        chosen = [members[0] if anchor == "first" else rng.choice(members) for members in by_class.values()]
        return hs.fab_text([h for h, _ in chosen], [f for _, f in chosen], "3I4-2F10.4")
    return edit


def every_index_of_each_class(s):
    """The groups of one line each for every index of every class (and its Friedel opposite) of the data's reflections that is not
    systematically absent."""
    seen = []
    for u in s.indices:
        if not hs.is_absent(s, u):
            for h in equivalents_of(s, u):
                if h not in seen:
                    seen.append(h)
    return [[(h, 1)] for h in seen]


@pytest.mark.slow
@pytest.mark.parametrize("symbol,cell", BAND_GROUPS)
@pytest.mark.parametrize("anchor", ["first", "random"])
def test_every_index_of_a_class_with_b_not_0_agrees_with_shelxl(tmp_path, symbol, cell, anchor):
    """A line of the data at every index of each class (the observations are the true intensities), name.fab one line per class at the
    smallest index of the class or at a random one, with the true A + iB there: the Fc^2 of every line of the .fcf are shelxl's."""
    s = hs.structure(symbol, seed=11, d_min=1.4, cell=cell, **a.BOTH_SIDES)
    ins, lines, fab = case_groups(s, every_index_of_each_class(s), lambda b: 1.0, ls=0, basf=(), lists=("LIST 4",), noise=0.0,
                                  fab_edit=one_line_per_class(s, anchor, seed=3))
    # (P4(1)2(1)2 with the lines at the smallest indices: GooF 3.581 and 3.58 in the two programs, one unit of the last digit that shelxl prints
    # beyond what `compare` allows, and wR2, R1 and every line of name.lst the same; spec §2)
    boundary = {r"^(Restrained )?GooF$": 1.1e-3} if (symbol, anchor) == ("P 41 21 2", "first") else ()
    a.agree(tmp_path, ins, lines, fab, table=False, known_fcf={"header": {"symmetry": None}} if symbol.startswith(("I", "F")) else None,
            known_check=known_absolute(symbol), known=boundary)


@pytest.mark.slow
@pytest.mark.parametrize("symbol,cell", BAND_GROUPS)
def test_the_order_of_the_symm_lines_decides_which_operation_carries_the_line_with_hklf5(tmp_path, symbol, cell):
    """The same with the SYMM lines of the .ins in another order, half of them as the product with the inversion (`reordered_symm`)."""
    s = hs.structure(symbol, seed=11, d_min=1.4, cell=cell, **a.BOTH_SIDES)
    ins, lines, fab = case_groups(s, every_index_of_each_class(s), lambda b: 1.0, ls=0, basf=(), lists=("LIST 4",), noise=0.0,
                                  fab_edit=one_line_per_class(s, "random", seed=4))
    a.agree(tmp_path, a.reordered_symm(ins, 2), lines, fab, table=False, known_fcf={"header": {"symmetry": None}} if symbol.startswith(("I", "F")) else None,
            known_check=known_absolute(symbol))
