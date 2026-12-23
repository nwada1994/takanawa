"""HKLF 5 data at L.S. 0 and 15 against shelxl (step T-1a, D-130, D-132, docs/findings/hklf5-abin-twst.md).

Synthetic inputs (scripts/dev/hklf5_synth.py: seven atoms in P2(1)/c, P-1, P2(1) and P2(1)2(1)2(1), with the
data of two to four domains, composite lines, lines of one domain, noise) and the COD structures in
tests/data/cod/hklf5 (`-m slow`).  R1, wR2, GooF, the numbers of reflections and parameters, the atoms and their su,
the BASF of the .res and its su, the sections of name.lst that are about the reflections line for line
(`Reflections read` to `Reflection statistics`), the standard output's lines, the table of the most disagreeable
reflections (by the index of the line as written, which repeats), and the stops of the reading.

The differences that are known are excused item by item and by their size (`known`: {pattern of the item: largest
|shelxl - takanawa|, or "n%" of shelxl's value}), not by the item alone.

shelxl estimates an overall scale factor of 1.0 in a way takanawa does not reproduce (spec I-25): the inputs carry
the scale of takanawa's least squares, so that the scale of the input and the least-squares scale agree.

The .fcf (LIST 4 of these inputs: one row for each measurement, in the order of the file) is compared with
`fcf_check` in every comparison; LIST 6, the difference map and the Q peaks, and the COD structures' .fcf and map are in
test_hklf5_fcf.py (step T-1b).  The Flack x and Parsons lines of a non-centrosymmetric group are named as for a general
twin (D-107); the comparisons allow those lines to differ.
"""

import ast
import re
import sys
from pathlib import Path

import pytest

from takanawa import job
from takanawa.shelx import insfile
from takanawa.dev import cifref, compare, fcf_check, listing_check, listing_format_check as lfc, listing_reflections_check as lrc, shelxl

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts" / "dev"))
import hklf5_synth as hs                                    # noqa: E402

COD = Path(__file__).resolve().parents[1] / "data" / "cod" / "hklf5"

pytestmark = [pytest.mark.shelxl, pytest.mark.skipif(shelxl.find() is None, reason="shelxl not installed")]

CELL = (7.914, 6.358, 10.858, 90.0, 97.5, 90.0)
LAW2 = (1, 0, 0, 0, -1, 0, 0, 0, -1)
LAW3 = (0, 0, 1, 0, 1, 0, -1, 0, 0)
LAW4 = (0, 0, -1, 0, 1, 0, 1, 0, 0)

# the lines of the absolute structure of a non-centrosymmetric group are named, not written (D-107, D-145)
NAMED = set()
ABSOLUTE = set(listing_check.ABSOLUTE)


def named_absolute(pair):
    """A line of the absolute structure that shelxl writes and takanawa does not (a line that takanawa writes is not excused)."""
    return pair.kind in ABSOLUTE and bool(pair.shelxl) and not pair.takanawa


def flack_near(pair):
    """The two values of Flack x with a strong EXTI (0.3 to 0.5), a known difference (docs/findings/absolute-structure.md): the same
    number of quotients, x within 0.6 of the su and the su within 10 %.  Larger differences are not excused."""
    if pair.kind not in ("Flack x", "Parsons x") or not pair.layout_ok:
        return False
    a, b = (re.search(r"x = +(-?\d+\.(\d+))\((\d+)\)(?: from +(\d+))?", line) for line in (pair.shelxl, pair.takanawa))
    if not (a and b) or a[4] != b[4]:
        return False
    su = [int(m[3]) / 10 ** len(m[2]) for m in (a, b)]
    return abs(float(a[1]) - float(b[1])) <= 0.6 * su[0] and abs(su[0] - su[1]) <= 0.1 * su[0]


def synth(symbol="P 1 21/c 1", seed=7, d_min=1.3, anomalous=False, cell=CELL):
    return hs.structure(symbol, seed=seed, d_min=d_min, cell=cell, anomalous=anomalous)


def osf_of(ins, lines, tmp_path):
    """sqrt of the least-squares scale of takanawa for these data, to six decimals."""
    d = tmp_path / "osf"
    d.mkdir(parents=True, exist_ok=True)
    (d / "a.ins").write_text(ins.replace("FVAR 1.0", "FVAR 1.0001"))
    (d / "a.hkl").write_text("\n".join(lines) + "\n")
    result = job.refine_files(d / "a.ins", d / "a.hkl", d / "a.res", strict=True)
    return "%.6f" % (result.refinement.ls.scale_factor() ** 0.5)


def refines(ins):
    """Whether the .ins has L.S. cycles: the scale of the input matters at L.S. 0 only (spec I-25)."""
    return re.search(r"(?m)^L\.S\. +[1-9]", ins) is not None


def delta_within(shelxl_value, takanawa_value, bound):
    """|shelxl - takanawa| <= bound; a bound that is a string "n%" is a percentage of shelxl's value."""
    try:
        delta, scale = abs(float(shelxl_value) - float(takanawa_value)), abs(float(shelxl_value))
    except (TypeError, ValueError):
        return False
    return delta <= (float(bound[:-1]) / 100 * scale if isinstance(bound, str) else bound) + 1e-12


def excused(row, known):
    """Whether a failing row of `compare` may differ.  `known`: patterns of the items (any size of difference), or a dict
    {pattern: bound} (the first pattern that matches the item decides, and the difference is limited: `delta_within`)."""
    patterns = known if isinstance(known, dict) else dict.fromkeys(known)
    for pattern, bound in patterns.items():
        if re.search(pattern, row.item):
            return bound is None or delta_within(row.shelxl, row.takanawa, bound)
    return False


def lines_within(pair, bound):
    """The two lines of a pair of listing_check have the same integers and numbers that differ by `bound` at most."""
    a, b = (re.findall(r"-?\d+(?:\.\d+)?", line) for line in (pair.shelxl, pair.takanawa))
    return len(a) == len(b) and all(x == y if "." not in x and "." not in y else delta_within(x, y, bound) for x, y in zip(a, b))


def fcf_agrees(report, known=None):
    """Whether the .fcf of takanawa agrees with shelxl's as spec §2 asks (`fcf_check.compare`): the same rows in the same order,
    the same header, Fc^2, Fo^2 and sigma within 0.05 sigma (and the printed unit), the phase within 1 degree.  `known`: limits
    {"fc2": the largest |dFc^2|/sigma beyond the printed allowance, "fo2": the same of Fo^2, "sigma": of sigma, "cell": the largest
    difference of a cell parameter (a display edge of the cell: the angle written 90.656 or 90.657) that the `cell` item of the header
    may have} for the known differences.  No other item of the header may differ."""
    known = known or {}
    if not report.same_reflections or report.phase_over or report.status_over:
        return False
    for item in report.header:
        if "cell" in known and item.startswith("cell "):
            shelxl_cell, takanawa_cell = (ast.literal_eval(part) for part in item[len("cell "):].split(" / "))
            if max(abs(x - y) for x, y in zip(shelxl_cell, takanawa_cell)) <= known["cell"] + 1e-9:
                continue
        return False
    return (report.fc2_beyond_max < known.get("fc2", fcf_check.FC2_LIMIT) and report.fo2_beyond_max < known.get("fo2", fcf_check.FC2_LIMIT)
            and report.sigma_beyond_max < known.get("sigma", fcf_check.FC2_LIMIT))


def assert_agrees(tmp_path, ins, lines, name="cmp", osf=True, known=(), known_format=(), known_check=(), absolute=False, table=True, known_fcf=None, basf_bound=1e-4):
    """shelxl and takanawa on the input: the statistics and the parameters (compare), the reflection sections, the
    other sections and lines (listing_format_check, listing_check) and the table of the most disagreeable
    reflections.  `known`: patterns of the items of `compare` that may differ, `known_format`: the kinds of line of
    the format check that may, `known_check` those of the lines of listing_check (comparisons that the tests name; a dict
    {kind: bound} limits the numbers of the lines, `lines_within`)."""
    hkl = "\n".join(lines) + "\n"
    if osf and not refines(ins):
        ins = ins.replace("FVAR 1.0", "FVAR " + osf_of(ins, lines, tmp_path))
    result = compare.compare(ins, hkl, tmp_path / "compare", name=name, mem="2g")
    failures = [r for r in result.failures if not excused(r, known)]
    assert not failures, compare.format_comparison(result)
    out = lfc.run_both(ins, hkl, tmp_path / "format", name, mem="2g")
    diff = lrc.differences(out["shelxl"][1], out["takanawa"][1])
    assert lrc.block(out["shelxl"][1]) and diff == [], "\n".join(diff)
    report = lfc.check(out["shelxl"][0], out["shelxl"][1], out["takanawa"][0], out["takanawa"][1], name)
    assert not [p for p in report.pairs if not p.ok and p.kind not in known_format], lfc.format_report(report)
    o2 = listing_check.run_both(ins, hkl, tmp_path / "check", name)
    check = listing_check.check(o2["shelxl"][0], o2["shelxl"][1], o2["takanawa"][0], o2["takanawa"][1], name,
                                symmetry=o2["symmetry"], ties=o2["ties"])
    fcf_report = fcf_check.compare(o2["shelxl_fcf"], o2["takanawa_fcf"], name)
    assert o2["shelxl_fcf"].strip() and fcf_agrees(fcf_report, known_fcf), fcf_check.format_report(fcf_report)
    bounds = known_check if isinstance(known_check, dict) else dict.fromkeys(known_check)
    allowed = NAMED | set(bounds) | (ABSOLUTE if absolute else set())
    bad = [p for p in check.pairs if not (p.layout_ok and p.values_ok is not False) and p.kind not in NAMED and not (absolute and named_absolute(p))
           and not (p.kind in bounds and (bounds[p.kind] is None or (p.layout_ok and lines_within(p, bounds[p.kind]))))]
    assert not bad, listing_check.format_report(check)
    assert set(check.missing) <= allowed, check.missing
    if table:
        rows_s, _ = listing_check._table(o2["shelxl"][1])
        rows_t, _ = listing_check._table(o2["takanawa"][1])
        assert len(rows_s) == len(rows_t) > 0
        # the rows near the end of the table can be swapped for others that have almost the same Error/esd
        differing = [r for r in listing_check.compare_tables_by_index(rows_s, rows_t)
                     if abs((r.shelxl or r.takanawa)[3] - (rows_s if r.shelxl else rows_t)[-1][3]) > 0.03]
        assert not differing, [(r.key, r.note) for r in differing]
    res = {who: (tmp_path / "compare" / who / (name + ".res")).read_text(encoding="latin-1") for who in ("shelxl", "takanawa")}
    basf = {who: [l.split() for l in text.splitlines() if l.startswith("BASF")] for who, text in res.items()}
    if refines(ins):
        # (refined: the values are compared with their su in `compare`; they differ by 5 % of the su at most)
        assert [len(r) for r in basf["shelxl"]] == [len(r) for r in basf["takanawa"]], basf
        assert all(abs(float(a) - float(b)) <= basf_bound + 1e-12 for x, y in zip(basf["shelxl"], basf["takanawa"]) for a, b in zip(x[1:], y[1:])), basf
    else:
        assert basf["shelxl"] == basf["takanawa"], basf
    assert [l for l in res["shelxl"].splitlines() if l.startswith("HKLF")] == [l for l in res["takanawa"].splitlines() if l.startswith("HKLF")]
    return out


def lines_of(s, laws, fractions, **kw):
    return hs.hklf5(s, laws, fractions, noise=1.0, **kw)[0]


# ---- the batch numbers ---------------------------------------------------------------------------------------------------

@pytest.mark.parametrize("ls", [0, 15])
def test_two_domains_with_a_basf_agree_with_shelxl(tmp_path, ls):
    s = synth()
    assert_agrees(tmp_path, hs.ins_for(s, ls=ls, basf=[0.3], lists=("LIST 4",)), lines_of(s, [LAW2], [0.3], seed=1))


@pytest.mark.parametrize("ls", [0, 15])
def test_without_a_basf_the_domains_are_fixed_at_one_over_n(tmp_path, ls):
    s = synth()
    assert_agrees(tmp_path, hs.ins_for(s, ls=ls, lists=("LIST 4",)), lines_of(s, [LAW2], [0.3], seed=1))
    # three domains: 1/3 each
    assert_agrees(tmp_path / "three", hs.ins_for(s, ls=ls, lists=("LIST 4",)), lines_of(s, [LAW2, LAW3], [0.3, 0.2], seed=2))


@pytest.mark.parametrize("ls", [0, 15])
def test_a_component_of_batch_minus_1_and_an_observation_of_batch_2_agree_with_shelxl(tmp_path, ls):
    # the form of COD 2023253, and lines in both orders in one file
    s = synth()
    x = [0.3]
    scale_of = lambda b: (1 - sum(x)) if abs(b) == 1 else x[abs(b) - 2]
    groups = [[(h, -1), (hs.apply_law(LAW2, h), 2)] if i % 2 else [(hs.apply_law(LAW2, h), -2), (h, 1)]
              for i, h in enumerate(s.indices[:150])]
    assert_agrees(tmp_path, hs.ins_for(s, ls=ls, basf=[0.3], lists=("LIST 4",)), hs.raw_lines(s, groups, scale_of, noise=1.0))


@pytest.mark.parametrize("ls", [0, 15])
def test_one_domain_with_components_adds_them_as_shelxl_does(tmp_path, ls):
    """N = 1 (the largest |batch| is 1) with lines of components (batch -1): SHELXL adds the components to Fc^2 with the
    scale 1 (1/N), with no BASF; the Fo^2 here are made with them added and, in the second input, without (R1 is large
    in both programs then)."""
    s = synth()
    groups = [[(hs.apply_law(LAW2, h), -1), (h, 1)] if i % 3 else [(h, 1)] for i, h in enumerate(s.indices[:150])]
    ins = hs.ins_for(s, ls=ls, lists=("LIST 4",))
    # (seed 4: with seed 3 the R1 of the refinement is 0.0322499 and shelxl prints 0.0323, a border of the printing)
    assert_agrees(tmp_path / "added", ins, hs.raw_lines(s, groups, lambda b: 1.0, noise=1.0, seed=4))
    if not ls:      # (the model that the data do not fit: its R1 is on a border of printing after 15 cycles)
        assert_agrees(tmp_path / "ignored", ins, hs.raw_lines(s, groups, lambda b: 1.0 if b > 0 else 0.0, noise=1.0, seed=4))


# ---- what stops, and how ----------------------------------------------------------------------------------------------------

def stars_and_ruler(output):
    rows = output.splitlines()
    return [r.strip() for r in rows if r.strip().startswith("**") and "Warning" not in r and "MERG code" not in r], \
        [r for r in rows if r.startswith("   1111222233334444") or r.startswith(" >>")]


def run_both(tmp_path, ins, lines, name="cmp", shelxl_may_stop=False):
    return lfc.run_both(ins, "\n".join(lines) + "\n", tmp_path, name, mem="2g", shelxl_may_stop=shelxl_may_stop)


@pytest.mark.parametrize("what", ["batch 0", "batch beyond the BASF values", "no number", "no data"])
def test_the_stops_of_the_reading_are_shelxls(tmp_path, what):
    s = synth()
    lines = lines_of(s, [LAW2], [0.3], seed=1)
    ins = hs.ins_for(s, basf=[0.3], lists=("LIST 4",)).replace("FVAR 1.0", "FVAR 0.55")
    if what == "batch 0":
        lines[10] = lines[10][:28] + "   0"
    elif what == "batch beyond the BASF values":
        lines[20] = lines[20][:28] + "  -3"
    elif what == "no number":
        lines[12] = lines[12][:20] + "  abc.de" + lines[12][28:]
    else:
        lines = [lines[-1]]
    out = run_both(tmp_path, ins, lines, shelxl_may_stop=True)
    assert stars_and_ruler(out["shelxl"][0]) == stars_and_ruler(out["takanawa"][0])
    assert stars_and_ruler(out["shelxl"][1]) == stars_and_ruler(out["takanawa"][1])
    assert stars_and_ruler(out["shelxl"][0])[0]


@pytest.mark.parametrize("twin", ["TWIN", "TWIN -1 0 0 0 -1 0 0 0 -1", "TWIN 1 0 0 0 -1 0 0 0 -1 2"])
def test_a_twin_with_hklf5_is_illegal(tmp_path, twin):
    s = synth()
    out = run_both(tmp_path, hs.ins_for(s, basf=[0.3], twin=twin, lists=("LIST 4",)), lines_of(s, [LAW2], [0.3], seed=1), shelxl_may_stop=True)
    for which in (0, 1):
        assert stars_and_ruler(out["shelxl"][which]) == stars_and_ruler(out["takanawa"][which]) == (
            ["** ILLEGAL TWIN/HKLF COMBINATION **"], [])


# ---- the filters, line by line (slow: each is a run of shelxl) ---------------------------------------------------------------

@pytest.mark.slow
@pytest.mark.parametrize("ls", [0, 15])
def test_the_filters_agree_with_shelxl(tmp_path, ls):
    """OMIT h k l by a line's index (an observation and a component), SHEL and OMIT's 2-theta limit with the
    components of the groups that are dropped, systematic absences with the count before the first group kept, the
    HKLF scale, and OMIT s: each in a run of its own, as in step T-1a's study (findings, 'T-1a, first part')."""
    s = synth(d_min=0.9)
    x = [0.3]
    scale_of = lambda b: (1 - sum(x)) if abs(b) == 1 else x[abs(b) - 2]
    idx = s.indices[:300]
    groups = [[(hs.apply_law(LAW2, h), -2), (h, 1)] for h in idx[:100]]
    lines = hs.raw_lines(s, groups, scale_of, noise=1.0)
    absent = lambda h: (h[0], 0, 2 * (h[2] // 2) + 1)
    uc = s.xs.unit_cell()
    far = [h for h in s.indices if uc.d(tuple(h)) < 1.0]
    near = [h for h in s.indices if uc.d(tuple(h)) > 1.6]
    types = [(near, near), (near, far), (far, near), (far, far)]
    import random
    rng = random.Random(5)
    # (a refinement needs more groups inside the limits than the 29 parameters)
    shel_groups = [[(rng.choice(c), -2), (rng.choice(o), 1)] for o, c in types for _ in range(30 if not ls else 120)]
    shel_lines = hs.raw_lines(s, shel_groups, scale_of, noise=1.0)
    absent_lines = (lines[:-1] + [hs.hklf_line(absent(h), 500.0 + k, 5.0, 1) for k, h in enumerate(idx[:20])]
                    + [hs.hklf_line(absent(idx[20]), 400.0, 5.0, -2), hs.hklf_line(absent(idx[21]), 400.0, 5.0, 1)]
                    + [hs.hklf_line(idx[30], 400.0, 5.0, -2), hs.hklf_line(absent(idx[22]), 400.0, 5.0, 1)]
                    + [lines[-1]])
    absent_first = [hs.hklf_line(absent(idx[1]), 3.0, 5.0, 1), hs.hklf_line(absent(idx[2]), 3.0, 5.0, 1)] + lines
    h5 = idx[5]
    comp = hs.apply_law(LAW2, idx[7])

    def consistent(d_high, d_low):
        """Groups for a refinement with the limits d_high >= d >= d_low: the observations are inside, the components
        anywhere, and the Fo^2 are made of the lines that are inside (what is left of the group after the limits),
        so that the model fits the data that are kept (the Fo^2 of the inputs above are made of all the lines)."""
        inside = [h for h in s.indices if d_low <= uc.d(tuple(h)) <= d_high]
        rng_ = random.Random(6)
        groups = [[(rng_.choice(s.indices), -2), (rng_.choice(inside), 1)] for _ in range(150)]
        part = lambda g, fsq: sum(scale_of(b) * fsq[tuple(h)] for h, b in g if d_low <= uc.d(tuple(h)) <= d_high)
        return hs.raw_lines(s, groups, scale_of, noise=1.0, seed=8, transform=part)
    if ls:
        shel_lines = consistent(1.6, 0.7)
        shel2_lines = consistent(20.0, 0.95)
    else:
        shel2_lines = shel_lines
    cases = {
        "omit an observation": (["OMIT %d %d %d" % h5], lines),
        "omit a component": (["OMIT %d %d %d" % comp], lines),
        "omit two": (["OMIT %d %d %d" % h5, "OMIT %d %d %d" % idx[9]], lines),
        "shel": (["SHEL 1.6 0.7"], shel_lines),
        "omit 2-theta": (["OMIT 0 55"], shel_lines),
        "shel and omit 2-theta": (["SHEL 20 0.95", "OMIT -3 50"], shel2_lines),
        "absences": ([], absent_lines),
        "absent lines first": ([], absent_first),
        "omit s": (["OMIT -3"], lines),
    }
    for name, (extra, ln) in cases.items():
        try:
            assert_agrees(tmp_path / name.replace(" ", "_"), hs.ins_for(s, ls=ls, basf=[0.3], extra_lines=extra, lists=("LIST 4",)), ln, name="cmp")
        except AssertionError as error:
            raise AssertionError("%s: %s" % (name, str(error)[:1500])) from None
    for name, hklf in (("hklf s", "HKLF 5 2"), ("hklf s sm", "HKLF 5 2 1 0 0 0 1 0 0 0 1 3")):
        assert_agrees(tmp_path / name.replace(" ", "_"), hs.ins_for(s, ls=ls, hklf=hklf, basf=[0.3], lists=("LIST 4",)), lines, name="cmp")


def kinds(s):
    """Indices of the synthetic structure (P2(1)/c, d down to 0.9): 'p' present, 'a' systematically absent, both inside
    SHEL 20 1.0 and a little away from it, 'f' and 'z' the same outside it (resolution beyond 1.0)."""
    from cctbx import miller
    from cctbx.array_family import flex
    cs = s.xs.crystal_symmetry()
    uc = s.xs.unit_cell()

    def absent(h):
        return bool(miller.set(cs, flex.miller_index([tuple(h)]), anomalous_flag=False).sys_absent_flags().data()[0])
    return {"p": [h for h in s.indices if not absent(h) and uc.d(tuple(h)) > 1.4],
            "a": [(h, 0, l) for l in (1, 3, 5, 7) for h in range(-5, 6) if absent((h, 0, l)) and uc.d((h, 0, l)) > 1.4],
            "f": [h for h in s.indices if not absent(h) and uc.d(tuple(h)) < 0.95],
            "z": [(h, 0, l) for l in range(5, 12, 2) for h in range(-8, 9) if absent((h, 0, l)) and uc.d((h, 0, l)) < 0.95]}


def stream_input(s, spec, seed=1):
    """HKLF 5 lines from groups of tokens: 'p' present, 'a' absent, 'f' present and 'z' absent beyond SHEL 20 1.0, then
    '-' (a component, batch -2) or '+' (an observation, batch 1); a '!' after them is an OMIT h k l of that line, a '*' a
    strong line (Fo^2 about 500, sigma 5).  The Fo^2 of the line j of a group is that of the mixture of the group times
    1 + 0.07 j, so that the line that a measurement takes its Fo^2 from shows.  Returns (lines, the OMIT lines).  A group of 30 ordinary ones ends the file
    (parameters need data)."""
    pool = {k: iter(v) for k, v in kinds(s).items()}
    x = [0.3]
    scale_of = lambda b: (1 - sum(x)) if abs(b) == 1 else x[abs(b) - 2]
    groups, omits = [], []
    strong = set()
    for g, group in enumerate(list(spec) + [["p-", "p+"]] * 30):
        members = []
        for j, token in enumerate(group):
            h = tuple(next(pool[token[0]]))
            members.append((h, -2 if token[1] == "-" else 1))
            if "!" in token:
                omits.append("OMIT %d %d %d" % h)
            if "*" in token:
                strong.add((g, j))
        groups.append(members)
    lines = hs.raw_lines(s, groups, scale_of, noise=1.0, seed=seed)
    k = 0
    for g, members in enumerate(groups):
        for j, _ in enumerate(members):
            row = lines[k]
            fo, sigma = float(row[12:20]) * (1 + 0.07 * j), float(row[20:28]) * (1 + 0.07 * j)
            if (g, j) in strong:
                fo, sigma = 500.0 + 3 * g, 5.0
            lines[k] = hs.hklf_line((int(row[0:4]), int(row[4:8]), int(row[8:12])), fo, sigma, int(row[28:32]))
            k += 1
    return lines, omits


N = ["p-", "p+"]


def test_the_components_of_a_group_that_was_dropped_stay_for_an_absent_observation_as_shelxl_does(tmp_path):
    """Group A: a component and an observation that is omitted; group B: an observation that is absent.  SHELXL keeps B
    with the component of A (its measurement: the index, Fo^2 and sigma of that component line) and drops A."""
    s = synth(d_min=0.9)
    lines, omits = stream_input(s, [N, ["p-", "p+!"], ["a+"], N])
    out = assert_agrees(tmp_path, hs.ins_for(s, basf=[0.3], extra_lines=omits, lists=("LIST 4",)), lines)
    assert "Systematically absent reflections rejected" not in out["shelxl"][1]


def more_input(s):
    """Inputs with lines in `Why rejected`: SHEL's, a strong absent group at the start of the file (counted among the
    violations) and groups with components."""
    spec = [["a+*"], N, ["f+"], ["p-", "f+"], N, ["z+"], N, ["p-", "p+!"], ["a+"], N]
    lines, omits = stream_input(s, spec, seed=5)
    return lines, omits + ["SHEL 20 1.0"]


def reflection_sections_agree(tmp_path, ins, lines, name="cmp"):
    """The sections of name.lst about the reflections (`Why rejected` to the statistics, with the blank lines in front of
    them) are shelxl's; only these are compared: what else the .lst has at MORE 0 or 3 and more is not HKLF 5's."""
    out = lfc.run_both(ins, "\n".join(lines) + "\n", tmp_path, name, mem="2g")
    diff = lrc.differences(out["shelxl"][1], out["takanawa"][1])
    assert lrc.block(out["shelxl"][1]) and diff == [], "\n".join(diff)
    return out


def test_more_0_with_the_message_of_merg_has_one_blank_line_less_in_front_of_the_reflections(tmp_path):
    """With MORE 0 and the line `MERG code changed to 0 ...` (a MERG that is not 0), the .lst has one blank line less in
    front of the reflection sections (listing_values.reflection_lines); with MERG 0 there is no such line and no such rule."""
    s = synth(d_min=0.9)
    lines, extra = more_input(s)
    for merg in ("MERG 2", "MERG 0"):
        out = reflection_sections_agree(tmp_path / merg.replace(" ", "_"),
                                        hs.ins_for(s, basf=[0.3], extra_lines=extra + ["MORE 0", merg], lists=("LIST 4",)), lines)
        assert ("MERG code changed" in out["shelxl"][1]) == (merg != "MERG 0")


@pytest.mark.slow
@pytest.mark.parametrize("more", [-2, -1, 1, 2, 3, 4])
def test_the_levels_of_more_agree_with_shelxl_in_the_reflection_sections(tmp_path, more):
    s = synth(d_min=0.9)
    lines, extra = more_input(s)
    reflection_sections_agree(tmp_path, hs.ins_for(s, basf=[0.3], extra_lines=extra + ["MORE %d" % more], lists=("LIST 4",)), lines)


@pytest.mark.slow
def test_the_groups_that_are_dropped_and_the_components_they_leave_agree_with_shelxl(tmp_path):
    """The forms of findings `T-1a fix` section 2: the observation of A outside SHEL's limits, the components used
    once, two groups in a row that leave components, a component that is absent or outside the limits, a group at the
    start of the file, an absent observation that is also omitted, a group dropped for absence that leaves its
    components."""
    s = synth(d_min=0.9)
    cases = {
        "shel": ([N, ["p-", "f+"], ["a+"], N], True),
        "used once": ([N, ["p-", "p+!"], ["a+"], ["a+"], N], False),
        "two before": ([N, ["p-", "p+!"], ["p-", "p+!"], ["a+"], ["a+"], N], False),
        "absent group first": ([["a-", "a+"], ["p-", "a+!"], N, N], False),
        "start": ([["a+"], ["p-", "p+!"], ["a+"], N], False),
        "absent component": ([N, ["a-", "p+!"], ["a+"], N], False),
        "outside component": ([N, ["f-", "p+!"], ["a+"], N], True),
        "outside and absent": ([N, ["p-", "p+!"], ["z+"], ["a+"], N], True),
        "absent and omitted": ([N, ["p-", "p+!"], ["a+!"], N], False),
        "absent group with components": ([N, ["p-", "p+!"], ["a-", "a-", "a+"], N], False),
        "last": ([N, N, ["p-", "p+!"]], False),
        "omitted component": ([["p-!", "a+"], N, N], False),
        "strong absences at the start": ([["a+*"], ["a-", "a+*"], ["a+"], N, ["a+*"], N], False),
    }
    for name, (spec, shel) in cases.items():
        lines, omits = stream_input(s, spec, seed=3)
        extra = omits + (["SHEL 20 1.0"] if shel else [])
        assert_agrees(tmp_path / name.replace(" ", "_"), hs.ins_for(s, basf=[0.3], extra_lines=extra, lists=("LIST 4",)), lines)


@pytest.mark.slow
@pytest.mark.parametrize("ls", [0, 15])
def test_merg_codes_agree_with_shelxl(tmp_path, ls):
    s = synth()
    lines = lines_of(s, [LAW2], [0.3], seed=1)
    for merg in ("MERG 0", "MERG 1", "MERG 3", "MERG 4"):
        assert_agrees(tmp_path / merg.replace(" ", "_"), hs.ins_for(s, ls=ls, basf=[0.3], extra_lines=[merg], lists=("LIST 4",)), lines)


# ---- more domains, other groups, negative Fc^2, restraints and PART (slow) ------------------------------------------------

@pytest.mark.slow
@pytest.mark.parametrize("ls", [0, 15])
def test_three_and_four_domains_agree_with_shelxl(tmp_path, ls):
    s = synth()
    assert_agrees(tmp_path / "three", hs.ins_for(s, ls=ls, basf=[0.3, 0.2], lists=("LIST 4",)), lines_of(s, [LAW2, LAW3], [0.3, 0.2], seed=2))
    assert_agrees(tmp_path / "four", hs.ins_for(s, ls=ls, basf=[0.3, 0.2, 0.1], lists=("LIST 4",)),
                  lines_of(s, [LAW2, LAW3, LAW4], [0.3, 0.2, 0.1], seed=3))


@pytest.mark.slow
@pytest.mark.parametrize("basf", [[0.8, 0.7], [0.5, 0.5], [-0.2, 0.4]])
def test_a_negative_calculated_intensity_is_starred_as_shelxl_does(tmp_path, basf):
    s = synth()
    x = [0.8, 0.7]
    scale_of = lambda b: (1 - sum(x)) if abs(b) == 1 else x[abs(b) - 2]
    groups = [[(hs.apply_law(LAW3, h), -3), (hs.apply_law(LAW2, h), -2), (h, 1)] for h in s.indices[:200]]
    lines = hs.raw_lines(s, groups, scale_of, noise=1.0)
    out = assert_agrees(tmp_path, hs.ins_for(s, basf=basf, lists=("LIST 4",)), lines)
    assert any(r.startswith(" *") for r in out["shelxl"][1].splitlines())
    assert [r for r in out["takanawa"][1].splitlines() if r.startswith(" *")]


# The polar axis of P2(1) with a heavy atom with f'' (S4: 0.8 e).  The origin along y is fixed by a row of each program
# (spec D-127, I-9 (A)): the whole structure moves along y, the same for every atom (seeds 1 to 4 of the data: 0.00006 to
# 0.00038 A, either sign), and the su along y of the heavy atom differ (shelxl 0.00010 to 0.00012, takanawa 0.00018 to 0.00021
# in fractions: 0.0005 to 0.0006 A), those of the others by 0.0001 A at most.  HKLF 4 data of the same structure give the
# same (shift 0.00008 to 0.00044 A, S4 0.0004 to 0.00046 A): the difference is I-9's kind, not HKLF 5's (the findings, `T-1a, second fix`).
# Limits for the data of the tests (fractions of b = 6.358 A): the shift 9e-5 (0.00057 A; seen 6e-5), the su of S4 1.2e-4
# (0.00076 A; seen 7.6e-5), the su of the others 5e-5 (0.0003 A; seen 2.3e-5).
POLAR_BOUNDS = {r"^S4 y su$": 1.2e-4, r"^\w+ y su$": 5e-5, r"^\w+ y$": 9e-5}


def assert_polar_axis_as_known(workdir):
    """The coordinates along y of the two programs differ by one value for every atom, of the size above."""
    res = {who: insfile.read((workdir / who / "cmp.res").read_text(encoding="latin-1"), apply_shared=False)
           for who in ("shelxl", "takanawa")}
    shifts = [b.site[1].p - a.site[1].p for a, b in zip(res["shelxl"].atoms, res["takanawa"].atoms)]
    assert max(shifts) - min(shifts) < 1e-5 and abs(sum(shifts) / len(shifts)) < 9e-5, shifts


def hklf4_lines(s, seed=2, scale=3000.0, sigma_rel=0.03, sigma_abs=2.0):
    """HKLF 4 lines of the structure: |F(h)|^2 of every index (the Friedel opposites apart), scaled and with noise as
    hs.hklf5 makes them."""
    import random
    fsq = hs.intensities(s, s.indices)
    rng = random.Random(seed)
    lines = []
    for h, f in zip(s.indices, fsq):
        value = f * scale / max(fsq)
        sigma = sigma_rel * abs(value) + sigma_abs
        lines.append(hs.hklf_line(h, value + rng.gauss(0, sigma), sigma))
    return lines + [hs.hklf_line((0, 0, 0), 0.0, 0.0)]


@pytest.mark.slow
@pytest.mark.parametrize("symbol,seed,cell,anomalous", [
    ("P -1", 5, (7.9, 6.4, 10.8, 88.0, 97.5, 91.0), False),
    ("P 21 21 21", 6, (7.9, 6.4, 10.8, 90.0, 90.0, 90.0), False),
    ("P 1 21 1", 7, CELL, True),
], ids=["P-1", "P212121", "P21 with f''"])
@pytest.mark.parametrize("ls", [0, 15])
def test_other_space_groups_agree_with_shelxl(tmp_path, symbol, seed, cell, anomalous, ls):
    s = synth(symbol, seed=seed, d_min=1.0, anomalous=anomalous, cell=cell)
    polar = symbol == "P 1 21 1" and ls > 0
    # a polar axis (P2(1): y): the whole structure moves along it as the origin-fixing row of each program leaves it, and
    # the su along it differ by the known amount (spec D-127, I-9): the coordinates and su along y differ, by no more than
    # POLAR_BOUNDS, and the shift is the same for every atom
    assert_agrees(tmp_path, hs.ins_for(s, ls=ls, basf=[0.3], lists=("LIST 4",)), lines_of(s, [LAW2], [0.3], seed=2), absolute=anomalous,
                  known=POLAR_BOUNDS if polar else ())
    if polar:
        assert_polar_axis_as_known(tmp_path / "compare")


@pytest.mark.slow
def test_the_polar_axis_of_hklf4_data_of_the_same_structure_differs_by_as_much(tmp_path):
    """The control of the polar axis above: the same structure and the same noise as HKLF 4 data (|F(h)|^2 of each index
    as a line), refined 15 cycles by both programs.  The shift of y and the su of y differ within the same limits."""
    s = synth("P 1 21 1", seed=7, d_min=1.0, anomalous=True, cell=CELL)
    ins = hs.ins_for(s, ls=15, hklf="HKLF 4", lists=("LIST 4",))
    result = compare.compare(ins, "\n".join(hklf4_lines(s)) + "\n", tmp_path / "compare", name="cmp", mem="2g")
    failures = [r for r in result.failures if not excused(r, POLAR_BOUNDS)]
    assert not failures, compare.format_comparison(result)
    assert any(r.item == "S4 y su" for r in result.failures)      # the difference is there (the control is not vacuous)
    assert_polar_axis_as_known(tmp_path / "compare")


@pytest.mark.slow
@pytest.mark.parametrize("ls", [0, 15])
def test_restraints_and_part_agree_with_shelxl(tmp_path, ls):
    """The restraints and the PART with free variables of the occupancies.  The atoms of the synthetic structure are
    not bonded (N3-O6 0.99 A and O6-N7 1.72 A are): the targets of a refinement are near the distances they have (5.44 A
    for N1-S4, 4.09 A for C2-S4), so that the 15 cycles converge; at L.S. 0 any target will do."""
    s = synth()
    lines = lines_of(s, [LAW2], [0.3], seed=1)
    restraints = {"dfix": ["DFIX 5.5 0.02 N1 S4", "DFIX 4.1 0.02 C2 S4"], "sadi": ["SADI 0.02 N5 O6 C2 S4"]}
    if not ls:
        restraints = {"dfix": ["DFIX 1.5 0.02 N1 S4", "DFIX 1.4 0.02 C2 N3"], "sadi": ["SADI 0.02 N1 S4 C2 N3"]}
    for name, extra in restraints.items():
        assert_agrees(tmp_path / name.replace(" ", "_"), hs.ins_for(s, ls=ls, basf=[0.3], extra_lines=extra, lists=("LIST 4",)), lines)
    # the others: DANG, FLAT (the nitrogen atoms are nearly in a plane)
    more = {"dang": ["DANG 5.4 0.04 N1 S4"], "flat": ["FLAT N1 N3 N5 N7"]}
    for name, extra in more.items():
        assert_agrees(tmp_path / name, hs.ins_for(s, ls=ls, basf=[0.3], extra_lines=extra, lists=("LIST 4",)), lines)
    # DELU, RIGU, SIMU and ISOR restrain anisotropic atoms that are bonded (or, for ISOR, any): ANIS before the atoms, and
    # the bonded N3 O6 N7 (DELU 3 restraints, RIGU 9, SIMU 12, ISOR 12 in shelxl's count).  (With the atoms isotropic, or
    # with atoms that are not bonded, they restrain nothing: the first form of this test compared none.)
    anisotropic = {"delu": ["DELU 0.01 0.01 N3 O6 N7"], "rigu": ["RIGU 0.004 0.004 N3 O6 N7"], "simu": ["SIMU 0.04 0.08 1.8 N3 O6 N7"],
                   "isor": ["ISOR 0.1 0.2 O6 N7"]}
    anisotropic["all four"] = [row for rows in list(anisotropic.values()) for row in rows]
    for name, extra in anisotropic.items():
        out = assert_agrees(tmp_path / ("anisotropic " + name).replace(" ", "_"),
                            hs.ins_for(s, ls=ls, basf=[0.3], extra_lines=["ANIS"] + extra, lists=("LIST 4",)), lines)
        # (the restraints are there: a count of shelxl's that is not 0)
        assert re.search(r"for\s+([1-9]\d*)\s+restraints", out["shelxl"][1]), name
    occupancy = "FVAR 1.0 0.6" if not ls else "FVAR 1.0 0.97 0.98"
    ins = hs.ins_for(s, ls=ls, basf=[0.3], lists=("LIST 4",)).replace("FVAR 1.0", occupancy)
    ins = ins.replace("N5 2 0.28961 0.14426 0.11779 11.00000 0.03", "PART 1\nN5 2 0.28961 0.14426 0.11779 21.00000 0.03")
    second = "-21.00000" if not ls else "31.00000"
    ins = ins.replace("O6 3 0.56026 0.68200 0.10306 11.00000 0.03", "PART 2\nO6 3 0.56026 0.68200 0.10306 %s 0.03\nPART 0" % second)
    assert_agrees(tmp_path / "part", ins, lines)


@pytest.mark.slow
@pytest.mark.parametrize("ls", [0, 15])
def test_restraint_targets_that_are_free_variables_or_negative_agree_with_shelxl(tmp_path, ls):
    """The target of DFIX and DANG as a free variable (21 is FVAR 2, 21.5 is 1.5 times it; FVAR 2 is refined by the
    target alone, or also as the occupancy of N5), one variable for three distances, two variables, and a negative target
    (the anti-bump DFIX: applied while the distance is shorter than the target; DANG takes the number as it is).  A negative
    target that is a free variable has no refined value (shelxl writes the su of the variable as 9.99999): policy refuses it."""
    s = synth()
    lines = lines_of(s, [LAW2], [0.3], seed=1)
    part = lambda ins, fvar: ins.replace("FVAR 1.0", fvar).replace(
        "N5 2 0.28961 0.14426 0.11779 11.00000 0.03", "PART 1\nN5 2 0.28961 0.14426 0.11779 21.00000 0.03\nPART 0")
    cases = {
        "free variable": (["DFIX 21 0.02 N1 S4"], "FVAR 1.0 5.5"),
        "1.5 times it": (["DFIX 21.5 0.02 N1 S4"], "FVAR 1.0 3.6"),
        "dang": (["DANG 21 0.04 N1 S4"], "FVAR 1.0 5.4"),
        "bonded": (["DFIX 21 0.02 N3 O6"], "FVAR 1.0 0.99"),
        "three distances": (["DFIX 21 0.02 N1 N5 N1 N7 N5 N7"], "FVAR 1.0 2.73"),
        "two variables": (["DFIX 21 0.02 N1 S4", "DFIX 31 0.02 C2 S4"], "FVAR 1.0 5.5 4.1"),
        "occupancy": (["DFIX 24.2 0.02 C2 S4"], "FVAR 1.0 0.97"),
        "negative active": (["DFIX -2.1 0.02 N3 N7"], "FVAR 1.0"),
        "negative inactive": (["DFIX -2.0 0.02 N3 N7"], "FVAR 1.0"),
        "negative far": (["DFIX -5.6 0.02 N1 S4"], "FVAR 1.0"),
        "negative dang": (["DANG -5.5 0.04 N1 S4"], "FVAR 1.0"),
        "negative dang free variable": (["DANG -21 0.04 N1 S4"], "FVAR 1.0 5.6"),
    }
    for name, (extra, fvar) in cases.items():
        ins = hs.ins_for(s, ls=ls, basf=[0.3], extra_lines=extra, lists=("LIST 4",))
        ins = part(ins, fvar) if name == "occupancy" else ins.replace("FVAR 1.0", fvar)
        try:
            assert_agrees(tmp_path / name.replace(" ", "_"), ins, lines)
        except AssertionError as error:
            raise AssertionError("%s: %s" % (name, str(error)[:1500])) from None


@pytest.mark.slow
@pytest.mark.parametrize("anisotropic", [False, True], ids=["isotropic", "anisotropic"])
def test_damp_agrees_with_shelxl_up_to_the_known_difference_of_the_su(tmp_path, anisotropic):
    """DAMP as the default written (0.7 15), `DAMP 1 5` and `DAMP 0 15` agree in everything; `DAMP 5` and `DAMP 5 0.5` agree
    except the su of the U of the heavy atom S4 (0.00102 against shelxl's 0.00100, 1.8 %: limited to 3e-5).  The same
    difference is in HKLF 4 data of the same structure (1.5 % with `DAMP 5 0.5`, 17 % with `DAMP 100 15`): it is not
    HKLF 5's (the findings, `T-1a, second fix`, section 3)."""
    s = synth()
    lines = lines_of(s, [LAW2], [0.3], seed=1)
    forms = {"default written": ("DAMP 0.7 15", {}), "1 5": ("DAMP 1 5", {}), "0 15": ("DAMP 0 15", {}),
             "5": ("DAMP 5", {r"^S4 U su$": 3e-5}), "5 0.5": ("DAMP 5 0.5", {r"^S4 U su$": 3e-5})}
    for name, (damp, known) in forms.items():
        ins = hs.ins_for(s, ls=15, basf=[0.3], extra_lines=(["ANIS"] if anisotropic else []) + [damp], lists=("LIST 4",))
        assert_agrees(tmp_path / name.replace(" ", "_"), ins, lines, known=known)
    # with restraints, and at L.S. 0 (where it changes nothing the table shows)
    ins = hs.ins_for(s, ls=15, basf=[0.3], extra_lines=["DAMP 1 5", "DFIX 5.5 0.02 N1 S4", "SADI 0.02 N5 O6 C2 S4"], lists=("LIST 4",))
    assert_agrees(tmp_path / "restraints", ins, lines)
    assert_agrees(tmp_path / "ls0", hs.ins_for(s, ls=0, basf=[0.3], extra_lines=["DAMP 5 0.5"], lists=("LIST 4",)), lines)


@pytest.mark.slow
@pytest.mark.parametrize("basf,domains", [([-0.2], 2), ([0.0], 2), ([0.8], 2), ([1.1], 2), ([-0.1, 0.4], 3), ([0.9, 0.2], 3), ([0.5, 0.6], 3)],
                         ids=["-0.2", "0", "0.8", "1.1", "-0.1 0.4", "0.9 0.2", "0.5 0.6"])
def test_the_starting_values_of_basf_that_policy_takes_agree_with_shelxl(tmp_path, basf, domains):
    """BASF starting at values away from the 0.3 and 0.2 of the data (policy takes -0.2 to 1.1, their sum up to 1.1): shelxl and
    takanawa reach the same BASF and su.  From -0.5 and from 1.2 shelxl's own refinement diverges (FVAR NaN)."""
    s = synth()
    laws, fractions = ([LAW2], [0.3]) if domains == 2 else ([LAW2, LAW3], [0.3, 0.2])
    assert_agrees(tmp_path, hs.ins_for(s, ls=15, basf=basf, lists=("LIST 4",)), lines_of(s, laws, fractions, seed=2))


# ---- the COD structures (slow) -------------------------------------------------------------------------------------------------

# the structures of the adjustment (the rules were looked at with them) and the ones that were not (the check)
ADJUSTMENT = ["2023298", "2023216", "2023092", "2023413", "2023253", "2023283"]
CHECK = ["2023215", "2023222", "2022754", "2022786"]
# the structures with restraints and PART (L.S. 15 only: with the restraints of their own the L.S. 0 of the others is not
# different): DFIX ISOR SIMU PART (2023091), SADI (2023094).  2023362 (SADI SIMU PART: `BAD AFIX 13 CONNECTIVITY OR PART
# NUMBERS`) and 2023490 (DFIX PART with BIND, FREE: takanawa stops at CONN/BIND/FREE with riding groups) are refused by
# takanawa in the checks that have nothing to do with HKLF 5 (the findings, `T-1a, second part`)
RESTRAINED = ["2023091", "2023094"]
# shelxl and takanawa differ in the last digit of a printed riding hydrogen coordinate that is on the border (0.2130350 is
# printed 0.21304 by one and 0.21303 by the other: a rounding of the display, spec §2); and the TEMP 19.85 of 2023283
# is printed 19.8 by shelxl and 19.9 by takanawa (a rounding of the display, unrelated to HKLF 5).  The difference of the
# two H atoms' y is 0.000005 (the fifth decimal of 0.2130350 and 0.3150850); limited to one unit of the .res's digit, 1e-5
KNOWN_ROWS = {"2023413": {r"^H(4|7A) y$": 1e-5}}
# L.S. 15: R1(Fo>4sig) of 2023092 is 0.0674288 in takanawa and shelxl prints 0.0675 (the printing has the fourth decimal: a
# difference of one unit, 1e-4, and shelxl's own value is not below 0.06745, which is 0.00002 above takanawa's: the findings,
# `T-1a, second fix`, section 5).  Limited to one unit in the line `final R1` too (the counts and the R1 of all the data are equal)
KNOWN_ROWS_15 = {"2023092": {r"^R1\(Fo>4sig\)$": 1.1e-4}}
KNOWN_FORMAT = {"2023283": ["X-H distances (name.lst)"]}
# L.S. 15 of 2023253 takes takanawa 18.4 s against shelxl's 4.7 s (`-t1`, the findings, `T-1a, second part`, section 8): the time
# fields have another width
KNOWN_FORMAT_15 = {"2023253": ["frame time lines (layout)", "time profile (layout)"]}
KNOWN_CHECK_15 = {"2023092": {"final R1": 1.1e-4}}
# the .fcf: COD 2023092 has strong reflections (sigma is 0.15 % of Fo^2 at 5e4) and its two refinements after 15 cycles differ by up to
# 0.05 su (BASF, the scale: the R1(Fo>4sig) of D-132 (f) is the same difference): Fo'^2 (LIST 6) differs by 1e-4 of its value, which is
# 0.142 sigma at most (seen; the limit 0.15), Fc^2 of LIST 4 by 0.054 sigma (limit 0.06).  COD 2023094: the angle gamma 90.6565 of the CELL
# is printed 90.657 by shelxl and 90.656 by takanawa (a rounding of the display at the half, spec §2; the same as for HKLF 4)
KNOWN_FCF = {"2023094": {"cell": 0.001}}
KNOWN_FCF_15 = {"2023092": {"fc2": 0.06, "fo2": 0.15}}
# 2023253: wR2 and GooF are 0.7 % above shelxl's (0.0610 against 0.0606, 0.885 against 0.879) with OMIT -3 (328 of the
# 63949 measurements are below -sigma and clipped); without clipping (OMIT 0) they agree, and shelxl's own .fcf does not
# reproduce its wR2 with the usual formula (findings, T-1a, first part, section 'what was not found out').  Recorded and allowed in
# the comparison by spec D-131 (4); the second round (L.S. 15) looks at it again.  The table of the most disagreeable
# reflections is not compared for this input (`table=False` below) for the same reason: its rows are the same
# reflections with the same Fo^2 and Fc^2 (to 0.01), but Error/esd = sqrt(wD^2/<wD^2>) is 0.6 % smaller in takanawa's
# table in every row (21.78 against 21.65, 16.79 against 16.69, ...), the factor of the wR2 and GooF difference, as
# <wD^2> is the average over all the reflections, the sum that wR2 and GooF are made of
# (findings, T-1a fix, section 4)
# The size is limited to 1 % of shelxl's value (0.7 % seen at L.S. 0 and 15: wR2 0.0004, GooF 0.006)
KNOWN_STATISTICS = {"2023253": {r"^wR2$": "1%", r"^GooF$": "1%", r"^Restrained GooF$": "1%"}}
KNOWN_CHECK = {"2023253": {"cycle wR2": "1%", "cycle GooF": "1%", "final wR2": "1%"}}


@pytest.mark.slow
@pytest.mark.parametrize("ls", [0, 15])
@pytest.mark.parametrize("name", ADJUSTMENT + CHECK + RESTRAINED)
def test_cod_hklf5_agrees_with_shelxl(tmp_path, name, ls):
    """The final .res of the deposit, with L.S. 0 or 15 (FVAR is the deposit's: the osf of the input is not estimated)."""
    if ls == 0 and name in RESTRAINED:
        pytest.skip("the structures with restraints are compared at L.S. 15")
    deposit = cifref.read_deposit(COD / (name + ".cif"))
    ins = shelxl.edited(deposit.res_text, drop={"ACTA"}, ls_cycles=ls)
    known = {**KNOWN_ROWS.get(name, {}), **KNOWN_STATISTICS.get(name, {}), **(KNOWN_ROWS_15.get(name, {}) if ls else {})}
    out = assert_agrees(tmp_path, ins, deposit.hkl_text.rstrip("\n").split("\n"), name=name, osf=False, known=known,
                        known_format=KNOWN_FORMAT.get(name, []) + (KNOWN_FORMAT_15.get(name, []) if ls else []),
                        known_check={**KNOWN_CHECK.get(name, {}), **(KNOWN_CHECK_15.get(name, {}) if ls else {})},
                        table=name != "2023253", known_fcf={**KNOWN_FCF.get(name, {}), **(KNOWN_FCF_15.get(name, {}) if ls else {})})
    assert out["shelxl"][1]
