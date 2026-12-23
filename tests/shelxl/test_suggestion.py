"""The WGHT takanawa suggests against the one shelxl suggests (spec §2, §8.5).

Slow (three minutes or so) and only where shelxl is installed:

    env/bin/python -m pytest -m slow tests/shelxl/test_suggestion.py

The criterion (D-31) is one step of the last grid of takanawa's search, in a
and in b; the same four decimals remain the goal.  takanawa follows shelxl's
search step by step (docs/findings/wght-suggestion.md), but when the search
stops is not fully known (on some structures shelxl evaluates one more grid,
and with a = 0 on the lower edge it ends elsewhere), and which point of the
last grid wins can turn on differences in Fc^2 of 1e-5 (spec I-1) or on one
reflection that falls into the next Fc group.

Two inputs per structure: the WGHT of the deposited .res (the previous
suggestion, where shelxl is close to standing still), and the default WGHT
0.1 (a first run: shelxl takes its scale factor for that WGHT, so its
suggestion differs from the one a second run would give).  The last five
structures of tests/data/cod/README.md were not used to work out the search.
"""

from pathlib import Path

import pytest

from takanawa import job, weighting
from takanawa.dev import cifref, compare, shelxl

import probe

DATA = Path(__file__).parents[1] / "data" / "cod"
CIFS = sorted(DATA.glob("*.cif"))

pytestmark = [
    pytest.mark.shelxl,
    pytest.mark.slow,
    pytest.mark.skipif(shelxl.find() is None, reason="shelxl not installed"),
]

# (name, input) -> why the four decimals differ; the rest must agree exactly.
KNOWN = {
    ("1571068", "previous"): "Fc^2 differs by 0.4% (I-1): a 0.0429, shelxl 0.0427",
    ("2023085", "previous"): "last grid step of b (shelxl's fcf gives 2.0477)",
    ("2023249", "previous"): "a one step lower; shelxl's own fcf also misses (grid choice)",
    ("2243923", "previous"): "last grid step of b (shelxl's fcf gives 7.7116)",
    ("2243994", "previous"): "Fc^2 differs by 0.4% (I-1)",
    ("2244034", "previous"): "Fc^2 differs by 0.06% (I-9, polar P1)",
    ("2244157", "previous"): "last grid step of b (9.4652, shelxl 9.4655)",
    ("1566848", "previous"): "shelxl evaluates one more grid (b step 0.0032) before it stops",
    ("1567881", "previous"): "shelxl evaluates one more grid before it stops",
    ("1570811", "previous"): "last grid step of b (31.6959, shelxl 31.6961)",
    ("2023204", "previous"): "a = 0 on the lower edge: shelxl ends elsewhere (b 3.0575, 3.0535)",
}
KNOWN_DEFAULT = {
    ("2023249", "default"): "last grid step of b (shelxl's fcf gives 1.1026)",
    ("2243923", "default"): "last grid step of a and b",
    ("2243994", "default"): "Fc^2 differs by 0.4% (I-1); shelxl's fcf gives (0.0499, 0.0630)",
    ("2244034", "default"): "Fc^2 differs by 0.06% (I-9, polar P1); a 0.0665, shelxl 0.0664",
    ("2244157", "default"): "last grid step of b (8.3507, shelxl 8.3509)",
    ("1567881", "default"): "shelxl evaluates one more grid (b step 0.0013) before it stops",
    ("1570811", "default"): "last grid step of b (12.3453, shelxl 12.3454)",
    ("2023204", "default"): "last grid step of b (3.0505, shelxl 3.0508)",
}
if shelxl.x86():
    # b of the suggestion for 1569783 from the default WGHT: the arm64 SHELXL has 0.2003 as takanawa has; the x86_64 one stops on the grid point
    # before, 0.1941 (the last step of b is 0.0062)
    KNOWN_DEFAULT[("1569783", "default")] = "last grid step of b (0.2003, the x86_64 SHELXL 0.1941)"
# Where even one step of the last grid is not met, and why.
BEYOND_A_STEP = {
    ("1571068", "previous"): "I-1: Fc^2 differs by 0.4% (a 0.0429, shelxl 0.0427)",
    ("2023204", "previous"): "a = 0 on the lower edge: the last steps are tiny, "
                             "shelxl's b is 0.004 away",
    ("2243923", "default"): "a 0.0381, shelxl 0.0382; the last step of a is 2e-5",
    ("2243994", "default"): "I-1: Fc^2 differs by 0.4%; a dominates and b is flat "
                            "along the valley (shelxl's own fcf gives shelxl's 0.0630)",
}


@pytest.fixture(scope="module")
def suggestions(tmp_path_factory):
    """(shelxl's (a, b), takanawa's (a, b), the steps of takanawa's last grid)"""
    cache = {}

    def get(name, ins, hkl):
        if name not in cache:
            d = tmp_path_factory.mktemp(name)
            compare.compare(ins, hkl, d, name=name, mem="2g")
            res = {p: shelxl.read_suggestion((d / p / (name + ".res")).read_text(encoding="latin-1"))
                   for p in ("shelxl", "takanawa")}
            assert None not in res.values(), res
            # the same refinement again, for the steps of its search
            tk = job.refine_files(d / "takanawa" / (name + ".ins"),
                                  res_path=d / "takanawa" / "again.res")
            assert weighting.suggest_for(tk.refinement) == res["takanawa"]
            cache[name] = (res["shelxl"], res["takanawa"], weighting.steps_for(tk.refinement))
        return cache[name]
    return get


def inputs(name, wght):
    if name == "probe":
        ins = probe.ins_text(ls_cycles=10)
        hkl = probe.hkl_text(ins)
    else:
        d = cifref.read_deposit(DATA / (name + ".cif"))
        ins = shelxl.edited(d.res_text, drop={"ACTA"}, ls_cycles=10)
        hkl = d.hkl_text
    if wght == "default":
        ins = "\n".join("WGHT 0.1" if line.startswith("WGHT") else line
                        for line in ins.split("\n"))
    return ins, hkl


NAMES = ["probe"] + [c.stem for c in CIFS]
CASES = [(n, w) for w in ("previous", "default") for n in NAMES]


@pytest.fixture(params=CASES, ids=["%s-%s" % c for c in CASES])
def pair(request, suggestions):
    name, wght = request.param
    ins, hkl = inputs(name, wght)
    key = name if wght == "previous" else name + "_default"
    return name, wght, suggestions(key, ins, hkl)


def test_suggestion_is_within_a_step_of_the_last_grid(pair):
    name, wght, ((sa, sb), (ta, tb), (a_step, b_step)) = pair
    print("%s %s: shelxl (%.4f, %.4f) takanawa (%.4f, %.4f) last steps %.2e %.2e"
          % (name, wght, sa, sb, ta, tb, a_step, b_step))
    beyond = BEYOND_A_STEP.get((name, wght))
    if beyond and not (abs(ta - sa) <= a_step + 5e-5 and abs(tb - sb) <= b_step + 5e-5):
        pytest.xfail(beyond)
    # the printed values are rounded to 0.0001
    assert abs(ta - sa) <= a_step + 5e-5
    assert abs(tb - sb) <= b_step + 5e-5
    if sa == 0 and sb != 0:
        assert ta == 0
    if sb == 0:
        assert tb == 0


def test_suggestion_is_the_same_four_decimals(pair):
    name, wght, (shelxl_wght, takanawa_wght, _) = pair
    known = (KNOWN if wght == "previous" else KNOWN_DEFAULT).get((name, wght))
    if known and takanawa_wght != shelxl_wght:
        pytest.xfail(known)
    assert takanawa_wght == shelxl_wght
