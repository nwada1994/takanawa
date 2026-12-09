"""Peak-by-peak accounting of the D-109 rule (docs/findings/qpeaks-near-atoms.md sections 2.11, 2.14, 2.16, 2.17).

The rule leaves out of the Q list the peaks within d^2 < 0.3 A^2 of an atom in a cell whose largest angle is 110 degrees
or more (fourier.min_atom_distance_sq); the rule before it was d^2 < 0.1 A^2 in every cell.  For a shelxl list and
two takanawa lists of the same map, one made with the old rule (`rule("old")`) and one with D-109, `account` says,
peak by peak:

- removed, correctly: a peak of the old list that had no partner in shelxl's list and is not in the D-109 list;
- removed, wrongly (newly lost): a peak of shelxl's list that had a partner in the old list and has none in the D-109
  list (shelxl lists it, D-109 leaves it out or another peak takes its place at another position);
- gained: a peak of shelxl's list without a partner in the old list that has one in the D-109 list;
- entered without a partner: a peak of the D-109 list that is not in the old list (the list shifted up) and has no
  partner in shelxl's list;
- unchanged: the other peaks of the old list.

    PYTHONPATH=src env/bin/python scripts/dev/probe_qpeaks_near_atoms_account.py --corpus
        the 107 shelxl listings of out/qpeaks-centric/omit-corpus.json (read only, in the main working tree):
        the map made from each shelxl .fcf on the grid it printed, for the runs with a cell angle of 110 degrees or more
"""
from __future__ import annotations

import contextlib
import json
import re
import sys
from collections import defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
CORPUS = Path(str(Path.home()) + "/claude/takanawa/out/qpeaks-centric/omit-corpus.json")   # read only (out/ of the main tree)


@contextlib.contextmanager
def rule(name):
    """The rule in force inside the block: "old" (d^2 < 0.1 in every cell) or "d109" (the product)."""
    from takanawa import fourier
    keep = fourier.OBTUSE_ANGLE
    if name == "old":
        fourier.OBTUSE_ANGLE = 1e9
    elif name != "d109":
        raise ValueError(name)
    try:
        yield
    finally:
        fourier.OBTUSE_ANGLE = keep


def same_peak(p, q, xs):
    from takanawa import fourier
    return (abs(p.occupancy - q.occupancy) <= 1e-4 and abs(p.height - q.height) <= 0.0051
            and fourier.image_distances(p.frac, [q.frac], xs.space_group(), xs.unit_cell())[0] <= 0.01)


def where(p, xs):
    """(distance to the nearest atom in A, its label) of the peak p."""
    from takanawa import fourier
    return fourier.nearest_atom(p.frac, xs)


def account(qs, old, new, xs, count):
    """The accounting (see the module docstring) of the lists `old` and `new` of takanawa against shelxl's `qs`,
    the first `count` of each, as a dict."""
    from takanawa.dev import fourier_check as fc
    ro = fc.compare_peak_lists(qs, old, xs, count=count)
    rn = fc.compare_peak_lists(qs, new, xs, count=count)
    o_pairs, n_pairs = dict(ro.pairs), dict(rn.pairs)               # shelxl index -> takanawa index
    removed = [j for j, p in enumerate(ro.takanawa) if not any(same_peak(p, q, xs) for q in rn.takanawa)]
    partner_of_old = {j: i for i, j in ro.pairs}
    good = [j for j in removed if j not in partner_of_old]
    lost = sorted(set(o_pairs) - set(n_pairs))
    gained = sorted(set(n_pairs) - set(o_pairs))
    entered = [j for j, p in enumerate(rn.takanawa) if not any(same_peak(p, q, xs) for q in ro.takanawa)]
    entered_unpaired = [j for j in entered if j not in {j2 for _, j2 in rn.pairs}]

    def row(p, rank):
        d, atom = where(p, xs)
        return dict(rank=rank, height=p.height, distance=round(d, 3), atom=atom)

    return dict(
        n=len(ro.shelxl), paired_old=len(ro.pairs), paired_new=len(rn.pairs),
        removed_correctly=[row(ro.takanawa[j], j + 1) for j in good],
        removed_with_partner=[row(ro.takanawa[j], j + 1) for j in removed if j in partner_of_old],
        lost=[row(ro.shelxl[i], i + 1) for i in lost],
        gained=[row(ro.shelxl[i], i + 1) for i in gained],
        entered=len(entered), entered_unpaired=[row(rn.takanawa[j], j + 1) for j in entered_unpaired],
        left_shelxl=[row(rn.shelxl[i], i + 1) for i in rn.only_shelxl],         # without a partner after D-109
        left_takanawa=[row(rn.takanawa[j], j + 1) for j in rn.only_takanawa],
        unchanged=len(ro.takanawa) - len(removed))


def describe(a):
    fmt = lambda rows: ", ".join("#%d %.2f e/A^3 %.3f A from %s" % (r["rank"], r["height"], r["distance"], r["atom"])
                                 for r in rows) or "-"
    return ("%d -> %d of %d paired | removed correctly %d [%s] | newly lost %d [%s] | gained %d [%s] | "
            "entered without partner %d [%s] | unchanged %d | without partner after D-109: shelxl [%s], takanawa [%s]"
            % (a["paired_old"], a["paired_new"], a["n"], len(a["removed_correctly"]), fmt(a["removed_correctly"]),
               len(a["lost"]), fmt(a["lost"]), len(a["gained"]), fmt(a["gained"]), len(a["entered_unpaired"]),
               fmt(a["entered_unpaired"]), a["unchanged"], fmt(a["left_shelxl"]), fmt(a["left_takanawa"])))


def corpus():
    """The runs of the omit corpus with a cell angle of 110 degrees or more: the map of shelxl's own .fcf on its grid."""
    from takanawa import fourier
    from takanawa.dev import fourier_check as fc
    from takanawa.shelx import build
    rows = json.load(open(CORPUS))
    srcs = sorted({r["src"] for r in rows})
    total = defaultdict(int)
    by_structure = defaultdict(lambda: defaultdict(int))
    result = []
    for src in srcs:
        stem = Path(src).with_suffix("")
        res = stem.with_suffix(".res").read_text(encoding="latin-1")
        cell = re.search(r"^CELL\s+(\S+)\s+(\S+)\s+(\S+)\s+(\S+)\s+(\S+)\s+(\S+)\s+(\S+)", res, re.M)
        angle = max(float(x) for x in cell.groups()[4:])
        if angle < fourier.OBTUSE_ANGLE:
            total["runs below 110"] += 1
            continue
        lst = Path(src).read_text(encoding="latin-1")
        xs = fourier.output_structure(build.build(res))
        ms = fc.FcfMap(stem.with_suffix(".fcf").read_text(encoding="latin-1"), xs, fc.printed_grid(lst),
                       fc.operators_of(res))
        qs = fc.q_lines(res)
        with rule("old"):
            old = ms.peaks(len(qs) + 20)
        with rule("d109"):
            new = ms.peaks(len(qs) + 20)
        a = account(qs, old, new, xs, len(qs))
        name = "%.2f %s %s" % (angle, str(xs.space_group_info()).replace(" ", ""), src.split("takanawa/out/")[-1][:70])
        print(name, "|", describe(a), flush=True)
        result.append(dict(run=name, **a))
        key = "%.2f %s" % (angle, str(xs.space_group_info()).replace(" ", ""))
        for t in (total, by_structure[key]):
            t["runs"] += 1
            t["better"] += a["paired_new"] > a["paired_old"]
            t["same"] += a["paired_new"] == a["paired_old"]
            t["worse"] += a["paired_new"] < a["paired_old"]
            t["removed correctly"] += len(a["removed_correctly"])
            t["newly lost"] += len(a["lost"])
            t["gained"] += len(a["gained"])
            t["entered without partner"] += len(a["entered_unpaired"])
    print("total:", dict(total))
    for key, t in by_structure.items():
        print(key, dict(t))
    Path("out/qpeaks-2").mkdir(parents=True, exist_ok=True)
    Path("out/qpeaks-2/account-corpus.json").write_text(json.dumps(result, indent=1))


if __name__ == "__main__":
    if "--corpus" in sys.argv:
        corpus()
