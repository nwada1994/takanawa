"""Probes of ABIN with HKLF 5 data against shelxl (issue #9, docs/findings/hklf5-abin-twst.md, `ABIN and HKLF 5`).

Each `exp_*` runs shelxl (through takanawa.dev.shelxl, one run at a time) and takanawa on the inputs of tests/shelxl/test_abin_hklf5.py
with a change, and prints what the two write.  The directories are under out/abin5/ (outside git):

    PYTHONPATH=src env/bin/python scripts/dev/probe_abin_hklf5.py exp_missing

`exp_missing`: the lines of name.fab that the classes of the components of the groups need (which lines of the data ask for a class,
what shelxl writes when a class is not there, the count and the names).
`exp_duplicates`: a class that name.fab has twice, the wrong line first or last, for the index of a component.
`exp_missing_lines`, `exp_missing_filtered`: which lines are named, in what order, with the twin component, which groups are not asked for.
`exp_absent`: a line of name.fab for a class that is systematically absent, with a value that is not 0.
`exp_rows`: B is not 0 in a group with a centre, lines at r and -r of one class.
`exp_cod`: a COD structure whose part is in name.fab.
"""

from __future__ import annotations

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(ROOT / "src"), str(ROOT / "tests" / "shelxl"), str(ROOT / "scripts" / "dev")]

import numpy as np                                            # noqa: E402

import test_abin as ta                                        # noqa: E402
import test_abin_hklf5 as T                                   # noqa: E402
from takanawa import reflections                              # noqa: E402

OUT = ROOT / "out" / "abin5"
hs = T.hs


def structure_of(form):
    f = T.FORMS[form]
    return hs.structure(f["symbol"], seed=f["seed"], d_min=1.0, cell=f["cell"], anomalous=f["anomalous"])


def read_lines(lines):
    """[(h, batch)] of the data lines (not the terminating one)."""
    return [((int(l[0:4]), int(l[4:8]), int(l[8:12])), int(l[28:32])) for l in lines if l[:12].split() != ["0", "0", "0"]]


def klass(s, h):
    return reflections.representative(tuple(h), s.xs.space_group(), friedel=not s.anomalous or s.xs.space_group().is_centric())


def show(name, out):
    """The stars and the lines about missing classes of shelxl and takanawa, and whether they are the same."""
    a, b = ta.stars_and_lines(out["shelxl"][0]), ta.stars_and_lines(out["takanawa"][0])
    c, d = ta.stars_and_lines(out["shelxl"][1]), ta.stars_and_lines(out["takanawa"][1])
    print("==", name, "| terminal same:", a == b, "| name.lst same:", c == d)
    for who, rows in (("shelxl", a), ("takanawa", b)):
        print("  ", who, len(rows), rows[:3], "...", rows[-2:] if len(rows) > 3 else "")
    return a == b and c == d


def run(name, ins, lines, fab):
    return ta.run_both(OUT / name, ins, lines, fab)


def drop_classes(fab, s, classes):
    """name.fab without the lines of the classes."""
    rows = fab.splitlines()[:-1]
    keep = [r for r in rows if klass(s, tuple(int(v) for v in r.split()[:3])) not in classes]
    return "\n".join(keep) + "\n   0   0   0    0.00    0.00\n", len(rows) - len(keep)


def exp_missing(form="P2(1)/c"):
    s = structure_of(form)
    ins, lines, fab = T.case(form, ls=0, noise=0.0, lists=("LIST 4",))
    data = read_lines(lines)
    observation = {klass(s, h) for h, b in data if b > 0}
    component = {klass(s, h) for h, b in data if b < 0}
    only_component = sorted(component - observation, key=lambda h: (h[2], h[1], h[0]))
    only_observation = observation - component
    print("classes: observations %d, components %d, components only %d, observations only %d"
          % (len(observation), len(component), len(only_component), len(only_observation)))
    for name, gone in (("one component class", set(only_component[:1])), ("three component classes", set(only_component[:3])),
                       ("all component-only classes", set(only_component)), ("one observation class", set(sorted(only_observation)[:1])),
                       ("a class of both", set(sorted(observation & component)[:1]))):
        short, n = drop_classes(fab, s, gone)
        print(name, "- lines removed", n, "classes", len(gone))
        show(name, run(name.replace(" ", "_"), ins, lines, short))


def exp_duplicates(form="P2(1)/c"):
    """The last line of a class wins in HKLF 4; the same for the index of a component."""
    s = structure_of(form)
    ins, lines, fab = T.case(form, ls=0, noise=0.0, lists=("LIST 4",))
    data = read_lines(lines)
    rows = fab.splitlines()[:-1]
    components = {tuple(h) for h, b in data if b < 0}
    observations = {tuple(h) for h, b in data if b > 0}
    target = next(r for r in rows if tuple(int(v) for v in r.split()[:3]) in components - observations)
    wrong = "%4d%4d%4d%10.4f%10.4f" % (*[int(v) for v in target.split()[:3]], 300.0, 0.0)
    for name, order in (("wrong line first", [wrong, target]), ("wrong line last", [target, wrong])):
        body = [r for r in rows if r != target]
        text = "\n".join(body + order) + "\n   0   0   0    0.00    0.00\n"
        show(name, run(name.replace(" ", "_"), ins, lines, text))


def special_groups(form="P2(1)/c", n=200):
    """(structure, ordinary groups, indices that no ordinary group uses): groups [(component index, -2), (observation index, 1)] of
    LAW2 for the first `n` indices, and the later indices that neither they nor their images by the law are in (by class)."""
    s = structure_of(form)
    law = T.LAW2
    groups = [[(hs.apply_law(law, h), -2), (h, 1)] for h in s.indices[:n]]
    used = {klass(s, h) for g in groups for h, _ in g}
    spare = [h for h in s.indices[n:] if klass(s, h) not in used and klass(s, hs.apply_law(law, h)) not in used]
    return s, groups, spare


def equivalents_of(s, h):
    """The indices of the class of h (the group's operations and the Friedel opposite), the one written first."""
    from cctbx import miller
    members = {tuple(int(v) for v in e.h()) for e in miller.sym_equiv_indices(s.xs.space_group(), tuple(h)).indices()}
    return sorted(members | {tuple(-v for v in m) for m in members})


def exp_missing_lines(form="P2(1)/c"):
    """What shelxl counts and names when the class of an index written on lines is not in name.fab: the same class on two lines, written
    alike or as two equivalents, as component 2 and 3, as a component and as an observation; the order of the names."""
    s, base, spare = special_groups(form)
    scale_of = lambda b: {1: 0.7, 2: 0.2, 3: 0.1}[abs(b)]
    t1, t2 = spare[0], spare[1]
    e1 = equivalents_of(s, t1)
    other = [h for h in s.indices[:200]]
    cases = {
        "one line": [[(t1, -2), (other[0], 1)]],
        "two lines alike": [[(t1, -2), (other[1], 1)], [(t1, -2), (other[2], 1)]],
        "two lines, two equivalents": [[(e1[0], -2), (other[1], 1)], [(e1[-1], -2), (other[2], 1)]],
        "component 2 and component 3": [[(t1, -2), (other[1], 1)], [(t1, -3), (other[2], 1)]],
        "as a component and an observation": [[(t1, -2), (other[1], 1)], [(e1[-1], 1)]],
        "two observations": [[(e1[0], 1)], [(e1[-1], 1)]],
        "two classes, later one first": [[(t2, -2), (other[1], 1)], [(t1, -2), (other[2], 1)]],
        "two classes, the order of the file": [[(t1, -2), (other[1], 1)], [(t2, -2), (other[2], 1)]],
    }
    for name, extra in cases.items():
        groups = base + extra
        lines = hs.raw_lines(s, groups, scale_of, noise=0.0, scale=3000.0)
        basf = "BASF 0.2 0.1" if any(abs(b) == 3 for g in groups for _, b in g) else "BASF 0.3"
        ins = hs.subset_ins(s, [0, 1, 2, 3, 4], ls=0, hklf="HKLF 5", extra_lines=["ABIN", basf], fvar="1.0", lists=("LIST 4",))
        indices = sorted({h for g in groups for h, _ in g})
        _, omitted = hs.partial_factors(s, [0, 1, 2, 3, 4], indices)
        rows = [(h, f) for h, f in zip(indices, omitted) if klass(s, h) not in {klass(s, t1), klass(s, t2)}]
        fab = hs.fab_text([h for h, _ in rows], [f for _, f in rows], "3I4-2F10.4")
        print(name, "| lines of the class of t1:", [(h, b) for g in groups for h, b in g if klass(s, h) == klass(s, t1)],
              "| t2:", [(h, b) for g in groups for h, b in g if klass(s, h) == klass(s, t2)])
        show(name, run("lines_" + name.replace(" ", "_").replace(",", ""), ins, lines, fab))


def fab_without(s, groups, drop_indices, form_atoms=(0, 1, 2, 3, 4)):
    """name.fab with a line for every index of the groups but the classes of `drop_indices`."""
    indices = sorted({h for g in groups for h, _ in g})
    _, omitted = hs.partial_factors(s, list(form_atoms), indices)
    gone = {klass(s, h) for h in drop_indices}
    rows = [(h, f) for h, f in zip(indices, omitted) if klass(s, h) not in gone]
    return hs.fab_text([h for h, _ in rows], [f for _, f in rows], "3I4-2F10.4")


def run_groups(name, s, groups, drop, extra=(), basf="0.3", terminal_only=False):
    scale_of = lambda b: {1: 0.7, 2: 0.3}[abs(b)]
    lines = hs.raw_lines(s, groups, scale_of, noise=0.0, scale=3000.0)
    ins = hs.subset_ins(s, [0, 1, 2, 3, 4], ls=0, hklf="HKLF 5", extra_lines=["ABIN", "BASF " + basf, *extra], fvar="1.0", lists=("LIST 4",))
    fab = fab_without(s, groups, drop)
    return show(name, run("filtered_" + name.replace(" ", "_").replace(",", "").replace("(", "").replace(")", ""), ins, lines, fab))


def exp_missing_filtered(form="P2(1)/c"):
    run_groups("observation of batch 2", *special_groups()[:1], special_groups()[1] + [[(special_groups()[2][0], 2)]], [special_groups()[2][0]])
    many = special_groups()[2][:30]
    run_groups("30 component lines", special_groups()[0], special_groups()[1] + [[(h, -2), (special_groups()[0].indices[i], 1)] for i, h in enumerate(many)], many)
    _exp_missing_filtered(form)


def _exp_missing_filtered(form):
    """Which lines count for the classes name.fab must have: an observation of batch 2, more than 20 lines, lines of groups that SHEL or
    OMIT h k l or systematic absence drop, a systematically absent line of a group that is kept."""
    s, base, spare = special_groups(form)
    uc = s.xs.unit_cell()
    other = list(s.indices[:200])
    # the groups that SHEL drops: the observation is beyond the resolution, and its component is inside; the group that comes after it
    # is kept (its observation is inside) and takes the component that the dropped one left
    inside = [h for h in other if uc.d(tuple(h)) > 1.5][:4]
    far = [h for h in spare if uc.d(tuple(h)) < 1.3]
    near = [h for h in spare if uc.d(tuple(h)) > 1.3]
    o, c = far[:2], near[:2]
    groups = base + [[(c[0], -2), (o[0], 1)], [(inside[0], -2), (inside[1], 1)]]
    run_groups("SHEL drops a group, its component's class is missing", s, groups, [c[0]], extra=["SHEL 20 1.3"])
    run_groups("SHEL drops a group, its observation's class is missing", s, groups, [o[0]], extra=["SHEL 20 1.3"])
    # the same with the component beyond the limit and the observation inside (the component alone is left out)
    groups = base + [[(o[0], -2), (c[0], 1)], [(inside[0], -2), (inside[1], 1)]]
    run_groups("SHEL leaves a component out, its class is missing", s, groups, [o[0]], extra=["SHEL 20 1.3"])
    # OMIT h k l: the group whose measurement is that index is dropped
    groups = base + [[(spare[2], -2), (spare[3], 1)], [(other[3], -2), (other[4], 1)]]
    run_groups("OMIT h k l, the omitted observation's class is missing", s, groups, [spare[3]], extra=["OMIT %d %d %d" % spare[3]])
    run_groups("OMIT h k l, the component's class is missing", s, groups, [spare[2]], extra=["OMIT %d %d %d" % spare[3]])
    # a systematically absent line (h 0 l, l odd in P2(1)/c) as the observation of a group with a present component, or as a component
    absent = [(h, 0, l) for l in (1, 3, 5) for h in (2, 3)]
    groups = base + [[(spare[4], -2), (absent[0], 1)], [(absent[1], -2), (spare[5], 1)]]
    run_groups("absent observation and absent component, no line for their classes", s, groups, [absent[0], absent[1]])
    run_groups("absent observation and absent component, no line for the present ones", s, groups, [spare[4], spare[5]])


def _fcf_rows(text):
    import re
    out = []
    for l in text.splitlines():
        m = re.match(r"\s*(-?\d+)\s+(-?\d+)\s+(-?\d+)\s+(-?[\d.]+)\s+(-?[\d.]+)\s+([\d.]+)", l)
        if m:
            out.append((tuple(int(m[i]) for i in (1, 2, 3)), float(m[4]), float(m[5]), float(m[6])))
    return out


def exp_absent(form="P2(1)/c"):
    """A line of name.fab for a class that is systematically absent, with a value that is not 0, for the index of an absent observation
    and of an absent component: does either program add it (the Fc^2 of the LIST 4 .fcf tell: the rows that differ between the programs and
    from the run with the value 0)."""
    from takanawa.dev import listing_check
    s, base, spare = special_groups(form)
    absent = [(h, 0, l) for l in (1, 3, 5) for h in (2, 3)]
    scale_of = lambda b: {1: 0.7, 2: 0.3}[abs(b)]
    for name, group in (("absent observation", [(spare[4], -2), (absent[0], 1)]), ("absent component", [(absent[1], -2), (spare[5], 1)])):
        groups = base + [group]
        lines = hs.raw_lines(s, groups, scale_of, noise=0.0, scale=3000.0)
        ins = hs.subset_ins(s, [0, 1, 2, 3, 4], ls=0, hklf="HKLF 5", extra_lines=["ABIN", "BASF 0.3"], fvar="1.0", lists=("LIST 4",))
        indices = sorted({h for g in groups for h, _ in g})
        _, omitted = hs.partial_factors(s, [0, 1, 2, 3, 4], indices)
        reference = None
        for value in (0.0, 300.0 + 0.0j, 300.0 + 40.0j):
            values = np.array(omitted, dtype=complex)
            for i, h in enumerate(indices):
                if h in absent:
                    values[i] = value
            fab = hs.fab_text(indices, values, "3I4-2F10.4")
            o2 = listing_check.run_both(ins, "\n".join(lines) + "\n", OUT / ("absent_%s_%s" % (name.replace(" ", "_"), abs(value))), "cmp", fab_text=fab)
            a, b = _fcf_rows(o2["shelxl_fcf"]), _fcf_rows(o2["takanawa_fcf"])
            reference = reference or a
            print(name, "value of the absent class", value, "| shelxl and takanawa differ in", [(x[0], x[1], y[1]) for x, y in zip(a, b)
                                                                                              if abs(x[1] - y[1]) > 0.02 * max(x[3], 1)][:3],
                  "| shelxl and shelxl with 0 differ in", [(x[0], x[1], y[1]) for x, y in zip(a, reference) if abs(x[1] - y[1]) > 0.02 * max(x[3], 1)][:3])


def exp_rows():
    """B is not 0 in a group with a centre: lines at r and -r (batch 1) of the classes with a .fab line at each, in both orders (general
    classes and h 0 l): which A + iB does shelxl give the line at each of the two indices (the Fc^2 that differ between the programs)."""
    from takanawa.dev import listing_check
    s = structure_of("P2(1)/c with B")
    base = [h for h in s.indices if not hs.is_absent(s, h) and h[0] > 0]
    for kind, picks in (("general", [h for h in base if h[1] != 0][:20]), ("band", [h for h in base if h[1] == 0][:20])):
        for order in ("r first", "minus r first"):
            both = [h for r in picks for h in (r, tuple(-v for v in r))]
            ins, lines, _ = T.case_groups(s, [[(h, 1)] for h in both], lambda b: 1.0, ls=0, basf=(), lists=("LIST 4",), noise=0.0)
            rows = [h for r in picks for h in ((r, tuple(-v for v in r)) if order == "r first" else (tuple(-v for v in r), r))]
            _, omitted = hs.partial_factors(s, list(T.KEEP), rows)
            o2 = listing_check.run_both(ins, "\n".join(lines) + "\n", OUT / ("rows_%s_%s" % (kind, order.replace(" ", "_"))), "cmp",
                                        fab_text=hs.fab_text(rows, omitted, "3I4-2F10.4"))
            a, b = _fcf_rows(o2["shelxl_fcf"]), _fcf_rows(o2["takanawa_fcf"])
            print(kind, order, "| lines where shelxl and takanawa differ:", [(x[0], x[1], y[1]) for x, y in zip(a, b) if abs(x[1] - y[1]) > 0.05 * x[3] + 0.02][:4])


def exp_cod(name="2023283", ls="0", anomalous=""):
    """A COD structure of tests/data/cod/hklf5 with its part (T.COD_PARTS) in name.fab: the statistics of both programs and what the whole
    structure gives (takanawa), and the items of `compare` that differ."""
    from takanawa import job
    from takanawa.dev import compare
    ins, hkl, fab, whole = T.cod_input(name, int(ls), anomalous=bool(anomalous))
    d = OUT / ("cod_%s_%s%s" % (name, ls, "a" if anomalous else ""))
    d.mkdir(parents=True, exist_ok=True)
    for tag, text, fab_text in (("abin", ins, fab), ("whole", whole, None)):
        (d / (tag + ".ins")).write_text(text)
        (d / (tag + ".hkl")).write_text(hkl)
        if fab_text:
            (d / (tag + ".fab")).write_text(fab_text)
        r = job.refine_files(d / (tag + ".ins"), d / (tag + ".hkl"), d / (tag + ".res"), strict=True)
        print(tag, "takanawa R1(gt) %.4f R1(all) %.4f wR2 %.4f GooF %.3f" % (r.final.r1_gt, r.final.r1_all, r.final.wr2, r.final.goof))
    result = compare.compare(ins, hkl, d / "cmp", name="cmp", mem="2g", fab_text=fab)
    print("compare failures:", [(r.item, r.shelxl, r.takanawa) for r in result.failures][:20])


if __name__ == "__main__":
    # `probe_abin_hklf5.py exp_missing exp_rows` or `probe_abin_hklf5.py exp_cod 2023298 15 anomalous`
    if sys.argv[1:2] == ["exp_cod"]:
        exp_cod(*sys.argv[2:])
    else:
        for name in sys.argv[1:] or ["exp_missing"]:
            globals()[name]()
