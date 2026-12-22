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
`exp_band`: which operation carries a line of name.fab to the other indices of its class when B is not 0 and the model has f'' as well
(`exp_band Pbca 5 1,2,3`: the group of `BAND_GROUPS`, the data HKLF 5 or 4, the seeds of the order of the SYMM lines).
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

OUT = ROOT / "out" / "abin5"
hs = T.hs


structure_of = T.structure_of           # the structures, the classes and the groups of lines are those of the tests
klass = T.klass
equivalents_of = T.equivalents_of


def read_lines(lines):
    """[(h, batch)] of the data lines (not the terminating one)."""
    return [((int(l[0:4]), int(l[4:8]), int(l[8:12])), int(l[28:32])) for l in lines if l[:12].split() != ["0", "0", "0"]]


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
    """(structure, ordinary groups, indices that no ordinary group uses): `T.special_groups` of the structure of the form."""
    s = structure_of(form)
    return (s, *T.special_groups(s, n))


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



# ---- B is not 0 and the class has more than two indices (docs/findings/hklf5-abin-twst.md, `ABIN and HKLF 5`, 3) --------------------------
#
# Both the model and name.fab have an atom with f'' (S: the model has atom 1, name.fab atoms 6 and 7, `BAND_ELEMENTS`), so that F of the
# model is complex: with a real F, |F + A + iB| = |F + A - iB| and a conjugate that is wrong is not seen.  Every index of a class is a line
# (HKLF 5, one group of one line each) and name.fab has one line for the class, at an index of the class that changes from run to run
# (`g`), with the true A + iB at that index.  shelxl's Fc^2 at each line (LIST 4, L.S. 0) is then |F + S|^2 with S the true A + iB or its
# conjugate, and `observed_conjugates` reads which.

BAND_ELEMENTS = {0: "S", 5: "S"}
BAND_FPP = 3.0
BAND_GROUPS = {
    "P2(1)/c": dict(symbol="P 1 21/c 1", cell=(7.9, 6.4, 10.8, 90.0, 97.5, 90.0), seed=11),
    "C2/c": dict(symbol="C 1 2/c 1", cell=None, seed=11),
    "Pbca": dict(symbol="P b c a", cell=None, seed=11),
    "P4(2)/n:2": dict(symbol="P 42/n :2", cell=None, seed=11),
    "I4(1)/a:2": dict(symbol="I 41/a :2", cell=None, seed=11),
    "P6(3)/m": dict(symbol="P 63/m", cell=None, seed=11),
    "Fddd:2": dict(symbol="F d d d :2", cell=None, seed=11),
    "Pa-3": dict(symbol="P a -3", cell=None, seed=11),
    "Ia-3d": dict(symbol="I a -3 d", cell=None, seed=11),
    "Fm-3": dict(symbol="F m -3", cell=None, seed=11),
    "I4/m": dict(symbol="I 4/m", cell=None, seed=11),
    "R-3:H": dict(symbol="R -3 :H", cell=None, seed=11),
    # groups with no centre (a Friedel pair is another reflection; the class of an index here is the class of its group and its opposite)
    "P2(1)": dict(symbol="P 1 21 1", cell=None, seed=11),
    "C2": dict(symbol="C 1 2 1", cell=None, seed=11),
    "P2(1)2(1)2(1)": dict(symbol="P 21 21 21", cell=None, seed=11),
    "P4": dict(symbol="P 4", cell=None, seed=11),
    "P4(1)2(1)2": dict(symbol="P 41 21 2", cell=None, seed=11),
    "R3:H": dict(symbol="R 3 :H", cell=None, seed=11),
    "P6(1)": dict(symbol="P 61", cell=None, seed=11),
    "P2(1)3": dict(symbol="P 21 3", cell=None, seed=11),
}


def band_structure(group, d_min):
    f = BAND_GROUPS[group]
    return hs.structure(f["symbol"], seed=f["seed"], d_min=d_min, cell=f["cell"], anomalous=BAND_FPP, elements=BAND_ELEMENTS)


def band_classes(s):
    """[(representative index of cctbx's asymmetric unit, [the indices of its class])] of the unique reflections that are not systematically
    absent."""
    out = []
    seen = set()
    for h in s.indices:
        if hs.is_absent(s, h):
            continue
        members = equivalents_of(s, h)
        if tuple(members) not in seen:              # (a group with no centre: the class and that of its Friedel opposite are one here)
            seen.add(tuple(members))
            out.append((tuple(h), members))
    return out


def operations(s, ops=None):
    """[(k, parity, the 3x3 integer matrix R)] in the order of the symmetry operations of the .ins (SYMM, the identity first) with each
    followed by its product with the inversion (parity -1): h R is the index that an operation takes h to.  `ops`: the rt_mx in the
    order they are written (`written_operations`), otherwise the space group's own list."""
    out = []
    for k, op in enumerate(ops if ops is not None else s.xs.space_group().smx()):
        r = np.array(op.r().num(), dtype=int).reshape(3, 3) // op.r().den()
        out.append((k, +1, r))
        out.append((k, -1, -r))
    return out


def reached(s, g, h, ops=None, direction="forward"):
    """[(k, parity)] of the operations of the group (rotation parts, in the order of the .ins) that take the index g to h (`forward`: g R = h;
    `backward`: h R = g)."""
    if direction == "forward":
        return [(k, parity) for k, parity, r in operations(s, ops) if tuple(int(v) for v in np.array(g) @ r) == tuple(h)]
    return [(k, parity) for k, parity, r in operations(s, ops) if tuple(int(v) for v in np.array(h) @ r) == tuple(g)]


def written_operations(ins_text):
    """The identity and the SYMM lines of an .ins as rt_mx, in the order they are written."""
    from cctbx import sgtbx
    ops = [sgtbx.rt_mx("x,y,z")]
    for line in ins_text.splitlines():
        words = line.split(None, 1)
        if words and words[0].upper() == "SYMM":
            ops.append(sgtbx.rt_mx("".join(words[1].split()).rstrip(",")))
    return ops


def band_run(group, name, d_min, g_of, ls=0, symm_order=None, hklf=5, written_of=None, edit_ins=None):
    """Run shelxl (L.S. 0, LIST 4) on the HKLF 5 data with a line for every index of each class and name.fab with one line for each class
    at `g_of(class number, indices of the class)`.  Returns (s, classes, the index of the .fab line of each class, the rows of the .fcf, the .ins)."""
    from takanawa.dev import fcf_check, shelxl
    s = band_structure(group, d_min)
    classes = band_classes(s)
    if hklf == 5:
        groups = [[(h, 1)] for _, members in classes for h in members]
    elif not s.xs.space_group().is_centric():           # HKLF 4, no centre: every reflection of the data (a Friedel pair is two)
        groups = [[(tuple(h), 1)] for h in s.indices if not hs.is_absent(s, h)]
    else:                                               # HKLF 4: a line for each class, at the index of cctbx's asymmetric unit or `written_of`
        groups = [[((h if written_of is None else written_of(i, members)), 1)] for i, (h, members) in enumerate(classes)]
    lines = hs.raw_lines(s, groups, lambda b: 1.0, noise=0.0, scale=3000.0)
    if hklf == 4:
        lines = [l[:28] for l in lines]
    anchors = [g_of(i, members) for i, (_, members) in enumerate(classes)]
    keep = [0, 1, 2, 3, 4]
    _, omitted = hs.partial_factors(s, keep, anchors)
    fab = hs.fab_text(anchors, omitted, "3I4-2F10.4")
    ins = hs.subset_ins(s, keep, ls=ls, hklf="HKLF %d" % hklf, extra_lines=["ABIN"], fvar="%g" % T.K, lists=("LIST 4",))
    if edit_ins is not None:
        ins = edit_ins(ins)
    elif symm_order is not None:
        ins = reorder_symm(ins, symm_order)
    directory = OUT / "band" / name
    shelxl_dir = directory / "shelxl"
    shelxl_dir.mkdir(parents=True, exist_ok=True)
    for suffix, text in ((".ins", ins), (".hkl", "\n".join(lines) + "\n"), (".fab", fab)):
        (shelxl_dir / ("x" + suffix)).write_text(text, encoding="latin-1")
    (shelxl_dir / "x.fcf").unlink(missing_ok=True)
    result = shelxl.run(shelxl_dir, "x", flags=("-t1",), mem="2g")
    fcf = shelxl_dir / "x.fcf"
    if not fcf.exists():
        raise RuntimeError("no .fcf: " + result.stdout[-400:])
    return s, classes, anchors, fcf_check.read(fcf.read_text(encoding="latin-1")).rows, ins


def reorder_symm(ins, order):
    """`ins` with its SYMM lines in the order `order` (a list of the numbers 0 .. n-1 of the lines as they are written)."""
    lines = ins.splitlines()
    at = [i for i, l in enumerate(lines) if l.split()[:1] == ["SYMM"]]
    block = [lines[i] for i in at]
    for i, k in zip(at, order):
        lines[i] = block[k]
    return "\n".join(lines) + "\n"


def observed_conjugates(s, classes, anchors, rows, limit=0.5, ops=None):
    """[(class number, g, h, p, reached)] for the lines of the .fcf: p is 0 when Fc^2 of shelxl is that of the true A + iB at h
    (|F + A + iB|^2), 1 when it is that of the conjugate of the true A + iB at -h, None when the two are not told apart (closer than
    `limit` in Fc^2), -1 when it is neither."""
    keep = [0, 1, 2, 3, 4]
    where = {h: i for i, (_, members) in enumerate(classes) for h in members}
    indices = [row.hkl for row in rows]
    f_keep, f_omit = hs.partial_factors(s, keep, indices)
    _, f_omit_opposite = hs.partial_factors(s, keep, [tuple(-v for v in h) for h in indices])
    out = []
    for row, fk, fo, fo_opposite in zip(rows, f_keep, f_omit, f_omit_opposite):
        i = where[row.hkl]
        # the true A + iB at h, or the conjugate of the true one at -h (the Friedel law of a density: the same as conj(A + iB at h)
        # in a group with a centre, where F(-h) = F(h))
        a = abs(fk + fo) ** 2
        b = abs(fk + np.conj(fo_opposite)) ** 2
        tolerance = 0.02 + 2e-4 * max(a, b, 1.0)            # the printed 0.01 and single precision
        if abs(a - b) < max(limit, 4 * tolerance):
            p = None
        elif abs(row.values["fc2"] - a) <= tolerance:
            p = 0
        elif abs(row.values["fc2"] - b) <= tolerance:
            p = 1
        else:
            p = -1                      # neither
        out.append((i, anchors[i], row.hkl, p, reached(s, anchors[i], row.hkl, ops)))
    return out


# the ways of choosing the operation that carries a line from g to h that `exp_band` counts the disagreements of: where the operations that
# reach h from g are put in a row (the written operations each followed by the product with the inversion; the written ones first and the
# products after; the products first; each product before its operation) and which of the row is taken (the first or the last)
ORDERS = {
    "each operation, then its product": lambda k, parity: (k, 0 if parity > 0 else 1),
    "each product, then its operation": lambda k, parity: (k, 1 if parity > 0 else 0),
    "the operations, then the products": lambda k, parity: (0 if parity > 0 else 1, k),
    "the products, then the operations": lambda k, parity: (1 if parity > 0 else 0, k),
}


def chosen_parity(reached_by, order, which):
    row = sorted(reached_by, key=lambda kp: ORDERS[order](*kp))
    return 1 if (row[0] if which == "first" else row[-1])[1] < 0 else 0


def exp_band(group="Pbca", hklf="5", seeds="1,2,3", d_min="1.4"):
    """A line of name.fab at an index g of a class, the data at the indices of the class (HKLF 5: a line for every index; HKLF 4: the
    reflections of the data), f'' in the model and in name.fab: which of the true A + iB at h and the conjugate of the true one at -h shelxl
    adds at each index h (the same in a group with a centre), for the SYMM lines of the .ins in another order (a seed each) and, in a group
    with a centre, some written as the products with the inversion.  Printed: the lines that tell the two apart, those that are neither (the
    phase or the value is not the one that the operation gives) and those no operation reaches, and for each way of choosing the operation
    (ORDERS x first or last x g R = h or h R = g) the number of lines that disagree with it.  The rule that holds: the last operation of the
    .ins that takes g to h, the conjugate when it is the product with the inversion (HKLF 4: h is the index that the .fcf shows)."""
    import random
    from cctbx import sgtbx
    d_min = float(d_min)
    s0 = band_structure(group, d_min)
    centric = s0.xs.space_group().is_centric()
    n = len(list(s0.xs.space_group().smx())) - 1
    inversion = sgtbx.rt_mx(sgtbx.rot_mx((-1, 0, 0, 0, -1, 0, 0, 0, -1)), sgtbx.tr_vec((0, 0, 0)))
    for seed in (int(x) for x in seeds.split(",")):
        rng = random.Random(seed)
        order = list(range(n))
        rng.shuffle(order)
        flipped = [rng.random() < 0.5 and centric for _ in range(n)]

        def edit(ins):
            ins = reorder_symm(ins, order)
            lines = ins.splitlines()
            for i, flip in zip([i for i, l in enumerate(lines) if l.split()[:1] == ["SYMM"]], flipped):
                if flip:
                    op = sgtbx.rt_mx("".join(lines[i].split(None, 1)[1].split()))
                    lines[i] = "SYMM " + inversion.multiply(op).as_xyz().upper().replace(" ", "")
            return "\n".join(lines) + "\n"
        s, classes, anchors, rows, ins = band_run("%s" % group, "band_%s_%s_%d" % (group.replace("/", "_").replace(":", "_"), hklf, seed), d_min,
                                                  lambda i, m: sorted(m)[(seed + i) % len(m)], hklf=int(hklf), symm_order=order, edit_ins=edit)
        ops = written_operations(ins)
        told = [(g, h, p) for _, g, h, p, _ in observed_conjugates(s, classes, anchors, rows, ops=ops)]
        neither = sum(1 for _, _, p in told if p == -1)
        apart = [(g, h, p) for g, h, p in told if p in (0, 1)]
        unreached = sum(1 for g, h, _ in apart if not reached(s, g, h, ops))
        print("%s HKLF %s seed %d: %d lines tell the two apart, %d are neither, %d are reached by no operation" % (group, hklf, seed, len(apart), neither, unreached))
        for direction in ("forward", "backward"):
            for name in ORDERS:
                for which in ("first", "last"):
                    wrong = sum(1 for g, h, p in apart if reached(s, g, h, ops, direction) and chosen_parity(reached(s, g, h, ops, direction), name, which) != p)
                    print("    %-8s %-34s %-5s disagree in %d" % (direction, name, which, wrong))


if __name__ == "__main__":
    # `probe_abin_hklf5.py exp_missing exp_rows` or `probe_abin_hklf5.py exp_cod 2023298 15 anomalous`
    if sys.argv[1:2] in (["exp_cod"], ["exp_band"]):
        globals()[sys.argv[1]](*sys.argv[2:])
    else:
        for name in sys.argv[1:] or ["exp_missing"]:
            globals()[name]()
