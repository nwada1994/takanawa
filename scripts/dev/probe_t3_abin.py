"""Step T-3 (issue takanawa_private#14): ABIN alone against shelxl (docs/findings/hklf5-abin-twst.md, section `T-3`).

Experiments that were run to find out what shelxl does with a .fab: the errors and the files they leave, the
classes that count as missing, a class written twice, the phase of A + iB in groups with screw axes and glides,
the layouts of the file.  Each `exp_*` is one question; the output goes to out/t3/exp/<group>/<name>/ (outside git)
and the function returns the text that answers it.  `PYTHONPATH=src env/bin/python scripts/dev/probe_t3_abin.py
<exp name> ...` runs the ones named.

The synthetic structures and the .fab text are those of hklf5_synth.py (step T-0).
"""

from __future__ import annotations

import re
import sys
from pathlib import Path

import numpy as np
from cctbx import miller
from cctbx.array_family import flex

sys.path.insert(0, str(Path(__file__).resolve().parent))

import hklf5_synth as hs            # noqa: E402
import t0_run                       # noqa: E402

t0_run.ROOT = Path(__file__).resolve().parents[2] / "out" / "t3" / "exp"

CELL = (7.914, 6.358, 10.858, 90.0, 97.5, 90.0)
KEEP = [0, 1, 2, 3, 4]          # the atoms that stay in the model; the other two are in the .fab


def base(d_min=1.0, seed=7, symbol="P 1 21/c 1", cell=CELL, anomalous=False):
    return hs.structure(symbol, seed=seed, d_min=d_min, cell=cell, anomalous=anomalous)


def data_lines(s, indices, keep, k, noise=0.0, seed=1):
    """The reflection file of k^2 |F_kept + F_omitted|^2 at the indices (the whole structure), and the .fab text."""
    import random
    rng = random.Random(seed)
    f_keep, f_omit = hs.partial_factors(s, keep, indices)
    fo = k * k * np.abs(f_keep + f_omit) ** 2
    lines = []
    for h, x in zip(indices, fo):
        sigma = 0.03 * abs(float(x)) + 2.0
        lines.append(hs.hklf_line(h, float(x) + (rng.gauss(0, sigma) if noise else 0.0), sigma))
    lines.append("   0   0   0    0.00    0.00")
    return lines, f_omit


def show(d, pattern=None, suffix=".lst"):
    pattern = pattern or re.compile(r"\*\*|R1 = |wR2 = |Reflections read|Unique")
    return "\n".join(l for l in t0_run.text(d, suffix).splitlines() if pattern.search(l))


def sizes(d):
    """The sizes of the files of a run (name.res, name.fcf, name.lst, ...), to see which are emptied."""
    return {p.suffix: p.stat().st_size for p in sorted(d.iterdir()) if p.is_file() and p.name.startswith(d.name)}


def run_with_sentinels(group, name, ins, hkl, fab=None):
    """Run shelxl with an old name.res and name.fcf in the directory (to see what it leaves)."""
    d = t0_run.ROOT / group / name
    import shutil
    if d.exists():
        shutil.rmtree(d)
    d.mkdir(parents=True)
    (d / (name + ".res")).write_text("OLD RES\n")
    (d / (name + ".fcf")).write_text("OLD FCF\n")
    return t0_run.run(group, name, ins, hkl, fab=fab, fresh=False)


def exp_errors():
    """What shelxl writes and leaves when the .fab is missing, short, empty, or has a bad line."""
    s = base()
    idx = s.indices
    lines, f_omit = data_lines(s, idx, KEEP, 0.99)
    ins = hs.subset_ins(s, KEEP, extra_lines=["ABIN"], fvar="0.99")
    fab_lines = hs.fab_text(idx, f_omit, "3I4-2F10.4").splitlines()
    out = []
    cases = {
        "no_fab": None,
        "empty_fab": "",
        "only_terminator": "   0   0   0    0.00    0.00\n",
        "short_20": "\n".join(fab_lines[:-1][: int(len(idx) * 0.8)] + [fab_lines[-1]]) + "\n",
        "bad_line": "\n".join(fab_lines[:5] + ["   1   2 abc  1.00  2.00"] + fab_lines[5:]) + "\n",
        "two_numbers": "\n".join(fab_lines[:5] + ["   1   2   3  1.00"] + fab_lines[5:]) + "\n",
        "float_index": "\n".join(fab_lines[:5] + ["   1.5   2   3  1.00 2.0"] + fab_lines[5:]) + "\n",
    }
    for name, fab in cases.items():
        d = run_with_sentinels("errors", name, ins, lines, fab=fab)
        out.append("== %s\nfiles: %s\nstdout:\n%s" % (name, sizes(d), (d / "stdout.txt").read_text()))
        out.append("lst tail:\n" + "\n".join(t0_run.text(d, ".lst").splitlines()[-25:]))
    return "\n".join(out)


def exp_errors_ls():
    """The same stop with L.S. 2 and with a short .fab: where the lines stand in name.lst."""
    s = base()
    idx = s.indices
    lines, f_omit = data_lines(s, idx, KEEP, 0.99)
    fab_lines = hs.fab_text(idx, f_omit, "3I4-2F10.4").splitlines()
    fab = "\n".join(fab_lines[:-1][: int(len(idx) * 0.97)] + [fab_lines[-1]]) + "\n"
    out = []
    for ls in (2,):
        ins = hs.subset_ins(s, KEEP, extra_lines=["ABIN"], fvar="0.99", ls=ls)
        d = run_with_sentinels("errors_ls", "ls%d" % ls, ins, lines, fab=fab)
        out.append("== L.S. %d, 3%% of the classes missing\nfiles: %s\nstdout (after Read instructions)\n%s" % (
            ls, sizes(d), "\n".join((d / "stdout.txt").read_text().splitlines()[32:])))
        out.append("lst\n" + "\n".join(t0_run.text(d, ".lst").splitlines()[70:130]))
    return "\n".join(out)


def missing_summary(d):
    """(the number in `TERMINATED BECAUSE n`, the indices listed) of a run, or the R1 line when it ran."""
    text = (d / "stdout.txt").read_text()
    m = re.search(r"TERMINATED BECAUSE\s+(\d+)", text)
    listed = re.findall(r"No partial structure factors A and B for reflection\s+(-?\d+)\s+(-?\d+)\s+(-?\d+)", text)
    if m:
        return "missing %s (listed %d: %s%s)" % (m.group(1), len(listed), listed[:6], " ..." if len(listed) > 6 else "")
    r1 = [l.strip() for l in t0_run.text(d, ".lst").splitlines() if "R1 = " in l][:1]
    err = [l.strip() for l in text.splitlines() if "**" in l]
    return "ran: %s %s" % (r1, err)


def exp_coverage():
    """Which classes of the data need a line of the .fab: absent ones, ones beyond SHEL and OMIT's 2-theta, an OMITted one."""
    s = base(d_min=1.0)
    idx = [tuple(h) for h in s.indices]
    absent = [(0, 1, 0), (0, 3, 0), (1, 0, 1), (2, 0, 3), (0, 5, 0), (3, 0, 5)]
    uc = s.xs.unit_cell()
    k = 0.99
    all_idx = idx + absent
    lines, f_omit_all = data_lines(s, all_idx, KEEP, k)
    # (the data lines of the absent ones carry the noise-free value of the complete structure, which is 0)
    fab_of = lambda sel: hs.fab_text([all_idx[i] for i in sel], f_omit_all[sel], "3I4-2F10.4")
    n_regular = len(idx)
    out = []

    def go(name, extra, sel, data=lines):
        ins = hs.subset_ins(s, KEEP, extra_lines=["ABIN"] + extra, fvar="%g" % k)
        d = t0_run.run("coverage", name, ins, data, fab=fab_of(sel))
        out.append("%-34s %s" % (name, missing_summary(d)))
    every = list(range(len(all_idx)))
    go("control_all_classes", [], every)
    go("without_absent_classes", [], list(range(n_regular)))
    far = [i for i, h in enumerate(all_idx) if uc.d(h) < 1.3]
    go("shel_20_1.3_fab_complete", ["SHEL 20 1.3"], every)
    go("shel_20_1.3_fab_without_far", ["SHEL 20 1.3"], [i for i in every if i not in set(far)])
    go("shel_20_1.3_fab_lacks_10_near", ["SHEL 20 1.3"], [i for i in every if i not in set(far) and i not in set([j for j in every if uc.d(all_idx[j]) >= 1.3][:10])])
    go("omit_2theta_30_without_far", ["OMIT -2 30"], [i for i in every if uc.d(all_idx[i]) > 0.71073 / (2 * np.sin(np.radians(15)))])
    rep = (1, 0, 0)
    omitted_i = all_idx.index(rep)
    go("omit_1_0_0_fab_lacks_it", ["OMIT 1 0 0"], [i for i in every if i != omitted_i])
    go("omit_1_0_0_but_fab_lacks_another", ["OMIT 1 0 0"], [i for i in every if i != all_idx.index((2, 0, 0))])
    return "\n".join(out)


def exp_duplicates():
    """A class that the .fab writes twice: which line counts (the first, the last, their sum or mean), for the same index
    twice and for two equivalent indices; R1 and wR2 of the complete data."""
    s = base(d_min=1.0)
    idx = [tuple(h) for h in s.indices]
    k = 0.99
    lines, f_omit = data_lines(s, idx, KEEP, k)
    sg = s.xs.space_group()
    h0 = idx[40]
    eq = [tuple(int(v) for v in e.h()) for e in miller.sym_equiv_indices(sg, h0).indices()]
    # an equivalent index and its A + iB (F of the omitted atoms at that index)
    f_keep_eq, f_omit_eq = hs.partial_factors(s, KEEP, eq)
    out = ["class %s, equivalents %s" % (h0, eq)]
    base_lines = hs.fab_text(idx, f_omit, "3I4-2F10.4").splitlines()[:-1]
    pos = idx.index(h0)

    def line(h, f):
        return "%4d%4d%4d%10.4f%10.4f" % (*h, f.real, f.imag)

    def go(name, fab_lines):
        ins = hs.subset_ins(s, KEEP, extra_lines=["ABIN"], fvar="%g" % k)
        d = t0_run.run("duplicates", name, ins, lines, fab="\n".join(fab_lines + ["   0   0   0    0.00    0.00"]) + "\n")
        fin = [l.strip() for l in t0_run.text(d, ".lst").splitlines() if re.search(r"^ R1 = .*for all|^ wR2 =", l)]
        out.append("%-34s %s" % (name, fin[:2]))
    bad = f_omit[pos] + (10 + 10j)
    go("single_line", base_lines)
    go("same_index_good_then_bad", base_lines + [line(h0, bad)])
    go("same_index_bad_then_good", [line(h0, bad)] + base_lines)
    # all the equivalents of the class given with the right values, then the same index with a bad value
    right = [line(e, fe) for e, fe in zip(eq, f_omit_eq)]
    others = [l for i, l in enumerate(base_lines) if i != pos]
    go("equivalents_all_right", others + right)
    go("equivalents_right_then_bad_1st", others + right + [line(eq[0], bad)])
    go("equivalents_bad_1st_then_right", others + [line(eq[0], bad)] + right)
    go("equivalent_bad_last_index", others + right + [line(eq[-1], f_omit_eq[-1] + (10 + 10j))])
    go("equivalent_bad_first_then_right_last", others + [line(eq[-1], f_omit_eq[-1] + (10 + 10j))] + right)
    return "\n".join(out)


def result_line(d):
    text = (d / "stdout.txt").read_text()
    m = re.search(r"TERMINATED BECAUSE\s+(\d+)", text)
    if m:
        return "TERMINATED BECAUSE %s" % m.group(1)
    if int(t0_run.text(d, "", name="returncode") or 0) if (d / "returncode").exists() else 0:
        pass
    fin = [l.strip() for l in t0_run.text(d, ".lst").splitlines() if re.search(r"^ wR2 =", l)]
    err = [l.strip() for l in text.splitlines() if "**" in l]
    rc = (d / "returncode").read_text()
    return "rc=%s %s %s" % (rc, fin[:1], err)


def exp_layouts():
    """The forms a .fab line can take: which of them shelxl reads as the same numbers (wR2 of the complete data)."""
    s = base(d_min=1.0)
    idx = [tuple(h) for h in s.indices]
    k = 0.99
    lines, f_omit = data_lines(s, idx, KEEP, k)
    ins = hs.subset_ins(s, KEEP, extra_lines=["ABIN"], fvar="%g" % k)
    out = []

    def go(name, fab, text=None):
        d = t0_run.run("layouts", name, ins, lines, fab=fab)
        out.append("%-30s %s" % (name, result_line(d)))
    body = lambda fmt: [fmt % (*h, f.real, f.imag) for h, f in zip(idx, f_omit)]
    end = "   0   0   0    0.00    0.00"
    go("control_3I4_2F10.4", "\n".join(body("%4d%4d%4d%10.4f%10.4f") + [end]) + "\n")
    go("crlf", "\r\n".join(body("%4d%4d%4d%10.4f%10.4f") + [end]) + "\r\n")
    go("tabs", "\n".join(body("%d\t%d\t%d\t%.4f\t%.4f") + [end]) + "\n")
    go("commas", "\n".join(body("%d,%d,%d,%.4f,%.4f") + [end]) + "\n")
    go("exponent_E", "\n".join(body("%d %d %d %.6E %.6E") + [end]) + "\n")
    go("exponent_D", "\n".join(l.replace("E", "D") for l in body("%d %d %d %.6E %.6E")) + "\n")
    go("no_terminator_no_final_newline", "\n".join(body("%4d%4d%4d%10.4f%10.4f")))
    go("leading_blank_lines", "\n\n  \n" + "\n".join(body("%4d%4d%4d%10.4f%10.4f") + [end]) + "\n")
    go("blank_lines_inside", "\n".join(sum(([l, ""] for l in body("%4d%4d%4d%10.4f%10.4f")), []) + [end]) + "\n")
    go("six_numbers", "\n".join(body("%4d%4d%4d%10.4f%10.4f   7.5") + [end]) + "\n")
    go("sixth_word", "\n".join(body("%4d%4d%4d%10.4f%10.4f  note") + [end]) + "\n")
    go("integers_as_reals", "\n".join(body("%d.0 %d.0 %d.0 %.4f %.4f") + [end]) + "\n")
    # columns that run into each other: 3I4, 2F8.2 with values that fill the field
    big = [("%4d%4d%4d%8.2f%8.2f" % (*h, 1000.0 + i, -2000.0 - i)) for i, h in enumerate(idx)]
    out.append("   (the sticky lines look like: %r)" % big[0])
    fab_sticky = "\n".join(big + [end]) + "\n"
    # the data with these big A and B: reuse lines (R1 will not be 0; only whether it is read the same as a spaced file)
    spaced = "\n".join([" ".join(l[i:j].strip() for i, j in ((0, 4), (4, 8), (8, 12), (12, 20), (20, 28))) for l in big] + [end]) + "\n"
    go("sticky_columns_big_values", fab_sticky)
    go("same_values_spaced", spaced)
    go("zero_zero_zero_in_the_middle", "\n".join(body("%4d%4d%4d%10.4f%10.4f")[:100] + [end] + body("%4d%4d%4d%10.4f%10.4f")[100:]) + "\n")
    go("hkl_floats_1.5", "\n".join(["   1.5   0   0    1.0   1.0"] + body("%4d%4d%4d%10.4f%10.4f") + [end]) + "\n")
    return "\n".join(out)


def exp_terminators():
    """The end of a .fab: 0 0 0 with fewer numbers, a short last line, a repeated class after the end."""
    s = base(d_min=1.0)
    idx = [tuple(h) for h in s.indices]
    k = 0.99
    lines, f_omit = data_lines(s, idx, KEEP, k)
    ins = hs.subset_ins(s, KEEP, extra_lines=["ABIN"], fvar="%g" % k)
    out = []
    body = ["%4d%4d%4d%10.4f%10.4f" % (*h, f.real, f.imag) for h, f in zip(idx, f_omit)]

    def go(name, fab):
        d = t0_run.run("terminators", name, ins, lines, fab="\n".join(fab) + "\n")
        out.append("%-34s %s" % (name, result_line(d)))
    go("terminator_5_numbers", body + ["   0   0   0    0.00    0.00"])
    go("terminator_3_numbers", body + ["   0   0   0"])
    go("terminator_3_numbers_then_blank", body + ["   0   0   0", "", ""])
    go("terminator_4_numbers", body + ["   0   0   0  0.0"])
    go("last_line_4_numbers", body + ["   1   0   0  0.0"])
    go("last_line_3_numbers", body + ["   9   9   9"])
    go("last_line_2_numbers", body + ["   9   9"])
    go("terminator_with_values", body[:100] + ["   0   0   0   5.00   5.00"] + body[100:])
    go("zero_class_with_values_in_the_middle", body[:100] + ["   0   0   0   5.00   0.00"] + body[100:])
    return "\n".join(out)


def exp_phases():
    """cctbx's `map_to_asu` of a complex array against the structure factor of a structure with the symmetry of the group (random atoms
    in general positions, absent reflections left out: cctbx's direct sum is not defined for them): the phase of a screw axis or a
    glide, in the centrosymmetric groups, those whose centre is at the origin and those whose is not.  No shelxl."""
    import random
    from cctbx import crystal, sgtbx, xray
    out = []
    for symbol in ("P -1", "P 21/c", "C 2/c", "R -3 :H", "I 41/a :1", "I 41/a :2", "F d d d :1", "F d d d :2", "P b c a", "I 4/m", "P 4/n :1",
                   "P 4/n :2", "P 42/n :2", "R -3 :R", "F d -3 m :2", "I a -3 d"):
        sgi = sgtbx.space_group_info(symbol)
        cs = crystal.symmetry(unit_cell=sgi.any_compatible_unit_cell(volume=1500), space_group_info=sgi)
        rng = random.Random(3)
        xs = xray.structure(crystal_symmetry=cs)
        for i in range(5):
            xs.add_scatterer(xray.scatterer("C%d" % i, site=tuple(rng.random() for _ in range(3)), u=0.03, scattering_type="C"))
        idx = [h for h in ((rng.randint(-8, 8), rng.randint(-8, 8), rng.randint(-8, 8)) for _ in range(500)) if h != (0, 0, 0)]
        ms = miller.set(cs, flex.miller_index(idx), anomalous_flag=False)
        ms = ms.select(~ms.sys_absent_flags().data())
        f = ms.structure_factors_from_scatterers(xs, algorithm="direct").f_calc()
        moved = f.map_to_asu()
        direct = miller.set(cs, moved.indices(), anomalous_flag=False).structure_factors_from_scatterers(xs, algorithm="direct").f_calc()
        err = np.abs(np.array(moved.data()) - np.array(direct.data()))
        out.append("%-12s origin centre %-5s max |F| %7.1f   largest difference of map_to_asu and the direct sum %.1e" % (
            symbol, cs.space_group().is_origin_centric(), np.abs(np.array(direct.data())).max(), err.max()))
    return "\n".join(out)


# ---- experiments above this line ----

EXPERIMENTS = {k[4:]: v for k, v in globals().items() if k.startswith("exp_")}


def main(argv):
    names = argv or sorted(EXPERIMENTS)
    for name in names:
        print("######## %s" % name)
        print(EXPERIMENTS[name]())


if __name__ == "__main__":
    main(sys.argv[1:])
