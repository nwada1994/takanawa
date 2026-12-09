"""I-1: controls for the treatment of the reflections (docs/findings/i1-final-noise.md, H1/H5 extended).

    PYTHONPATH=src env/bin/python scripts/dev/probe_i1_reflections.py [stem]

H1 (a = b = 0) leaves sigma, the choice of reflections and the treatment of a negative Fo^2 open, H5 (a merged
file) leaves them as the real data have them.  Here, on the deposited model of a structure (L.S. 0, so that the
model is the same for both programs; the osf is the least-squares one to 1e-4):

 a  a file with each reflection once (takanawa's merged values) in which 100 weak reflections are set to Fo^2 =
    t sigma, t from -0.3 to -6 (across the OMIT s = -2 limit of -1 sigma), 10 reflections for each t, taken
    from the 400 with the smallest K Fc^2 / sigma; eight random choices; then OMIT s (-3, 0), OMIT s 2theta (60), OMIT h k l (10 representatives), and 10
    reflections with sigma 0 and 5 with a negative sigma, on the first choice;
 b  the original file (13094 lines, merged by both programs) with OMIT h k l for 10 classes.

The osf of each input is set to the least-squares one (iterated one-pass K of takanawa) so that K_res = K, as
at the end of a refinement; the 'Analysis of variance' tables are on that scale (probe_i1_groups.py ls0 shows how
the tables and the header differ when K_res is not K).

For each input: the header GooF and wR2 of shelxl's final calculation, the limits of its 'Analysis of variance'
tables (every group GooF at its lowest / highest printed value), takanawa's GooF (L.S. 0 rule, and at osf^2 = K for the
tables), the counts.  The treatments differ if takanawa's value is outside the limits of the tables; the header
differs from takanawa's by the noise (rms about 30 ulp(A)) and the rounding of the printed digit.  To show that
the input could tell the treatments apart, takanawa is also run with the treatment changed (OMIT s changed or
the OMIT h k l dropped), and the change of ss is given in ulp(A).
"""

from __future__ import annotations

import math
import re
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import probe_i1_lib as L  # noqa: E402
import probe_i1_noise as N  # noqa: E402
from takanawa.dev import shelxl  # noqa: E402

T_GRID = (-0.3, -0.8, -0.95, -1.0, -1.05, -1.2, -1.6, -2.0, -3.0, -6.0)


def parse(hkl_text):
    rows = []
    for line in hkl_text.splitlines():
        if len(line) >= 28 and line[:12].split() != ["0", "0", "0"]:
            rows.append((line[0:12], float(line[12:20]), float(line[20:28]), line[28:]))
    return rows


def write(rows):
    return "\n".join("%s%8.2f%8.2f%s" % r for r in rows) + "\n   0   0   0    0.00    0.00\n"


def negative_set(merged_rows, fc, k0, seed, per_t=10):
    """The merged reflections with len(T_GRID) * per_t of the 400 with the smallest K Fc^2 / sigma set to t sigma."""
    rng = np.random.default_rng(seed)
    sg = np.array([r[2] for r in merged_rows])
    weak = np.argsort(k0 * fc / sg)[:400]
    pick = rng.choice(weak, size=len(T_GRID) * per_t, replace=False)
    rows = list(merged_rows)
    for j, i in enumerate(pick):
        t = T_GRID[j // per_t]
        idx, fo, s_, rest = rows[i]
        rows[i] = (idx, round(t * s_, 2), s_, rest)
    return rows, pick


def converged(ins, hkl, out):
    """The .ins with the osf of the least squares for these reflections (takanawa's one-pass K iterated) in
    place of the input's, so that K_res = K to 1e-6."""
    tk = L.run_takanawa(out / "tk_pre", "c", ins, hkl)
    k = tk.final.scale
    for _ in range(8):
        k = tk.refinement.statistics_at_osf(k).scale
    return re.sub(r"(?m)^(FVAR\s+)\S+", lambda m: "%s%.9f" % (m.group(1), k ** 0.5), ins, count=1)


def one(label, ins, hkl, out, alternatives=()):
    """shelxl and takanawa on one input; the dict of the comparison.  `alternatives`: [(name, function ins -> ins)] for
    takanawa on the same reflections with the treatment changed."""
    ins = converged(ins, hkl, out)
    r = L.run_shelxl(out / "shelxl", "c", ins, hkl)
    tk = L.run_takanawa(out / "tk", "c", ins, hkl)
    s = tk.final
    n, p = s.n_all, s.n_parameters
    alt_k = tk.refinement.statistics_at_osf(s.scale)
    ss_tk = s.goof ** 2 * (n - p)
    ss_k = alt_k.goof ** 2 * (n - p)
    A = ss_tk / s.wr2 ** 2
    ulp = 2.0 ** (math.floor(math.log2(A)) - 23)
    groups = L.read_groups(r.text)
    lo, hi = 0.0, float("inf")
    for k, (counts, goofs, _) in groups.items():
        mid, l, h = L.groups_ss_interval(counts, goofs, n, p)
        lo, hi = max(lo, l), min(hi, h)
    g_mid = (lo + hi) / 2
    nb = r.blocks[-1].n
    d = dict(label=label, n_sh=nb, n_tk=n, counts=[sum(v[0]) for v in groups.values()], hdr=r.final_goof,
             wr2_hdr=r.final_wr2, wr2_tk=s.wr2, tk=s.goof, tk_k=alt_k.goof, ulp=ulp,
             hdr_tk=(r.final_goof ** 2 * (n - p) - ss_tk) / ulp,
             hw=2 * r.final_goof * 0.0005 * (n - p) / ulp,
             groups_in=lo <= ss_k <= hi, groups_tk=(g_mid - ss_k) / ulp, groups_hw=(hi - lo) / 2 / ulp,
             hdr_groups=(r.final_goof ** 2 * (n - p) - g_mid) / ulp,
             wr2_dev=(r.final_wr2 ** 2 * A - ss_tk) / ulp, wr2_hw=2 * r.final_wr2 * 0.00005 * A / ulp)
    d["alt"] = {}
    for name, make in alternatives:
        tk2 = L.run_takanawa(out / ("tk_" + name.replace(" ", "_")), "c", make(ins), hkl)
        s2 = tk2.final
        d["alt"][name] = ((s2.goof ** 2 * (s2.n_all - s2.n_parameters) - ss_tk) / ulp, s2.n_all - n)
    return d


def line(d):
    ok = "in" if abs(d["hdr_tk"]) <= d["hw"] + 100 else "OUT"
    text = ("%-34s n %5d/%5d  counts %s | hdr %.3f  tk %.4f  tk@K %.4f | groups: centre - tk@K %+6.1f (+-%5.1f) %s | "
            "hdr-tk %+7.1f (+-%4.1f) | hdr-groups %+7.1f | wR2 hdr-tk %+7.1f (+-%4.1f)" % (
                d["label"], d["n_sh"], d["n_tk"], "=".join(str(c) for c in sorted(set(d["counts"]))), d["hdr"],
                d["tk"], d["tk_k"], d["groups_tk"], d["groups_hw"], "in" if d["groups_in"] else "OUT",
                d["hdr_tk"], d["hw"], d["hdr_groups"], d["wr2_dev"], d["wr2_hw"]))
    if d["alt"]:
        text += " | treatment changed: " + ", ".join("%s %+.0f ulp (n %+d)" % (k, v[0], v[1]) for k, v in d["alt"].items())
    return text


def main(stem="2022811"):
    bs = N.base(stem)
    ins0 = shelxl.edited(bs["ins"], ls_cycles=0)
    merged = parse(bs["hkl"])
    # fc of every merged reflection (shelxl's own Fc^2 of the model, by index; the merged file and the LIST 4 file
    # have the same 1745 indices)
    pos = {k: i for i, k in enumerate(bs["keys"])}
    fc = np.array([bs["fc_c"][pos[tuple(int(x) for x in r[0].split())]] for r in merged])
    k0 = bs["osf"] ** 2
    reps = [tuple(bs["keys"][i]) for i in np.random.default_rng(7).choice(len(bs["keys"]), 10, replace=False)]
    out = L.OUT / "reflections" / stem
    results = []
    plain = lambda i: shelxl.edited(i, drop={"OMIT"})                       # noqa: E731 - without any OMIT
    with_omit = lambda *lines: (lambda i: shelxl.edited(i, drop={"OMIT"}, add=list(lines)))      # noqa: E731

    def run(label, ins, hkl, alternatives=()):
        d = one(label, ins, hkl, out / label.replace(" ", "_").replace("/", "_"), alternatives)
        results.append(d)
        print(line(d), flush=True)
        return d

    print("== a: merged file, 100 weak reflections at t sigma (t = %s), default OMIT s = -2 (clip at -1 sigma)" % (T_GRID,))
    for seed in range(1, 9):
        rows, _ = negative_set(merged, fc, k0, seed)
        alts = ([("noclip", with_omit("OMIT -1000")), ("clip at -2 sigma", with_omit("OMIT -4")),
                 ("clip at 0", with_omit("OMIT 0"))] if seed == 1 else ())
        run("a seed %d" % seed, ins0, write(rows), alts)
    rows1, pick1 = negative_set(merged, fc, k0, 1)
    print("== a (seed 1) with an explicit OMIT")
    for label, add in (("a1 OMIT -3", ["OMIT -3"]), ("a1 OMIT 0", ["OMIT 0"]), ("a1 OMIT -2 60", ["OMIT -2 60"])):
        if label == "a1 OMIT -2 60":
            alts = [("no 2theta limit", plain)]
        else:
            alts = [("noclip", with_omit("OMIT -1000")), ("default -2", plain)]
        run(label, shelxl.edited(ins0, add=add), write(rows1), alts)
    omit_hkl = ["OMIT %d %d %d" % k for k in reps]
    run("a1 OMIT h k l x10", shelxl.edited(ins0, add=omit_hkl), write(rows1), [("not omitted", plain)])
    rows_s = list(rows1)
    choice = np.random.default_rng(3).choice(len(rows_s), 15, replace=False)
    for j, i in enumerate(choice):
        idx, fo, sg, rest = rows_s[int(i)]
        rows_s[int(i)] = (idx, fo, 0.0 if j < 10 else -sg, rest)
    run("a1 sigma 0 (10) and < 0 (5)", ins0, write(rows_s))
    print("== b: the original file (merged by both programs)")
    ins_o, hkl_o = L.inputs(stem)
    insb = shelxl.edited(ins_o, ls_cycles=0)
    run("b original", insb, hkl_o)
    for seed in (1, 2, 3):
        reps_b = [tuple(bs["keys"][i]) for i in np.random.default_rng(100 + seed).choice(len(bs["keys"]), 10, replace=False)]
        run("b original OMIT h k l x10 (%d)" % seed, shelxl.edited(insb, add=["OMIT %d %d %d" % k for k in reps_b]), hkl_o,
            [("not omitted", plain)])

    print()
    ok = [d for d in results]
    z = np.array([d["hdr_tk"] for d in ok]); hw = np.array([d["hw"] for d in ok])
    print("%d inputs; takanawa (at osf^2 = K) inside the limits of the tables: %d; counts of shelxl's n = takanawa's n: %d; tables' counts = n: %d" % (
        len(ok), sum(d["groups_in"] for d in ok), sum(d["n_sh"] == d["n_tk"] for d in ok),
        sum(all(c == d["n_sh"] for c in d["counts"]) for d in ok)))
    print("header - takanawa: rms %.1f ulp, max %.1f; mean of dev^2/(30^2 + hw^2/3) = %.2f (1 if the noise is 30 ulp rms)" % (
        np.sqrt((z ** 2).mean()), np.abs(z).max(), np.mean(z ** 2 / (30 ** 2 + hw ** 2 / 3))))
    zg = np.array([d["groups_tk"] for d in ok])
    print("groups (centre) - takanawa at osf^2 = K: rms %.1f ulp, max %.1f (the group rounding is +-%.0f ulp half width)" % (
        np.sqrt((zg ** 2).mean()), np.abs(zg).max(), np.median([d["groups_hw"] for d in ok])))


if __name__ == "__main__":
    main(*sys.argv[1:])
