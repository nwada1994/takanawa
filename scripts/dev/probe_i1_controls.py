"""I-1 controls on COD 2022811 (docs/findings/i1-final-noise.md, H1-H5).

    PYTHONPATH=src env/bin/python scripts/dev/probe_i1_controls.py [stem]

Prints the tables of the findings.  shelxl runs go through takanawa.dev.shelxl.run; outputs under
out/i1/controls/<stem>/ (not in git).
"""

from __future__ import annotations

import re
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import probe_i1_lib as L  # noqa: E402
from takanawa.dev import shelxl  # noqa: E402


def bins_rms(lst_text):
    """The overall GooF the 'Analysis of variance' table of the final calculation implies:
    the root mean square of the group GooF over the reflections in the groups (the
    Fc/Fc(max) groups).  These are sums of w D^2 per group, not the difference of sums
    the header statistics come from."""
    g = L.read_groups(lst_text).get("fc")
    if g is None:
        return None
    counts, goof = np.array(g[0], float), np.array(g[1], float)
    return float(np.sqrt((counts * goof * goof).sum() / counts.sum()))


def with_wght(ins, a, b):
    return re.sub(r"(?m)^WGHT.*$", "WGHT %.6f %.6f" % (a, b), ins)


def outlier(stem="2022811"):
    """One reflection off by a lot, the others exactly K Fc^2 (shelxl's own Fc^2 from LIST 4): the
    final calculation and the 'before cycle 1' line, against the double-precision statistics."""
    import probe_i1_noise as N
    bs = N.base(stem)
    out = L.OUT / "controls" / stem / "outlier"
    ins_f, _ = L.amplified(bs["ins"], bs["hkl"], N.AMPL)
    k_res = bs["osf"] ** 2 * N.AMPL
    a, b = bs["a"] / N.AMPL, bs["b"] / N.AMPL ** 2
    fc_c, sg, n, p = bs["fc_c"], bs["sg"], bs["n"], bs["p"]
    order = np.argsort(fc_c)
    print("  reflection      exact GooF (one pass)  exact (D with K_res) | L.S. 0 final | L.S. 1 cycle 1 | L.S. 1 final")
    for label, i in (("weak", order[50]), ("mid", order[len(order) // 2]), ("strong", order[-20]), ("strongest", order[-1])):
        fo = np.round(k_res * fc_c, 2)
        P = (fo[i] + 2 * k_res * fc_c[i]) / 3
        fo[i] = round(fo[i] + 100.0 * np.sqrt(sg[i] ** 2 + (a * P) ** 2 + b * k_res * P), 2)
        data = N.hkl_lines(bs["keys"], fo, sg)
        ex = N.exact(fo, sg, fc_c, k_res, a, b, n, p)
        r0 = L.run_shelxl(out / "r0", stem, shelxl.edited(ins_f, ls_cycles=0), data)
        r1 = L.run_shelxl(out / "r1", stem, shelxl.edited(ins_f, ls_cycles=1), data)
        print("  %-10s %-14s %.4f                 %.4f              | %s | %s | %s" % (
            label, bs["keys"][i], ex["goof"], ex["goof_kres"], r0.final_goof, r1.blocks[0].goof, r1.final_goof))


def main(stem="2022811"):
    out = L.OUT / "controls" / stem
    ins, hkl = L.inputs(stem)

    print("== H3: the number of L.S. cycles (original, unmerged reflections)")
    for n in (0, 1, 2, 3, 5, 10):
        r = L.run_shelxl(out / ("ls%d" % n), stem, shelxl.edited(ins, ls_cycles=n), hkl)
        last = r.blocks[-2] if len(r.blocks) > 1 else None
        print("  L.S. %2d: last cycle line GooF %s, final GooF %s, bins rms %.4f" % (
            n, last.goof if last else "-", r.final_goof, bins_rms(r.text)))

    print("== H1, H2: WGHT a, b on the same model, final calculation (L.S. 0) against the 'before cycle 1' line (L.S. 1)")
    ex = L.run_takanawa(out / "tk0", stem, shelxl.edited(ins, ls_cycles=0), hkl)
    n_all, p = ex.final.n_all, ex.final.n_parameters
    print("  a      b      | LS0 final GooF wR2 | LS1 cycle1 GooF wR2 | takanawa GooF wR2 | implied n-p' of LS0 (n-p = %d) | "
          "groups GooF | ..." % (n_all - p))
    for a, b in ((0.0153, 0.0381), (0, 0), (0.0153, 0), (0, 0.0381), (0.1, 0), (0, 1), (0.05, 5), (0.0153, 0.04)):
        i = with_wght(ins, a, b)
        r0 = L.run_shelxl(out / "w0", stem, shelxl.edited(i, ls_cycles=0), hkl)
        r1 = L.run_shelxl(out / "w1", stem, shelxl.edited(i, ls_cycles=1), hkl)
        tk = L.run_takanawa(out / "wt", stem, shelxl.edited(i, ls_cycles=0), hkl)
        s = tk.final
        implied = (n_all - p) * (s.goof / r0.final_goof) ** 2
        ss_tk = s.goof ** 2 * (n_all - p)
        ulp = 2.0 ** (np.floor(np.log2(ss_tk / s.wr2 ** 2)) - 23)
        gb = bins_rms(r0.text)
        # the tables are on the scale K of the least squares, the header's GooF on the input's (times K_res/K)
        alt = tk.refinement.statistics_at_osf(s.scale)
        lo = hi = None
        for counts, goofs, _ in L.read_groups(r0.text).values():
            _, l, h = L.groups_ss_interval(counts, goofs, n_all, p)
            lo, hi = (l, h) if lo is None else (max(lo, l), min(hi, h))
        ss_alt = alt.goof ** 2 * (n_all - p)
        print("  %.4f %.4f | %s %s | %s %s | %.4f %.4f | %.1f | %.4f | hdr - takanawa %+.1f ulp (+-%.1f); groups - takanawa at osf^2 = K "
              "(%.4f) %+.1f ulp, %s the limits of the tables [%+.1f, %+.1f]" % (
                  a, b, r0.final_goof, r0.final_wr2, r1.blocks[0].goof, r1.blocks[0].wr2, s.goof, s.wr2, implied, gb,
                  (r0.final_goof ** 2 - s.goof ** 2) * (n_all - p) / ulp, 2 * r0.final_goof * 0.0005 * (n_all - p) / ulp,
                  alt.goof, (gb ** 2 - ss_alt / (n_all - p)) * (n_all - p) / ulp, "inside" if lo <= ss_alt <= hi else "OUTSIDE",
                  (lo - ss_alt) / ulp, (hi - ss_alt) / ulp))

    print("== H5: each reflection once (merged as takanawa merges them), 10 times larger S (probe_i1_lib.amplified)")
    hkl_m = L.merged_hkl(ins, hkl)
    for f in (1, 10):
        insf, hklf = L.amplified(ins, hkl_m, f) if f != 1 else (ins, hkl_m)
        for n in (0, 1, 10):
            r = L.run_shelxl(out / ("m%d_%d" % (f, n)), stem, shelxl.edited(insf, ls_cycles=n), hklf)
            last = r.blocks[-2] if len(r.blocks) > 1 else None
            print("  f=%d L.S. %2d: last cycle line GooF %s, final GooF %s (/f = %.4f), bins rms %.4f" % (
                f, n, last.goof if last else "-", r.final_goof, r.final_goof / f, bins_rms(r.text)))
    tk = L.run_takanawa(out / "tkm", stem, shelxl.edited(ins, ls_cycles=10), hkl_m)
    print("  takanawa on the merged reflections: GooF %.5f" % tk.final.goof)

    print("== H1: one reflection off by D (100 / sqrt(w)), the others exactly K Fc^2 with shelxl's own Fc^2")
    outlier(stem)

    print("== the original reflections: takanawa and the bins of shelxl's final calculation")
    r = L.run_shelxl(out / "ls10", stem, shelxl.edited(ins, ls_cycles=10), hkl)
    tk = L.run_takanawa(out / "tk10", stem, shelxl.edited(ins, ls_cycles=10), hkl)
    print("  shelxl header GooF %s, bins rms %.4f, takanawa %.5f" % (r.final_goof, bins_rms(r.text), tk.final.goof))


if __name__ == "__main__":
    main(*sys.argv[1:])
