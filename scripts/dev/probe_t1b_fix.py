"""Runs of shelxl and takanawa for the fixes after the review of step T-1b (issue takanawa_private#11): the .fcf scale of HKLF 4 data at L.S. 0, the
polar axis of P2(1) with f'' (HKLF 5 and HKLF 4), the resolution of the header and the grid (systematically absent lines), and a class
whose measurements have a mixed intensity that is not positive.  Each `exp_*` writes its inputs under out/t1b/fix/ (git's outside),
runs both programs and prints what they found; run one with
`PYTHONPATH=src env/bin/python scripts/dev/probe_t1b_fix.py exp_name [arguments]`.  The findings are in
docs/findings/hklf5-abin-twst.md (`T-1b fix`)."""

from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import hklf5_synth as hs            # noqa: E402
import probe_t1b_fcf as p          # noqa: E402

OUT = Path(__file__).resolve().parents[2] / "out" / "t1b" / "fix"
LAW2, LAW3 = p.LAW2, p.LAW3


def exp_hklf4_scale(fvar="0.99"):
    """HKLF 4 data, a model that lacks an atom, L.S. 0 with FVAR `fvar` (the least-squares scale is about 0.9): the .fcf (LIST 4 and 6)
    and the R1 after merging of shelxl against takanawa's.  Before the fix of fcf_scale the Fo^2/K of this input was more than 1 sigma off
    (the T-0 input fourier5/hklf4_untwinned: 1.5 sigma, R1 0.3160 against shelxl's 0.3105)."""
    from takanawa.dev import fcf_check, listing_check
    s = p.base(d_min=0.9)
    lines = [line[:28] for line in hs.raw_lines(s, [[(h, 1)] for h in s.indices], lambda b: 1.0, noise=1.0, seed=3, absolute=0.99 ** 2)]
    for lst in (4, 6):
        ins = hs.subset_ins(s, [0, 1, 2, 3, 4, 6], ls=0, hklf="HKLF 4", extra_lines=["FMAP 2", "PLAN 5"], fvar=fvar, lists=("LIST %d" % lst,))
        out = listing_check.run_both(ins, "\n".join(lines) + "\n", OUT / ("hklf4_scale_%s_%d" % (fvar, lst)), "cmp")
        print("LIST", lst)
        print(fcf_check.format_report(fcf_check.compare(out["shelxl_fcf"], out["takanawa_fcf"], "cmp")))
        for who in ("shelxl", "takanawa"):
            print(who, [l.strip() for l in out[who][1].splitlines() if "after merging" in l])


def exp_polar(kind="hklf5", ls=15, structure=11, data=3, atoms_kept=(0, 1, 2, 3, 4, 6)):
    """P2(1) with f'', the model that lacks the seventh atom, FMAP 2, PLAN 20: the shift of the atoms along b, the lines Highest peak and
    Deepest hole, the Q peaks and the .fcf of shelxl against takanawa's.  `kind` hklf5 (two domains, BASF 0.3) or hklf4 (one domain)."""
    from takanawa.dev import fcf_check, fourier_check as fc
    s = p.base(symbol="P 1 21 1", seed=int(structure), d_min=0.9, anomalous=True)
    data = int(data)
    if kind == "hklf5":
        lines, extra = hs.hklf5(s, [LAW2], [0.3], noise=1.0, seed=data)[0], ["BASF 0.3"]
    else:
        lines, extra = [l[:28] for l in hs.raw_lines(s, [[(h, 1)] for h in s.indices], lambda b: 1.0, noise=1.0, seed=data)], []
    ins = hs.subset_ins(s, list(atoms_kept), ls=int(ls), hklf="HKLF 5" if kind == "hklf5" else "HKLF 4", extra_lines=extra + ["FMAP 2", "PLAN 20"],
                        fvar="1.0", lists=("LIST 6",))
    rows, xs, out = fc.run(ins, "\n".join(lines) + "\n", OUT / ("polar_%s_%s_%s_%s" % (kind, ls, structure, data)), "cmp")
    sites = {who: {a.label: a.site for a in fc.fourier.output_structure(fc.build.build(out[who + "_res"])).scatterers()} for who in ("shelxl", "takanawa")}
    cell = xs.unit_cell().parameters()
    for name in sites["shelxl"]:
        d = [(sites["shelxl"][name][i] - sites["takanawa"][name][i]) * cell[i] for i in range(3)]
        print("  %-4s shelxl - takanawa (A): %+.4f %+.4f %+.4f" % (name, *d))
    print(fc.format_rows(kind, rows))
    result = fc.compare_peak_lists(fc.q_lines(out["shelxl_res"]), fc.q_lines(out["takanawa_res"]), xs, count=20)
    print(fc.format_list(kind, result))
    print("grids:", fc.printed_grid(out["shelxl"][1]), fc.printed_grid(out["takanawa"][1]))
    print(fcf_check.format_report(fcf_check.compare(out["shelxl_fcf"], out["takanawa_fcf"], kind)))


def _absent_input(case):
    """(synth, groups, scale of a domain, BASF) of the inputs for the resolution of the header and the classes of non-positive intensity."""
    t = p._tests()
    s = t.synth(d_min=0.9)
    idx = list(s.indices)
    absent, present = (12, 0, 13), (12, 0, 12)          # h0l with l odd is absent in P2(1)/c
    base = [[(hs.apply_law(LAW2, h), -2), (h, 1)] for h in idx[:150]]
    x = [0.3]
    basf = [0.3]
    if case == "absent_obs":
        groups = base + [[(idx[3], -2), (absent, 1)]]
    elif case == "absent_comp":
        groups = base + [[(absent, -2), (idx[5], 1)]]
    elif case == "present_comp":
        groups = base + [[(present, -2), (idx[5], 1)]]
    elif case == "l5":
        # a first domain of scale 1 - 1.5 = -0.5: a single line of it has a mixed intensity below 0, the line with components of the same class above
        x[:] = basf = [0.8, 0.7]
        groups = []
        for h in idx[:160]:
            groups.append([(h, 1)])
            groups.append([(hs.apply_law(LAW3, h), -3), (hs.apply_law(LAW2, h), -2), (tuple(-v for v in h), 1)])
    else:
        raise SystemExit("cases: absent_obs, absent_comp, present_comp, l5")
    return t, s, groups, (lambda b: (1 - sum(x)) if abs(b) == 1 else x[abs(b) - 2]), basf


def exp_absent_and_non_positive(case="absent_obs"):
    """LIST 4 and 6 of shelxl and takanawa for one of `absent_obs`, `absent_comp`, `present_comp` (the resolution of the header: shelxl
    does not count an absent line), `l5` (shelxl leaves a measurement of a mixed intensity that is not positive out of its class)."""
    from takanawa.dev import fcf_check, listing_check
    t, s, groups, scale_of, basf = _absent_input(case)
    lines = hs.raw_lines(s, groups, scale_of, noise=1.0)
    for lst in (4, 6):
        ins = hs.ins_for(s, basf=basf, lists=("LIST %d" % lst,))
        ins = ins.replace("FVAR 1.0", "FVAR " + t.osf_of(ins, lines, OUT / "osf"))
        out = listing_check.run_both(ins, "\n".join(lines) + "\n", OUT / ("%s_%d" % (case, lst)), "cmp")
        print("== %s LIST %d" % (case, lst))
        print(fcf_check.format_report(fcf_check.compare(out["shelxl_fcf"], out["takanawa_fcf"], case)))
        for who in ("shelxl", "takanawa"):
            print(who, [l for l in out[who + "_fcf"].splitlines() if l.startswith(("_reflns_d_resolution_high", "_shelx_F_calc_maximum"))],
                  [l.strip() for l in out[who][1].splitlines() if "after merging" in l])


if __name__ == "__main__":
    globals()[sys.argv[1]](*sys.argv[2:])
