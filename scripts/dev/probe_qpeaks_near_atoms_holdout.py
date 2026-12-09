"""The hold-out comparison of the D-109 rule (docs/findings/qpeaks-near-atoms.md sections 2.12, 2.13 and 2.16-2.18).

For each COD: shelxl once (`fourier_check.prepared`, PLAN 40, L.S. 10, -t1), takanawa with the rule before D-109
(d^2 < 0.1 A^2 in every cell, `probe_qpeaks_near_atoms_account.rule("old")`) and with D-109 (the product), on its own
automatic grid and on the grid shelxl printed; and, on shelxl's grid, the map made from shelxl's own .fcf with both
rules.  Each pair of takanawa lists is accounted against shelxl's list peak by peak
(probe_qpeaks_near_atoms_account.account: removed correctly, newly lost, gained, unchanged).  The rule and the inputs
are not changed by what is seen.

    PYTHONPATH=src env/bin/python scripts/dev/probe_qpeaks_near_atoms_holdout.py 2023450 2023464 ...

The COD is a file of tests/data/cod (any folder).  Runs are kept in out/qpeaks-2/holdout29/<number>/ (shelxl/,
takanawa/ with D-109, takanawa-old/, takanawa-grid/, takanawa-grid-old/) and the summary in holdout.json.
(The first form of this probe, for 2.13, set fourier.MIN_ATOM_DISTANCE_SQ; D-109 has since made the rule depend on
the cell, so the old rule is now set by `rule("old")`.)
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[1] / "tests" / "shelxl"))
import probe_qpeaks_other_grid as po                                   # noqa: E402
import probe_qpeaks_near_atoms_account as pa                           # noqa: E402

ROOT = Path("out/qpeaks-2/holdout29")
COUNT = 20


def one(number, shelxl_run=True):
    from takanawa import fourier
    from takanawa.dev import fourier_check as fc
    wd = (ROOT / number).resolve()
    ins, hkl = po.build_input("cod:" + number)
    if shelxl_run:
        fc.run(ins, hkl, wd, "t")                                  # shelxl, and takanawa (D-109) on its own grid
    xs, res_s, res_t, lst_s, lst_t, fcf_t = po.read(wd)
    angle = max(xs.unit_cell().parameters()[3:])
    qs = fc.q_lines(res_s)
    shelxl_ins = (wd / "shelxl" / "t.ins").read_text(encoding="latin-1")
    instructions = fc.grid_instructions(lst_s)
    out = dict(number=number, space_group=str(xs.space_group_info()), cell=[round(x, 3) for x in xs.unit_cell().parameters()],
               max_angle=round(angle, 3), n_shelxl_all=len(qs),
               same_grid=bool(fc.same_grid(fc.printed_grid(lst_s), fc.printed_grid(lst_t))),
               grid_shelxl=fc.printed_grid(lst_s).printed(), grid_takanawa=fc.printed_grid(lst_t).printed())

    def listing(rule_name, ins_text, name):
        """Q lines of takanawa under the rule, "" where takanawa refuses or stops."""
        with pa.rule(rule_name):
            return fc.run_takanawa(ins_text, hkl, wd / name, "t")["takanawa_res"]

    # its own automatic grid: the .res of takanawa from the run above is D-109's
    res_old = listing("old", ins, "takanawa-old")
    out["auto_grid"] = pa.account(qs, fc.q_lines(res_old), fc.q_lines(res_t), xs, COUNT) if res_old.strip() and res_t.strip() \
        else "takanawa gives no .res"
    # the grid shelxl printed
    ins_grid = fc.with_grid(shelxl_ins, instructions)
    try:
        new_g, old_g = listing("d109", ins_grid, "takanawa-grid"), listing("old", ins_grid, "takanawa-grid-old")
        out["shelxl_grid"] = pa.account(qs, fc.q_lines(old_g), fc.q_lines(new_g), xs, COUNT) if new_g.strip() and old_g.strip() \
            else "takanawa gives no .res on shelxl's grid"
    except Exception as e:                                          # noqa: BLE001
        out["shelxl_grid"] = "not run: %s: %s" % (type(e).__name__, str(e)[:150])
    # the map of shelxl's own .fcf on shelxl's grid (nothing of takanawa's refinement or grid enters)
    ms = fc.FcfMap((wd / "shelxl" / "t.fcf").read_text(encoding="latin-1"), xs, fc.printed_grid(lst_s), fc.operators_of(res_s))
    with pa.rule("old"):
        old_m = ms.peaks(40)
    with pa.rule("d109"):
        new_m = ms.peaks(40)
    out["fcf_map"] = pa.account(qs, old_m, new_m, xs, COUNT)
    # the Q peaks of shelxl's list that lie within d^2 < 0.3 of an atom (what D-109 would leave out of it)
    near = []
    for i, q in enumerate(qs[:COUNT], 1):
        d, atom = fourier.nearest_atom(q.frac, xs)
        if d * d < 0.3:
            near.append(dict(rank=i, height=q.height, distance=round(d, 3), atom=atom))
    out["shelxl_peaks_within_d2_0.3"] = near
    (wd / "holdout.json").write_text(json.dumps(out, indent=1))
    return out


def main(args):
    ROOT.mkdir(parents=True, exist_ok=True)
    numbers = [a for a in args if not a.startswith("--")]
    for number in numbers:
        out = one(number, shelxl_run="--no-run" not in args)
        print("%s %s max angle %.3f, %s grid, shelxl lists %d peaks, %d of its first %d within d^2 < 0.3 of an atom" % (
            number, out["space_group"].replace(" ", ""), out["max_angle"], "same" if out["same_grid"] else "OTHER",
            out["n_shelxl_all"], len(out["shelxl_peaks_within_d2_0.3"]), COUNT))
        for key in ("auto_grid", "shelxl_grid", "fcf_map"):
            v = out[key]
            print("  %-12s %s" % (key, v if isinstance(v, str) else pa.describe(v)), flush=True)


if __name__ == "__main__":
    main(sys.argv[1:])
