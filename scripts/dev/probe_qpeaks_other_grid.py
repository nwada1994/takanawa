"""Q peak lists on an automatic grid that is not shelxl's (step 29, docs/findings/qpeaks-near-atoms.md).

For each input that can be made again (a deposit of tests/data/cod, or a synthetic input of
tests/shelxl/fourier_synth.py and groups_synth.py), one run of shelxl and one of takanawa
(`fourier_check.run`, PLAN 40, the first 20 compared as test_qpeaks_compare.py does) and a record
of the grids both used and of the difference of the two lists:

- at the tolerances of spec §2 (paired, without a partner, the largest differences of the paired);
- at a coarse position tolerance of 0.2 A, to say how far the unpaired peaks moved;
- the offsets of every peak of takanawa that has no partner, from the nearest peak of shelxl.

    PYTHONPATH=src env/bin/python scripts/dev/probe_qpeaks_other_grid.py NAME [NAME ...]
    PYTHONPATH=src env/bin/python scripts/dev/probe_qpeaks_other_grid.py --all
    PYTHONPATH=src env/bin/python scripts/dev/probe_qpeaks_other_grid.py --record NAME ...  # the table lines

NAME is `cod:2020000`, `fs:<k>:<seed0>` (fourier_synth.case) or `gs:<symbol>:<seed>` (groups_synth.case).
The runs are kept under out/qpeaks-2/other-grid/<name>/ and read again with `--no-run`.
"""
from __future__ import annotations

import json
import math
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = Path("out/qpeaks-2/other-grid")
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[1] / "tests" / "shelxl"))

PEAKS, COUNT = 40, 20

# the structures of the 35 whose automatic grid is not shelxl's that can be made again
# (docs/findings/qpeaks-near-atoms.md section 1)
CANDIDATES = (
    ["cod:" + n for n in ("2023218", "2023221", "2023100", "2241992", "2023137",
                          "2023013", "2020017")]
    + ["fs:%d:10" % k for k in (0, 4, 5, 7, 10, 15)]
    + ["gs:%s:11" % s for s in ("I b c a", "P -3", "P 1", "P 1 2/m 1", "P 1 c 1", "P 1 m 1", "P 3",
                                 "P n m a", "R 3 :H")]
)


# the inputs fixed in tests/shelxl/test_qpeaks_other_grid.py (findings section 1): the automatic grid is not
# shelxl's in all but cod:2237875, whose list differs by one peak on shelxl's grid (findings section 3)
SELECTED = ["cod:2023218", "cod:2023221", "cod:2241992", "fs:4:10", "fs:7:10", "gs:I b c a:11", "gs:P -3:11",
            "gs:P 1:11", "gs:P 1 2/m 1:11", "gs:P 1 c 1:11", "gs:P 1 m 1:11", "gs:P 3:11", "gs:P n m a:11",
            "gs:R 3 :H:11", "cod:2237875",
            # the hold-out inputs of D-109 (findings 2.17, 2.18) whose automatic grid is not shelxl's: their runs
            # are those of probe_qpeaks_near_atoms_holdout.py (the same input, the same programs)
            "cod:2023450", "cod:2023464", "cod:2023475", "cod:2023477", "cod:2023575"]
RECORD_FILE = HERE.parents[1] / "tests" / "shelxl" / "qpeaks_other_grid_records.py"


def digest(text):
    import hashlib
    return hashlib.sha256(text.encode("latin-1")).hexdigest()[:12]


def record(names):
    """Write RECORD_FILE: for each input the digests of the made input, both grids, the limits (as
    test_qpeaks_compare.KNOWN_OTHER_GRID has them), the totals, the coarse comparison and the offsets of the peaks
    without a partner, from the runs kept under ROOT (no program is run)."""
    import pprint
    records = {}
    for name in names:
        wd = (ROOT / slug(name)).resolve()
        r = analyse(name, wd)
        ins, hkl = build_input(name)
        # the list of the map made from shelxl's own .fcf on the grid shelxl printed (no refinement of takanawa's
        # enters): None where it agrees with shelxl's list, else the limit and the offsets as for the lists above
        from takanawa.dev import fourier_check as fc
        xs, res_s, _, lst_s, _, _ = read(wd)
        ms = fc.FcfMap((wd / "shelxl" / "t.fcf").read_text(encoding="latin-1"), xs, fc.printed_grid(lst_s),
                       fc.operators_of(res_s))
        f = fc.compare_peak_lists(fc.q_lines(res_s), ms.peaks(PEAKS), xs, count=COUNT)
        fcf = None if f.ok else dict(
            limit=(f.n_wrong, len(f.misordered), math.ceil((f.max_d_height + 0.005) * 1000 - 1e-6) / 1000,
                   math.ceil((f.max_d_position + fc.printing_margin(xs)) * 1000 - 1e-6) / 1000),
            offsets=(tuple(i + 1 for i in f.only_shelxl), tuple(unpaired_offsets(f, xs))))
        records[name] = dict(
            ins=digest(ins), hkl=digest(hkl), same_grid=r["same_grid"], fcf=fcf,
            grid_shelxl=r["grid_shelxl"], grid_takanawa=r["grid_takanawa"],
            limit=r["limit"], totals=(r["n_shelxl_all"], r["n_takanawa_all"]),
            coarse=(r["coarse_paired"], round(r["coarse_max_d_position"], 4), round(r["coarse_max_d_height"], 3)),
            offsets=(tuple(r["missing"]), tuple(tuple(x) if not isinstance(x, tuple) else x for x in r["offsets"])))
    header = ('\"\"\"Observed Q-list differences on an automatic grid that is not shelxl\'s (step 29, docs/findings/qpeaks-near-atoms.md).\n\n'
              "Generated by scripts/dev/probe_qpeaks_other_grid.py --record; recorded to catch regressions, not a pass.\n"
              "limit = (peaks of each list without a partner, pairs in the wrong order, height, position) as\n"
              "test_qpeaks_compare.KNOWN_OTHER_GRID has them; offsets are the peaks of takanawa without a partner,\n"
              "as qpeaks_offsets.OTHER_GRID_OFFSETS has them; coarse = (peaks paired at 0.2 A, their largest position and\n"
              'height difference).\n\"\"\"\n\n')
    RECORD_FILE.write_text(header + "RECORDS = " + pprint.pformat(records, width=118, sort_dicts=False) + "\n")


def slug(name):
    return name.replace(" ", "").replace("/", "o").replace(":", "-")


def cod_path(number):
    data = HERE.parents[1] / "tests" / "data" / "cod"
    hits = sorted(data.rglob(number + ".cif"))
    if not hits:
        raise FileNotFoundError("COD %s is not under %s" % (number, data))
    return hits[0]


def build_input(name):
    """(.ins text, .hkl text) of the candidate `name`."""
    from takanawa.dev import cifref, fourier_check as fc, shelxl
    kind, _, rest = name.partition(":")
    if kind == "cod":
        d = cifref.read_deposit(cod_path(rest))
        if rest == "2237875":
            # the input of the run of step 27a/29 (takanawa does not converge with the EXTI): 100 cycles, no EXTI, PLAN 20
            ins = shelxl.edited(d.res_text, drop={"ACTA", "LIST", "FMAP", "PLAN", "GRID", "EXTI"}, ls_cycles=100,
                                add=["LIST 6", "FMAP 2", "PLAN 20"])
            return shelxl.with_disp(ins, d.reference.dispersion), d.hkl_text
        return shelxl.with_disp(fc.prepared(d.res_text, peaks=PEAKS), d.reference.dispersion), d.hkl_text
    if kind == "fs":
        import fourier_synth
        k, seed0 = rest.split(":")
        _, ins, hkl = fourier_synth.case(int(k), int(seed0))
    elif kind == "gs":
        import groups_synth
        symbol, seed = rest.rsplit(":", 1)
        ins, hkl = groups_synth.case(symbol, int(seed))
    else:
        raise ValueError(name)
    return shelxl.edited(ins, drop={"LIST", "FMAP", "PLAN"}, add=["LIST 6", "FMAP 2", "PLAN %d" % PEAKS]), hkl


def run(name, run_it=True, takanawa_only=False):
    """The run directory of `name`, with shelxl and takanawa run in it unless run_it is false; with
    takanawa_only the shelxl side already there is kept and takanawa is run again (a change of takanawa)."""
    from takanawa.dev import fourier_check as fc
    wd = (ROOT / slug(name)).resolve()
    if takanawa_only:
        ins, hkl = build_input(name)
        shelxl_ins = (wd / "shelxl" / "t.ins").read_text(encoding="latin-1")
        assert shelxl_ins.strip() == ins.strip() or "--force" in sys.argv, "the input is not the one shelxl ran: %s" % name
        fc.run_takanawa(shelxl_ins, (wd / "shelxl" / "t.hkl").read_text(encoding="latin-1"), wd / "takanawa", "t")
    elif run_it:
        ins, hkl = build_input(name)
        fc.run(ins, hkl, wd, "t")
    return wd


def read(wd):
    """(xs, shelxl .res, takanawa .res, shelxl .lst, takanawa .lst, takanawa .fcf) of a run directory."""
    from takanawa import fourier
    from takanawa.shelx import build
    text = lambda *p: (wd.joinpath(*p)).read_text(encoding="latin-1")
    res_s, res_t = text("shelxl", "t.res"), text("takanawa", "t.res")
    xs = fourier.output_structure(build.build(res_s))
    return xs, res_s, res_t, text("shelxl", "t.lst"), text("takanawa", "t.lst"), text("takanawa", "t.fcf")


def unpaired_offsets(result, xs):
    """For each Q peak of takanawa without a partner: (rank of the nearest peak of shelxl, the Cartesian
    offset to it (A, four decimals), height difference to it, occupancy, rank in takanawa's list)."""
    from takanawa.dev import fourier_check as fc
    rows = []
    for j in result.only_takanawa:
        p = result.takanawa[j]
        best = None
        for rank, ref in enumerate(result.shelxl, 1):
            vectors = fc.peak_offset_vectors(p, ref, xs)
            norms = np.linalg.norm(vectors, axis=1)
            k = int(norms.argmin())
            if best is None or norms[k] < best[0] - 1e-9:
                best = (float(norms[k]), rank, vectors[k], ref)
        _, rank, vector, ref = best
        rows.append((rank, tuple(round(float(x), 4) for x in vector), round(p.height - ref.height, 2),
                     round(p.occupancy, 5), j + 1))
    return rows


def analyse(name, wd):
    from takanawa import grids
    from takanawa.dev import fourier_check as fc
    xs, res_s, res_t, lst_s, lst_t, fcf_t = read(wd)
    want = fc.printed_grid(lst_s)
    got = fc.printed_grid(lst_t)
    qs, qt = fc.q_lines(res_s), fc.q_lines(res_t)
    result = fc.compare_peak_lists(qs, qt, xs, count=COUNT)
    coarse = fc.compare_peak_lists(qs, qt, xs, position_tolerance=0.2, count=COUNT)
    margin = fc.printing_margin(xs)
    out = dict(
        name=name, space_group=str(xs.space_group_info()), cell=[round(x, 3) for x in xs.unit_cell().parameters()],
        centric=bool(xs.space_group().is_centric()), d_min=fc.data_resolution(fcf_t),
        grid_shelxl=want.printed() if want else None, grid_takanawa=got.printed() if got else None,
        same_grid=bool(want is not None and got is not None and fc.same_grid(want, got)),
        n_shelxl_all=len(qs), n_takanawa_all=len(qt),
        wrong=result.n_wrong, misordered=len(result.misordered), paired=len(result.pairs),
        max_d_height=round(result.max_d_height, 3), max_d_position=round(result.max_d_position, 4),
        coarse_paired=len(coarse.pairs), coarse_max_d_position=round(coarse.max_d_position, 4),
        coarse_max_d_height=round(coarse.max_d_height, 3), coarse_misordered=len(coarse.misordered),
        heights=[qs[0].height, qs[min(COUNT, len(qs)) - 1].height] if qs else [],
        margin=round(margin, 4),
        missing=[i + 1 for i in result.only_shelxl], offsets=unpaired_offsets(result, xs))
    # the limits as test_qpeaks_compare.KNOWN_OTHER_GRID has them: height + 0.005, position + the
    # printing margin, rounded up to 0.001
    out["limit"] = (result.n_wrong, len(result.misordered),
                    math.ceil((result.max_d_height + 0.005) * 1000 - 1e-6) / 1000,
                    math.ceil((result.max_d_position + margin) * 1000 - 1e-6) / 1000)
    return out


def line(r):
    return ("%-22s %-10s %s grid %s | %2d/%2d paired, %2d wrong, %d misordered, dh %.3f dp %.4f | at 0.2 A %2d paired, dp %.3f "
            "dh %.3f | totals %d/%d"
            % (r["name"], r["space_group"].replace(" ", ""), "centric" if r["centric"] else "non-centric",
               "same" if r["same_grid"] else "DIFF", r["paired"], COUNT, r["wrong"], r["misordered"],
               r["max_d_height"], r["max_d_position"], r["coarse_paired"], r["coarse_max_d_position"],
               r["coarse_max_d_height"], r["n_shelxl_all"], r["n_takanawa_all"]))


def main(args):
    ROOT.mkdir(parents=True, exist_ok=True)
    names = [a for a in args if not a.startswith("--")]
    if "--all" in args:
        names = CANDIDATES
    if "--selected" in args:
        names = SELECTED
    if "--record" in args:
        record(names or SELECTED)
        return
    for name in names:
        try:
            wd = run(name, run_it="--no-run" not in args, takanawa_only="--takanawa-only" in args)
            r = analyse(name, wd)
        except Exception as e:                      # one input that cannot be run does not stop the others
            print("%-22s FAILED %s: %s" % (name, type(e).__name__, str(e)[:150]), flush=True)
            continue
        (wd / "result.json").write_text(json.dumps(r, indent=1))
        print(line(r), flush=True)


if __name__ == "__main__":
    main(sys.argv[1:])
