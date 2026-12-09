"""The two scales of the calculation after the cycles of a SWAT refinement (review R1, step 27b,
docs/findings/swat.md "the fixes after the review").

After the cycles takanawa has the statistics, the .fcf and the difference map on one pass at
k_res = osf^2 of the last cycle, and the Most Disagreeable table and the next WGHT on the K that
evaluate() makes self-consistent.  This runs the next WGHT of a finished comparison
(out/swat/cmp/<name>/main/{shelxl,takanawa}/t.res) under the scales that could replace it:

    H1  the K of evaluate()                       (what takanawa writes)
    H2  the K of one pass at k_res                (statistics_at_osf)
    H3  k_res itself
    H4  the form of the cycles (no spacing limit) with its self-consistent K

    PYTHONPATH=src env/bin/python scripts/dev/probe_swat_scale.py cod_2243923 cod_2244173
"""
import sys
from pathlib import Path

import numpy as np

from takanawa import job, swat, weighting
from takanawa.dev import shelxl


def main(names):
    for name in names:
        d = Path("out/swat/cmp") / name / "main"
        shelxl_wght = shelxl.read_suggestion((d / "shelxl" / "t.res").read_text(encoding="latin-1"))
        result = job.refine_files(d / "takanawa" / "t.ins", strict=True)
        r = result.refinement
        fo_sq, sigma, fc_sq, k, n_parameters = weighting._data(r)
        k_res = r.k_res
        k_pass = r.statistics_at_osf(k_res).scale
        fo = r.ls.observations.fo_sq
        _, _, _, raw = r.ls.swat_state
        s_sq = swat.s_squared(r.model.xray_structure.unit_cell(), fo.indices(), False)
        a_free = swat.multipliers(s_sq, r.swat.g, r.swat.u)[0]
        fc_free = raw * a_free ** 2
        k_free = r.cycle_scale
        for _ in range(20):
            p = (np.maximum(fo_sq, 0) + 2 * k_free * fc_free) / 3
            w = 1 / (sigma ** 2 + (r.a * p) ** 2 + r.b * k_free * p)
            k_free = np.sum(w * fo_sq * fc_free) / np.sum(w * fc_free ** 2)
        print(name, "shelxl", shelxl_wght)
        print("  H1 K(evaluate) %.6f" % k, weighting.suggest(fo_sq, sigma, fc_sq, k, n_parameters),
              "last grid", tuple(round(x, 6) for x in
                                 weighting.suggest_with_steps(fo_sq, sigma, fc_sq, k, n_parameters)[1]))
        print("  H2 K(one pass) %.6f" % k_pass,
              weighting.suggest(fo_sq, sigma, fc_sq, k_pass, n_parameters))
        print("  H3 k_res %.6f" % k_res, weighting.suggest(fo_sq, sigma, fc_sq, k_res, n_parameters))
        print("  H4 free form K %.6f" % k_free, weighting.suggest(fo_sq, sigma, fc_free, k_free,
                                                                 n_parameters))


if __name__ == "__main__":
    main(sys.argv[1:])
