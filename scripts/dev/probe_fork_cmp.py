"""The output comparison table of the step P-4a timing runs.

    env/bin/python scripts/dev/probe_fork_cmp.py OUTDIR NAME [NAME...] [--show N]

OUTDIR holds the folders NAME_tN_rK_TAG that probe_speed_run.py made (TAG: m the main checkout's product, f this
branch's; N = 0 is a run without -t).  For each NAME and each pair below (and each repeat K that both have) the
number of differing lines of the .res, .lst, .fcf and the standard output (the lines of both sides that differ, as
probe_speed_diffs.py counts them) with the kinds of the differing lines:

    f against m at the same -t:      f/t1, f/t4, f/t8, f/t0 against m of that -t
    between the -t of the product:   m t1 | m t4, m t1 | m t8, m t4 | m t8 (what the -t difference is today)
    f against m at -t1:              f t4 | m t1, f t8 | m t1
"""

from __future__ import annotations

import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import probe_speed_diffs      # noqa: E402

MAXNAME = re.compile(r"Max\. dU|Maximum\s*=")
ACCEPTED = ("sign0", "period", "maxname")      # the kinds that D-128 takes as print jitter (spacing: not a difference)


def kind_of(klass, la, lb):
    """probe_speed_diffs' class, with the lines of the post-convergence naming (`Max. dU` and `Maximum`: another
    atom or parameter named with the same 0.000, a sign of a zero) called `maxname`."""
    if klass not in ("sign0", "period", "spacing") and MAXNAME.search(la) and MAXNAME.search(lb):
        return "maxname"
    return klass


PAIRS = (
    (("m", 1), ("f", 1)), (("m", 4), ("f", 4)), (("m", 8), ("f", 8)), (("m", 0), ("f", 0)),
    (("m", 1), ("m", 4)), (("m", 1), ("m", 8)), (("m", 4), ("m", 8)),
    (("m", 1), ("f", 4)), (("m", 1), ("f", 8)),
)


def main(argv):
    out = Path(argv[0])
    show = int(argv[argv.index("--show") + 1]) if "--show" in argv else 0
    names = [a for i, a in enumerate(argv[1:], 1) if not a.startswith("--") and argv[i - 1] != "--show"]
    for name in names:
        print("== %s" % name)
        for (ta, na), (tb, nb) in PAIRS:
            for r in ("r1", "r2", "r3"):
                a = out / ("%s_t%d_%s_%s" % (name, na, r, ta))
                b = out / ("%s_t%d_%s_%s" % (name, nb, r, tb))
                if not (a.is_dir() and b.is_dir()):
                    continue
                result = probe_speed_diffs.diff_folders(a, b, name)
                counts = " ".join("%s %d" % (f.replace(name, "NAME"), c) for f, (c, _) in result.items())
                kinds = {}
                for f, (c, pairs) in result.items():
                    for klass, la, lb in pairs:
                        key = (f.replace(name, "NAME"), kind_of(klass, la, lb))
                        kinds[key] = kinds.get(key, 0) + 1
                odd = sum(n for (f, k), n in kinds.items() if k not in ACCEPTED and k != "spacing")
                print("  %-3s t%d against %-3s t%d %s: total %d (%s)%s%s" % (
                    tb, nb, ta, na, r, probe_speed_diffs.total(result), counts,
                    "  " + ", ".join("%s %s %d" % (f, k, n) for (f, k), n in sorted(kinds.items())) if kinds else "",
                    "  NOT ACCEPTED %d" % odd if odd else ""))
                if show:
                    for f, (c, pairs) in result.items():
                        for klass, la, lb in pairs[:show]:
                            print("      [%s %s] %s | %s" % (f.replace(name, "NAME"), kind_of(klass, la, lb), la[:100], lb[:100]))


if __name__ == "__main__":
    main(sys.argv[1:])
