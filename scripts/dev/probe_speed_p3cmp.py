"""The output comparison table of the step P-3 timing runs.

    env/bin/python scripts/dev/probe_speed_p3cmp.py OUTDIR NAME [NAME...] [--show N]

OUTDIR holds the folders NAME_tN_rK_TAG that probe_speed_run.py made (TAG: m the product, a Accelerate,
f fork, fa fork and Accelerate).  For each NAME and each pair below (and each repeat K that both have) the
number of differing lines of the .res, .lst, .fcf and the standard output is printed, with the kinds of the
differing lines (probe_speed_diffs.py).

    against the product at the same -t:   a/t1, f/t8, a/t8, fa/t8 against m of that -t (f/t4 against m/t4)
    between the -t of one build:          m t1 | m t8, m t1 | m t4, m t4 | m t8, f t4 | f t8
"""

from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import probe_speed_diffs      # noqa: E402

PAIRS = (
    # (A, B): A = (tag, threads), B = (tag, threads); the lines of B against A
    (("m", 1), ("a", 1)), (("m", 8), ("f", 8)), (("m", 8), ("a", 8)), (("m", 8), ("fa", 8)), (("m", 4), ("f", 4)),
    (("m", 1), ("m", 8)), (("m", 1), ("m", 4)), (("m", 4), ("m", 8)), (("f", 4), ("f", 8)),
    (("m", 1), ("f", 8)), (("m", 1), ("fa", 8)),
)


def main(argv):
    out = Path(argv[0])
    show = int(argv[argv.index("--show") + 1]) if "--show" in argv else 0
    names = [a for i, a in enumerate(argv[1:], 1) if not a.startswith("--") and argv[i - 1] != "--show"]
    for name in names:
        print("== %s" % name)
        for (ta, na), (tb, nb) in PAIRS:
            repeats = ["r1", "r2", "r3", "r4", "r5"]
            for r in repeats:
                a = out / ("%s_t%d_%s_%s" % (name, na, r, ta))
                b = out / ("%s_t%d_%s_%s" % (name, nb, r, tb))
                if not (a.is_dir() and b.is_dir()):
                    continue
                result = probe_speed_diffs.diff_folders(a, b, name)
                counts = " ".join("%s %d" % (f.replace(name, "NAME"), c) for f, (c, _) in result.items())
                kinds = {}
                for f, (c, pairs) in result.items():
                    for klass, _, _ in pairs:
                        kinds[(f.replace(name, "NAME"), klass)] = kinds.get((f.replace(name, "NAME"), klass), 0) + 1
                print("  %-3s t%d against %-3s t%d %s: total %d (%s)%s" % (
                    tb, nb, ta, na, r, probe_speed_diffs.total(result), counts,
                    "  " + ", ".join("%s %s %d" % (f, k, n) for (f, k), n in sorted(kinds.items())) if kinds else ""))
                if show:
                    for f, (c, pairs) in result.items():
                        for klass, la, lb in pairs[:show]:
                            print("      [%s %s] %s | %s" % (f.replace(name, "NAME"), klass, la[:100], lb[:100]))


if __name__ == "__main__":
    main(sys.argv[1:])
