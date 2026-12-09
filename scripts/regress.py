"""Refine deposited structures and compare with their CIF (development tool).

    env/bin/python scripts/regress.py [tests/data/X.cif ...] [-n cycles]
"""

import argparse
import sys
from pathlib import Path

from takanawa.dev import cifref, regression


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("cif", nargs="*", help="default: tests/data/*.cif")
    parser.add_argument("-n", "--cycles", type=int, default=3)
    parser.add_argument("--weighting-b", choices=("smtbx", "fo-scale"), default="smtbx")
    parser.add_argument("--merge-sigma", choices=("shelx", "internal", "counting"),
                        help="shelx (default) or cctbx's gaussian merging with the "
                        "internal/counting sigma")
    parser.add_argument("--clip", choices=("after-merge", "before-merge"))
    parser.add_argument("--fix-restrained", action="store_true",
                        help="hold restrained atoms fixed and drop the restraints "
                        "(tests the data term against SHELXL's converged model)")
    parser.add_argument("--report", help="also write the tables to this file")
    args = parser.parse_args(argv)

    paths = args.cif or sorted(Path("tests/data").glob("*.cif"))
    if not paths:
        print("no CIF given and none in tests/data", file=sys.stderr)
        return 1
    overrides = {}
    if args.merge_sigma in ("internal", "counting"):
        overrides["merge_algorithm"] = "gaussian"
        overrides["merge_internal_variance"] = args.merge_sigma == "internal"
    if args.clip is not None:
        overrides["clip_before_merging"] = args.clip == "before-merge"
    reports = []
    for path in paths:
        for deposit in cifref.read_deposits(path):
            def progress(c):
                print("  cycle %d: R1 %.4f wR2 %.4f GooF %.4f shift/su %s (%.1f s)"
                      % (c.number, c.stats.r1_gt, c.stats.wr2, c.stats.goof,
                         "-" if c.max_shift_over_su is None
                         else "%.3f" % c.max_shift_over_su, c.seconds),
                      file=sys.stderr, flush=True)
            print("%s: refining %d cycles" % (deposit.name, args.cycles),
                  file=sys.stderr, flush=True)
            result = regression.run_case(
                deposit, n_cycles=args.cycles, weighting_b=args.weighting_b,
                callback=progress,
                restrained="fixed" if args.fix_restrained else "as-is", **overrides)
            text = regression.format_result(result)
            print(text, flush=True)
            reports.append(text)
    if args.report:
        Path(args.report).parent.mkdir(parents=True, exist_ok=True)
        Path(args.report).write_text("\n".join(reports))
    return 0


if __name__ == "__main__":
    sys.exit(main())
