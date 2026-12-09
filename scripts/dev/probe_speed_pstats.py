"""Show a cProfile file for the step P-0 speed survey.

    env/bin/python scripts/dev/probe_speed_pstats.py PROF [--top N] [--callees FUNC] [--tottime]

Prints the top N functions by cumulative time (or by own time with --tottime), as one line each
(cumulative s, own s, calls, file:line function).  With --callees FUNC (a substring of
"file:line(name)") it prints, for each function that matches, the time spent in each function it
calls, so a call tree can be walked from the top of the run to the cycle.
"""

from __future__ import annotations

import argparse
import pstats


def label(key):
    path, line, name = key
    short = path
    for marker in ("/src/takanawa/", "/site-packages/", "/lib/python3.14/"):
        if marker in path:
            short = path.split(marker, 1)[1]
            if marker == "/src/takanawa/":
                short = "takanawa/" + short
            break
    return "%s:%d(%s)" % (short, line, name)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("prof")
    parser.add_argument("--top", type=int, default=40)
    parser.add_argument("--callees")
    parser.add_argument("--tottime", action="store_true")
    args = parser.parse_args(argv)
    stats = pstats.Stats(args.prof)
    table = stats.stats    # key -> (cc, nc, tt, ct, callers)
    total = max(v[3] for v in table.values())
    print("total (largest cumulative): %.2f s" % total)
    if args.callees:
        for key, (cc, nc, tt, ct, callers) in table.items():
            if args.callees in label(key):
                print("\n%s  cum %.2f own %.2f calls %d" % (label(key), ct, tt, nc))
                rows = []
                for other, (occ, onc, ott, oct_, ocallers) in table.items():
                    if key in ocallers:
                        c_cc, c_nc, c_tt, c_ct = ocallers[key]
                        rows.append((c_ct, c_tt, c_nc, label(other)))
                for c_ct, c_tt, c_nc, name in sorted(rows, reverse=True)[:args.top]:
                    print("  %8.2f %8.2f %8d  %s" % (c_ct, c_tt, c_nc, name))
        return
    index = 2 if args.tottime else 3
    rows = sorted(table.items(), key=lambda item: item[1][index], reverse=True)[:args.top]
    for key, (cc, nc, tt, ct, callers) in rows:
        print("%8.2f %8.2f %9d  %s" % (ct, tt, nc, label(key)))


if __name__ == "__main__":
    main()
