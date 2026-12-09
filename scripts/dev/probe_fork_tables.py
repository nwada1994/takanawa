"""The speed table of the step P-4a timing runs (probe_speed_run.py records).

    env/bin/python scripts/dev/probe_fork_tables.py RESULTS.jsonl

One row for each NAME and -t (0: no -t): the runs of the main checkout's takanawa (tag m) and of this branch's (tag f)
that were made, the median wall time in seconds (the minimum and maximum in brackets when there are several runs),
the ratio f / m, the median `Total elapsed time` of name.lst, the peak RSS and peak physical footprint of the
process (the parent: the workers are not in them), the runs that waited for a quiet machine and the busiest other
process.
"""

import json
import statistics
import sys
from collections import defaultdict


def main(path):
    rows = defaultdict(list)
    for line in open(path):
        r = json.loads(line)
        rows[(r["name"], r["threads"], r["tag"])].append(r)

    def cell(runs, key):
        values = [r[key] for r in runs if r[key] is not None]
        if not values:
            return "-"
        text = "%.2f" % statistics.median(values)
        if len(values) > 1:
            text += " (%.2f-%.2f)" % (min(values), max(values))
        return text
    print("%-9s %2s | %-22s | %-22s | %6s | %-14s %-14s | %-12s %-12s | exits waits busiest" % (
        "name", "t", "m wall", "f wall", "f/m", "m elapsed", "f elapsed", "m rss/fp", "f rss/fp"))
    for name, t in sorted({(k[0], k[1]) for k in rows}, key=lambda k: (k[0], -k[1] if k[1] else 99)):
        m, f = rows.get((name, t, "m"), []), rows.get((name, t, "f"), [])
        ratio = (statistics.median(r["wall"] for r in f) / statistics.median(r["wall"] for r in m)) if m and f else float("nan")
        other = max((r["other_cpu"] or 0 for r in m + f), default=0)
        print("%-9s %2d | %-22s | %-22s | %6.3f | %-14s %-14s | %-12s %-12s | %s %d %.0f" % (
            name, t, cell(m, "wall"), cell(f, "wall"), ratio, cell(m, "elapsed"), cell(f, "elapsed"),
            "%s/%s" % (cell([{"a": r["maxrss_mib"]} for r in m], "a").split(" ")[0],
                       cell([{"a": r["footprint_mib"]} for r in m], "a").split(" ")[0]),
            "%s/%s" % (cell([{"a": r["maxrss_mib"]} for r in f], "a").split(" ")[0],
                       cell([{"a": r["footprint_mib"]} for r in f], "a").split(" ")[0]),
            "".join(str(r["exit"]) for r in m + f)[:6], sum(r["waits"] for r in m + f), other))


if __name__ == "__main__":
    main(sys.argv[1])
