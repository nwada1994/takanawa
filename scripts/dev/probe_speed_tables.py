"""Markdown tables of the timing runs of the step P-0 speed survey.

    env/bin/python scripts/dev/probe_speed_tables.py [--memory] RESULTS.jsonl [RESULTS.jsonl ...]

Reads the lines of probe_speed_run.py / probe_speed_shelxl.py.  Per input and thread count:
the number of runs, the wall time (median, min-max), the start-up (wall - `Total elapsed time`),
the elapsed time of the run, the rows of the Time profile that takanawa writes, and what the
profile does not hold (elapsed - the sum of its rows).  The load cell is the 1-minute load average before each run,
and (step P-3) the largest %CPU of another process just before it.  `--memory` prints instead the peak RSS and the
peak physical footprint of the run's own process (median, min-max) and, for a forked run, the workers' peak RSS
summed (probe_speed_proto.py's `worker_maxrss_sum_mib`: shared pages counted once per process).
"""

from __future__ import annotations

import collections
import json
import statistics
import sys

ROWS = ("Read and process instructions", "Read intensity data, sort/merge etc.",
        "Structure factors and derivatives", "Solve l.s. equations", "Fourier summations")


def memory(groups):
    print("| input | -t | config | runs | maxrss MiB (median, min-max) | footprint MiB (median, min-max) | workers' maxrss summed MiB | parent + workers' maxrss MiB |")
    print("|---|---:|---|---:|---|---|---:|---:|")
    for (name, threads, tag), rs in groups.items():
        def cell(key):
            v = [r[key] for r in rs if r.get(key) is not None]
            return "%.0f (%.0f-%.0f)" % (statistics.median(v), min(v), max(v)) if v else "-"
        workers = [r["proto"]["dne"]["worker_maxrss_sum_mib"] for r in rs if r.get("proto", {}).get("dne", {}).get("forked")]
        parent = statistics.median(r["maxrss_mib"] for r in rs)
        print("| %s | %d | %s | %d | %s | %s | %s | %s |" % (
            name, threads, tag, len(rs), cell("maxrss_mib"), cell("footprint_mib"),
            "%.0f" % statistics.median(workers) if workers else "-",
            "%.0f" % (parent + statistics.median(workers)) if workers else "-"))


def main(paths):
    show_memory = "--memory" in paths
    paths = [p for p in paths if p != "--memory"]
    groups = collections.OrderedDict()
    for path in paths:
        for line in open(path):
            r = json.loads(line)
            groups.setdefault((r["name"], r["threads"], r.get("tag", "")), []).append(r)
    if show_memory:
        return memory(groups)
    print("| input | -t | runs | wall s (median, min-max) | start-up s | elapsed s | read+instr | read data | SF+deriv | solve | Fourier | not in profile | load before |")
    print("|---|---:|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---|")
    for (name, threads, tag), rs in groups.items():
        wall = [r["wall"] for r in rs]
        elapsed = statistics.median(r["elapsed"] or 0 for r in rs)
        profile = {k: statistics.median(r["profile"].get(k, 0) for r in rs) for k in ROWS}
        loads = ",".join("%.1f" % r["load_before"] for r in rs)
        if any(r.get("other_cpu") is not None for r in rs):
            loads += " / other %s%%" % ",".join("%.0f" % (r.get("other_cpu") or 0) for r in rs)
        cells = [name + (" " + tag if tag else ""), "%d" % threads, "%d" % len(rs),
                 "%.2f (%.2f-%.2f)" % (statistics.median(wall), min(wall), max(wall)),
                 "%.2f" % statistics.median(r["wall"] - (r["elapsed"] or 0) for r in rs), "%.2f" % elapsed]
        cells += ["%.2f" % profile[k] for k in ROWS]
        cells += ["%.2f" % statistics.median((r["elapsed"] or 0) - r["profile_sum"] for r in rs), loads]
        print("| " + " | ".join(cells) + " |")


if __name__ == "__main__":
    main(sys.argv[1:])
