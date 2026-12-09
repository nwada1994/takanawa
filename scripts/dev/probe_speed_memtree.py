"""Peak memory of a takanawa run and of all the processes it forks (macOS; step P-3).

    env/bin/python scripts/dev/probe_speed_memtree.py INDIR OUTDIR RESULTS NAME THREADS TAG [--cmd "CMD ..."]
        [--foot-every N]

INDIR/NAME/NAME.{ins,hkl} is copied into OUTDIR/NAME_tN_TAG/ and `CMD NAME -tN` (default: this python
-m takanawa.cli) is run there, as probe_speed_run.py does.  While it runs, the process tree below it is sampled:
every second the RSS of all the processes (`ps`), every Nth second (--foot-every, default 3) the physical footprint of all of them
(`footprint`: the pages that the process owns; a page of an anonymous shared map is counted by each process
that has touched it).  One JSON line goes to RESULTS: the peaks of the sums and the number of processes at the
peak, the peak of the sum of the processes other than the root, the wall time.  The sampling takes a little
CPU: this run is for the memory, not for the time.
"""

from __future__ import annotations

import json
import os
import re
import shlex
import shutil
import subprocess
import sys
import time
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
FOOT = re.compile(r"\[(\d+)\]: 64-bit\s+Footprint: ([\d.]+) (KB|MB|GB)")


def tree(root):
    out = subprocess.run(["ps", "-axo", "pid=,ppid=,rss="], capture_output=True, text=True).stdout
    rows = {}
    for line in out.splitlines():
        parts = line.split()
        if len(parts) == 3:
            rows[int(parts[0])] = (int(parts[1]), int(parts[2]))
    members = {root} if root in rows else set()
    grew = True
    while grew:
        grew = False
        for pid, (ppid, _) in rows.items():
            if ppid in members and pid not in members:
                members.add(pid)
                grew = True
    return {pid: rows[pid][1] / 1024.0 for pid in members}       # MiB


def footprints(pids):
    if not pids:
        return {}
    out = subprocess.run(["footprint"] + [a for p in pids for a in ("-p", str(p))], capture_output=True, text=True).stdout
    scale = {"KB": 1 / 1024.0, "MB": 1.0, "GB": 1024.0}
    return {int(m.group(1)): float(m.group(2)) * scale[m.group(3)] for m in FOOT.finditer(out)}


def main(argv):
    indir, outdir, results, name, threads, tag = Path(argv[0]).resolve(), Path(argv[1]).resolve(), argv[2], argv[3], int(argv[4]), argv[5]
    command = shlex.split(argv[argv.index("--cmd") + 1]) if "--cmd" in argv else [sys.executable, "-m", "takanawa.cli"]
    foot_every = int(argv[argv.index("--foot-every") + 1]) if "--foot-every" in argv else 3
    folder = outdir / ("%s_t%d_%s" % (name, threads, tag))
    if folder.exists():
        shutil.rmtree(folder)
    folder.mkdir(parents=True)
    for suffix in (".ins", ".hkl"):
        shutil.copy(indir / name / (name + suffix), folder / (name + suffix))
    env = dict(os.environ, PYTHONPATH=str(REPO / "src"))
    started = time.perf_counter()
    with open(folder / "stdout.txt", "w", encoding="latin-1") as out:
        child = subprocess.Popen(command + [name, "-t%d" % threads], cwd=folder, env=env, stdout=out, stderr=subprocess.STDOUT)
        peak = {"rss_sum": 0.0, "rss_processes": 0, "rss_others": 0.0, "foot_sum": 0.0, "foot_processes": 0,
                "foot_others": 0.0, "root_rss": 0.0}
        tick = 0
        while child.poll() is None:
            members = tree(child.pid)
            total = sum(members.values())
            if total > peak["rss_sum"]:
                peak.update(rss_sum=total, rss_processes=len(members))
            peak["rss_others"] = max(peak["rss_others"], total - members.get(child.pid, 0.0))
            peak["root_rss"] = max(peak["root_rss"], members.get(child.pid, 0.0))
            if tick % foot_every == 0:
                foot = footprints(sorted(members))
                total = sum(foot.values())
                if total > peak["foot_sum"]:
                    peak.update(foot_sum=total, foot_processes=len(foot))
                peak["foot_others"] = max(peak["foot_others"], total - foot.get(child.pid, 0.0))
            tick += 1
            time.sleep(1)
    record = {"name": name, "threads": threads, "tag": tag, "exit": child.returncode,
              "wall": round(time.perf_counter() - started, 2), "folder": str(folder)}
    record.update({k: round(v, 1) if isinstance(v, float) else v for k, v in peak.items()})
    with open(results, "a") as f:
        f.write(json.dumps(record) + "\n")
    print(json.dumps(record), flush=True)


if __name__ == "__main__":
    main(sys.argv[1:])
