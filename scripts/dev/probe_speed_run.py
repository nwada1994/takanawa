"""Time takanawa runs for the step P-0 speed survey; one JSON line per run.

    PYTHONPATH=src env/bin/python scripts/dev/probe_speed_run.py INDIR OUTDIR RESULTS NAME:THREADS[:REPEATS]...
        [--cmd "CMD ..."] [--tag TAG]

INDIR/NAME/NAME.{ins,hkl} (from probe_speed_prepare.py) is copied into a fresh folder
OUTDIR/NAME_tN_rK_TAG/ and the command (default: this python, `-m takanawa.cli`, with this checkout's src)
is run there with `NAME -tN`.  Recorded: the wall time of the whole process, the CPU time of the child
(user, system), its peak RSS (of this child only: `os.wait4`; getrusage(RUSAGE_CHILDREN) gives the largest
of all the children so far, which makes the later runs of one invocation show the peak of an earlier, larger
one), on macOS also its peak physical footprint (`/usr/bin/time -l`: the RSS there contains the large blocks
that malloc keeps as reusable, which the footprint does not), the 1-minute load average before the run, on
macOS the largest %CPU of any other process just before the run (`top -l 2`, second sample; `--no-top` leaves
it out; `--wait-quiet PCT` waits, up to 5 minutes, while it is above PCT; step P-3), the rows of the `Time profile` and the `Total elapsed time` of name.lst, the final R1 line.
Runs are sequential.  THREADS 0 runs the command without `-t` (step P-4a).  `--proto-info` copies the `proto_info.json` of probe_speed_proto.py into the record.
"""

from __future__ import annotations

import argparse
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
PROFILE_ROW = re.compile(r"^\s+(\d+\.\d\d): (.+?)\s*$")
ELAPSED = re.compile(r"Total elapsed time:\s+(\d+\.\d+) secs")
FINAL_R1 = re.compile(r"^ R1 = .*Fo > 4sig\(Fo\) and .* for all +(\d+) data\s*$")


def busiest_other():
    """(%CPU, command) of the busiest process other than `top` itself, in the second sample of `top -l 2`."""
    try:
        out = subprocess.run(["top", "-l", "2", "-s", "1", "-n", "6", "-o", "cpu", "-stats", "pid,command,cpu"],
                             capture_output=True, text=True, timeout=30).stdout
    except (OSError, subprocess.SubprocessError):
        return None, None
    sample = out.split("PID")[-1]
    best = (0.0, "")
    for line in sample.splitlines():
        m = re.match(r"^\s*(\d+)\s+(.+?)\s+(\d+(?:\.\d+)?)\s*$", line)
        if m and m.group(2).strip() != "top" and float(m.group(3)) > best[0]:
            best = (float(m.group(3)), m.group(2).strip())
    return best


def parse_lst(path):
    profile, elapsed, r1 = {}, None, None
    if not path.exists():
        return profile, elapsed, r1
    for line in path.read_text(encoding="latin-1").splitlines():
        m = PROFILE_ROW.match(line)
        if m:
            profile[m.group(2)] = float(m.group(1))
        m = ELAPSED.search(line)
        if m:
            elapsed = float(m.group(1))
        if FINAL_R1.match(line):
            r1 = line.strip()
    return profile, elapsed, r1


def one_run(command, indir, outdir, name, threads, repeat, tag, check_top=True, proto_info=False, wait_quiet=None,
            src=None):
    folder = outdir / ("%s_t%d_r%d%s" % (name, threads, repeat, "_" + tag if tag else ""))
    if folder.exists():
        shutil.rmtree(folder)
    folder.mkdir(parents=True)
    for suffix in (".ins", ".hkl"):
        shutil.copy(indir / name / (name + suffix), folder / (name + suffix))
    env = dict(os.environ, PYTHONPATH=str(src or REPO / "src"))
    other_cpu, other_cmd = busiest_other() if check_top and sys.platform == "darwin" else (None, None)
    waits = 0
    while wait_quiet is not None and other_cpu is not None and other_cpu > wait_quiet and waits < 15:
        waits += 1
        time.sleep(20)
        other_cpu, other_cmd = busiest_other()
    load = os.getloadavg()[0]
    timed = []
    if sys.platform == "darwin" and os.path.exists("/usr/bin/time"):
        timed = ["/usr/bin/time", "-l", "-o", str(folder / "time.txt")]
    started = time.perf_counter()
    with open(folder / "stdout.txt", "w", encoding="latin-1") as out:
        child = subprocess.Popen(timed + command + [name] + (["-t%d" % threads] if threads else []), cwd=folder, env=env,
                                 stdout=out, stderr=subprocess.STDOUT)
        _, status, usage = os.wait4(child.pid, 0)
    wall = time.perf_counter() - started
    child.returncode = os.waitstatus_to_exitcode(status)
    footprint = None
    if timed and (folder / "time.txt").exists():
        m = re.search(r"^\s*(\d+)\s+peak memory footprint", (folder / "time.txt").read_text(), re.M)
        footprint = round(int(m.group(1)) / 2 ** 20, 1) if m else None
    profile, elapsed, r1 = parse_lst(folder / (name + ".lst"))
    record = {
        "name": name, "threads": threads, "repeat": repeat, "tag": tag, "exit": child.returncode,
        "wall": round(wall, 3), "load_before": round(load, 2), "other_cpu": other_cpu, "other_cmd": other_cmd, "waits": waits,
        "user": round(usage.ru_utime, 2), "sys": round(usage.ru_stime, 2),
        "maxrss_mib": round(usage.ru_maxrss / 2 ** 20, 1) if sys.platform == "darwin" else round(usage.ru_maxrss / 1024, 1),
        "footprint_mib": footprint,
        "profile": profile, "profile_sum": round(sum(profile.values()), 2),
        "elapsed": elapsed, "r1": r1, "folder": str(folder),
    }
    if proto_info and (folder / "proto_info.json").exists():
        record["proto"] = json.loads((folder / "proto_info.json").read_text())
    return record


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("indir")
    parser.add_argument("outdir")
    parser.add_argument("results")
    parser.add_argument("jobs", nargs="+", help="NAME:THREADS[:REPEATS]")
    parser.add_argument("--cmd", help="the command (default: this python -m takanawa.cli)")
    parser.add_argument("--tag", default="")
    parser.add_argument("--src", help="the src folder of the product to run (default: this checkout's; step P-4a)")
    parser.add_argument("--repeat-offset", type=int, default=0, help="number the repeats from this number + 1 (step P-4a)")
    parser.add_argument("--no-top", action="store_true", help="do not look for the busiest other process")
    parser.add_argument("--wait-quiet", type=float, default=None, help="wait while another process uses more %%CPU than this")
    parser.add_argument("--proto-info", action="store_true", help="copy proto_info.json into the record")
    args = parser.parse_args(argv)
    command = shlex.split(args.cmd) if args.cmd else [sys.executable, "-m", "takanawa.cli"]
    indir, outdir = Path(args.indir).resolve(), Path(args.outdir).resolve()
    outdir.mkdir(parents=True, exist_ok=True)
    for job in args.jobs:
        parts = job.split(":")
        name, threads = parts[0], int(parts[1])
        repeats = int(parts[2]) if len(parts) > 2 else 1
        for k in range(args.repeat_offset + 1, args.repeat_offset + repeats + 1):
            record = one_run(command, indir, outdir, name, threads, k, args.tag, not args.no_top, args.proto_info,
                                args.wait_quiet, Path(args.src) if args.src else None)
            with open(args.results, "a") as f:
                f.write(json.dumps(record) + "\n")
            print("%s t%d r%d%s: wall %.2f elapsed %s profile_sum %.2f load %.2f other %s maxrss %s footprint %s exit %s" % (
                name, threads, k, " " + args.tag if args.tag else "", record["wall"], record["elapsed"],
                record["profile_sum"], record["load_before"], record["other_cpu"], record["maxrss_mib"],
                record["footprint_mib"], record["exit"]), flush=True)


if __name__ == "__main__":
    main()
