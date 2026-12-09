"""Does the fork prototype of step P-0/P-3 work on this platform (Linux in GitHub Actions)?

    python scripts/dev/probe_speed_linux.py WORKDIR NAME [NAME...]

NAME is a COD number (tests/data/cod/NAME.cif).  The inputs are made as probe_speed_prepare.py makes them,
then each is run by

    m1   `takanawa NAME -t1`            m4   `takanawa NAME -t4`
    f4   the fork prototype with 4 workers, `-t4` (probe_speed_proto.py --fork 4)

each in a folder of its own with a time limit.  Printed: the platform, the OpenBLAS libraries the process has
loaded (where the workers' BLAS threads are set), for each run the exit status and the seconds, whether the
workers' BLAS had one thread, the number of forked builds, the fork warning, and the number and the kinds of
the differing lines of m4 against f4, m1 against m4 and m1 against f4 (probe_speed_diffs.py).  Exits 1 when a
run stops with an error or a time limit, when a worker's BLAS did not have one thread, or when no build was
forked.  A difference between the outputs is not an error here: it is counted.
"""

from __future__ import annotations

import json
import os
import platform
import shutil
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
LIMIT = 900


def run(command, folder, name, threads):
    env = dict(os.environ, PYTHONPATH=str(HERE.parents[1] / "src"))
    started = time.perf_counter()
    try:
        with open(folder / "stdout.txt", "w", encoding="latin-1") as out, open(folder / "stderr.txt", "w") as err:
            p = subprocess.run(command + [name, "-t%d" % threads], cwd=folder, env=env, stdout=out, stderr=err,
                               timeout=LIMIT)
        status = p.returncode
    except subprocess.TimeoutExpired:
        status = "timeout"
    return status, time.perf_counter() - started


def main(argv):
    work, names = Path(argv[0]).resolve(), argv[1:]
    import numpy
    import probe_speed_diffs
    import probe_speed_prepare
    import probe_speed_proto
    print("platform %s, python %s, numpy %s, cpus %s" % (platform.platform(), platform.python_version(),
                                                         numpy.__version__, os.cpu_count()))
    numpy.ones((300, 300)).T @ numpy.ones((300, 300))
    print("OpenBLAS libraries loaded: %s" % probe_speed_proto.openblas_libraries())
    try:
        import threadpoolctl
        print("threadpoolctl %s: %s" % (threadpoolctl.__version__, threadpoolctl.threadpool_info()))
    except ImportError:
        print("threadpoolctl: not installed")
    work.mkdir(parents=True, exist_ok=True)
    probe_speed_prepare.main([str(work / "in")] + names)
    failures = []
    runs = (("m1", [sys.executable, "-m", "takanawa.cli"], 1),
            ("m4", [sys.executable, "-m", "takanawa.cli"], 4),
            ("f4", [sys.executable, str(HERE / "probe_speed_proto.py"), "--fork", "4"], 4))
    for name in names:
        folders = {}
        for label, command, threads in runs:
            folder = work / ("%s_%s" % (name, label))
            if folder.exists():
                shutil.rmtree(folder)
            folder.mkdir(parents=True)
            for suffix in (".ins", ".hkl"):
                shutil.copy(work / "in" / name / (name + suffix), folder / (name + suffix))
            status, seconds = run(command, folder, name, threads)
            folders[label] = folder
            line = "%s %s: exit %s, %.1f s" % (name, label, status, seconds)
            if status != 0:
                failures.append("%s %s: exit %s" % (name, label, status))
                line += "; stderr: " + " | ".join((folder / "stderr.txt").read_text().strip().splitlines()[-4:])
            info_path = folder / "proto_info.json"
            if info_path.exists():
                info = json.loads(info_path.read_text())
                dne = info.get("dne", {})
                line += "; forked builds %s, workers' BLAS threads %s, fork warning %s, BLAS %s" % (
                    dne.get("forked"), info.get("worker_blas_threads"), info.get("fork_warnings"),
                    info.get("blas_libraries_parent"))
                if info.get("worker_blas_threads") != [1] or not dne.get("forked"):
                    failures.append("%s %s: the workers' BLAS threads %s, forked builds %s" % (
                        name, label, info.get("worker_blas_threads"), dne.get("forked")))
            print(line, flush=True)
        for a, b in (("m4", "f4"), ("m1", "m4"), ("m1", "f4")):
            result = probe_speed_diffs.diff_folders(folders[a], folders[b], name)
            kinds = {}
            for filename, (count, pairs) in result.items():
                for klass, _, _ in pairs:
                    kinds[(filename.replace(name, "NAME"), klass)] = kinds.get((filename.replace(name, "NAME"), klass), 0) + 1
            print("%s %s against %s: %d differing lines %s" % (
                name, b, a, probe_speed_diffs.total(result), dict(sorted(kinds.items())) if kinds else ""), flush=True)
            shown = {}
            for filename, (count, pairs) in result.items():
                if not filename.endswith(".lst"):
                    continue
                for klass, la, lb in pairs:
                    if shown.get(klass, 0) < 2:
                        shown[klass] = shown.get(klass, 0) + 1
                        print("    [%s] %s | %s" % (klass, la[:100], lb[:100]), flush=True)
    if failures:
        print("FAILED: " + "; ".join(failures))
        return 1
    print("no run stopped, and the workers' BLAS had one thread in every forked build")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
