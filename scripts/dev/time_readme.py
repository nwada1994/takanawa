"""The times of the README's table: takanawa and SHELXL on five structures, on a quiet Linux machine that runs shelxl itself.

    PYTHONPATH=src python scripts/dev/time_readme.py WORKDIR THREADS TAKANAWA [REPEATS]

TAKANAWA is the takanawa to time, e.g. the one of a release (WORKDIR must not be in the repository).  The inputs are those of
probe_speed_prepare.py (the deposited .res without ACTA).  Every input is run REPEATS times (5) by each program in turn, in a
fresh folder; the median, the smallest and the largest wall time are printed.  A run waits until the rest of the machine uses less
than 5 % of its processors, for two minutes at most (then it stops).  One run of each program before the first is not counted
(the executable unpacks itself).
"""

import re
import shutil
import statistics
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
NAMES = "2243923", "2244034", "2023249", "2333601", "2506278"
TEN_CYCLES = "2333601"        # (deposited with L.S. 20)


def busy(seconds=1.0):
    def read():
        f = [int(x) for x in open("/proc/stat").readline().split()[1:9]]
        return sum(f), f[3] + f[4]
    a, i = read()
    time.sleep(seconds)
    b, j = read()
    return 1 - (j - i) / (b - a)


def run(command, source, folder):
    for _ in range(120):
        if busy() < 0.05:
            break
    else:
        sys.exit("the machine is not quiet")
    shutil.rmtree(folder, ignore_errors=True)
    shutil.copytree(source, folder)
    start = time.perf_counter()
    done = subprocess.run(command, cwd=folder, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    seconds = time.perf_counter() - start
    text = (folder / (source.name + ".lst")).read_text(encoding="latin-1", errors="replace")
    r1 = re.findall(r"R1 =\s*(\S+) for .*?Fo > 4sig", text)
    if done.returncode or not r1:
        sys.exit("%s stopped in %s" % (command[0], folder))
    return seconds, r1[-1]


def main(work, threads, takanawa, repeats="5"):
    work = Path(work).resolve()
    subprocess.run([sys.executable, str(HERE / "probe_speed_prepare.py"), str(work / "in"), *NAMES], check=True)
    ins = work / "in" / TEN_CYCLES / (TEN_CYCLES + ".ins")
    text, n = re.subn(r"(?m)^L\.S\..*$", "L.S. 10", ins.read_text(encoding="latin-1"), count=1)
    assert n == 1
    ins.write_text(text, encoding="latin-1")
    programs = {"takanawa": takanawa, "shelxl": shutil.which("shelxl")}
    for key, program in programs.items():
        run([program, NAMES[0], "-t" + threads], work / "in" / NAMES[0], work / key)
    for name in NAMES:
        times, r1 = {key: [] for key in programs}, {}
        for _ in range(int(repeats)):
            for key, program in programs.items():
                seconds, r1[key] = run([program, name, "-t" + threads], work / "in" / name, work / key)
                times[key].append(seconds)
        print(name, *("%s %.2f (%.2f-%.2f)%s" % (key, statistics.median(t), min(t), max(t), "" if r1["takanawa"] == r1["shelxl"]
                                                 else "  R1 DIFFERS") for key, t in times.items()), sep="  ", flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
