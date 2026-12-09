"""Run a takanawa command and count the processes it forks (step P-4a: the PyInstaller executable has no record).

    env/bin/python scripts/dev/probe_fork_frozen.py FOLDER NAME THREADS COMMAND...

FOLDER holds NAME.ins and NAME.hkl.  `COMMAND NAME -tTHREADS` (THREADS 0: no -t) is run there; while it runs, `ps` is
sampled every few milliseconds and the child processes of the command are counted.  Prints the largest number of
children at one moment, the number of different child pids seen, and the exit code.  A sample sees a worker that has
lived long enough (a worker of a small structure lives some 50 ms), so the count is a lower bound; zero means that no
worker was seen.
"""

import subprocess
import sys
import time


def children(root):
    out = subprocess.run(["ps", "-axo", "pid=,ppid="], capture_output=True, text=True).stdout
    table = {}
    for line in out.splitlines():
        parts = line.split()
        if len(parts) == 2:
            table.setdefault(int(parts[1]), []).append(int(parts[0]))
    found, todo = set(), [root]
    while todo:
        for pid in table.get(todo.pop(), ()):
            if pid not in found:
                found.add(pid)
                todo.append(pid)
    return found


def main(argv):
    folder, name, threads, command = argv[0], argv[1], int(argv[2]), argv[3:]
    process = subprocess.Popen(command + [name] + (["-t%d" % threads] if threads else []), cwd=folder,
                               stdout=subprocess.DEVNULL, stderr=subprocess.PIPE)
    seen, most, samples = set(), 0, 0
    while process.poll() is None:
        now = children(process.pid)
        seen |= now
        most = max(most, len(now))
        samples += 1
        time.sleep(0.003)
    error = process.stderr.read().decode(errors="replace")
    print("samples %d, most children at once %d, different child pids %d, exit %s, stderr %r" % (
        samples, most, len(seen), process.returncode, error[:200]))


if __name__ == "__main__":
    main(sys.argv[1:])
