"""Import time of takanawa's run, by module (step P-0 speed survey).

    PYTHONPATH=src env/bin/python scripts/dev/probe_speed_importtime.py FOLDER NAME [--top N]

Runs `python -X importtime -m takanawa.cli NAME -t1` in FOLDER (which holds NAME.ins and NAME.hkl), reads the
`import time:` lines from stderr, and prints (a) the wall time of the process, (b) the sum of the
top-level imports (the imports that no other import started), (c) the modules with the largest
cumulative time (self time, cumulative time, name).
"""

from __future__ import annotations

import re
import subprocess
import sys
import time

LINE = re.compile(r"^import time:\s+(\d+) \|\s+(\d+) \|(\s*)(\S+)")


def main(argv):
    folder, name = argv[0], argv[1]
    top = int(argv[argv.index("--top") + 1]) if "--top" in argv else 25
    started = time.perf_counter()
    result = subprocess.run([sys.executable, "-X", "importtime", "-m", "takanawa.cli", name, "-t1"], cwd=folder,
                            capture_output=True, text=True)
    wall = time.perf_counter() - started
    rows = []
    for line in result.stderr.splitlines():
        m = LINE.match(line)
        if m:
            rows.append((int(m.group(1)), int(m.group(2)), len(m.group(3)), m.group(4)))
    top_level = sum(cum for self_us, cum, depth, mod in rows if depth == 1)
    print("process wall %.2f s; imports found %d; sum of top-level imports (before and during the run) %.2f s" % (
        wall, len(rows), top_level / 1e6))
    print("%9s %10s  %s" % ("self ms", "cumul. ms", "module (depth)"))
    for self_us, cum, depth, mod in sorted(rows, key=lambda r: -r[1])[:top]:
        print("%9.1f %10.1f  %s (%d)" % (self_us / 1e3, cum / 1e3, mod, (depth - 1) // 2))
    # the heaviest by self time
    print("\nby self time:")
    for self_us, cum, depth, mod in sorted(rows, key=lambda r: -r[0])[:10]:
        print("%9.1f %10.1f  %s" % (self_us / 1e3, cum / 1e3, mod))


if __name__ == "__main__":
    main(sys.argv[1:])
