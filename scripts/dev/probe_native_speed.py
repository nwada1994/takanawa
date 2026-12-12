"""Time runs with and without the C++ kernel on COD structures (wall seconds, the median), and compare .res and .fcf.

    python scripts/dev/probe_native_speed.py [REPEATS]
"""

import os
import statistics
import subprocess
import sys
import tempfile
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
NAMES = ["2243923", "1571068", "2244034", "2023249"]


def main():
    repeats = int(sys.argv[1]) if len(sys.argv) > 1 else 3
    with tempfile.TemporaryDirectory() as folder:
        folder = Path(folder)
        subprocess.run([sys.executable, str(ROOT / "scripts/dev/probe_speed_prepare.py"), str(folder / "in"), *NAMES],
                       check=True, stdout=subprocess.DEVNULL)
        print("cores", os.cpu_count())
        for name in NAMES:
            wall, text = {}, {}
            for native in ("0", "1"):
                d = folder / (name + native)
                d.mkdir()
                for suffix in (".ins", ".hkl"):
                    (d / (name + suffix)).write_bytes((folder / "in" / name / (name + suffix)).read_bytes())
                seconds = []
                for _ in range(repeats):
                    began = time.perf_counter()
                    subprocess.run([sys.executable, "-m", "takanawa.cli", name], cwd=d, check=True,
                                   env=dict(os.environ, TAKANAWA_NATIVE=native, PYTHONPATH=str(ROOT / "src")), stdout=subprocess.DEVNULL)
                    seconds.append(time.perf_counter() - began)
                wall[native] = statistics.median(seconds)
                text[native] = [line for s in (".res", ".fcf") if (d / (name + s)).exists()
                                for line in (d / (name + s)).read_text(encoding="latin-1").splitlines() if " at " not in line]
            different = sum(a != b for a, b in zip(text["0"], text["1"])) + abs(len(text["0"]) - len(text["1"]))
            print("%s  without %.2f  with %.2f  different lines of .res and .fcf: %d"
                  % (name, wall["0"], wall["1"], different), flush=True)


if __name__ == "__main__":
    main()
