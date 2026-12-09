"""Compare warning-free synthetic runs against the branch base."""

from pathlib import Path
import os
import re
import subprocess
import sys

SOURCE = Path(str(Path.home()) + "/claude/takanawa/out/listing-survey")
WORK = Path("out/warnings/unchanged").resolve()
BASE = Path("out/warnings/base/src").resolve()
CURRENT = Path("src").resolve()
CASES = ("names_long", "noncentro_bond", "more3", "noncentro", "more1",
         "names", "ls0_more3", "more0", "centro", "bond", "bond_h",
         "bond_ls0", "dfix_only", "dang_only", "list4_only")


def stable(data):
    omit = ("created by takanawa", " started at ", "Maximum memory for data reduction",
            "Memory required =", "Total elapsed time:")
    return b"\n".join(re.sub(rb" at \d\d:\d\d:\d\d$", b" at <time>", line)
                       for line in data.splitlines() if not any(
                           token.encode() in line for token in omit))


def main():
    for case in sys.argv[1:] or CASES:
        source = SOURCE / case / "shelxl"
        output = {}
        for version, code in (("base", BASE), ("current", CURRENT)):
            dest = WORK / case / version
            dest.mkdir(parents=True, exist_ok=True)
            for ext in ("ins", "hkl"):
                (dest / ("t." + ext)).write_bytes((source / ("t." + ext)).read_bytes())
            env = dict(os.environ, PYTHONPATH=str(code))
            proc = subprocess.run([sys.executable, "-m", "takanawa", "t", "-t1"],
                                  cwd=dest, env=env, capture_output=True)
            (dest / "stdout.txt").write_bytes(proc.stdout)
            output[version] = {ext: (dest / ("t." + ext)).read_bytes()
                               for ext in ("res", "lst", "fcf")}
            output[version]["stdout"] = proc.stdout
            output[version]["returncode"] = proc.returncode
        print(case, "return", output["base"]["returncode"], output["current"]["returncode"],
              "warnings", [line.decode("latin-1") for line in output["current"]["stdout"].splitlines()
                           if b"** Warning:" in line],
              "matches", {ext: stable(output["base"][ext]) == stable(output["current"][ext])
                          for ext in ("res", "lst", "fcf", "stdout")}, flush=True)


if __name__ == "__main__":
    main()
