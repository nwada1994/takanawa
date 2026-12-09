"""Compare the outputs of two takanawa runs for the step P-0 speed survey.

    env/bin/python scripts/dev/probe_speed_compare.py DIR_A DIR_B NAME

The .res, .lst, .fcf and stdout.txt (if any) of the two folders are compared line by line after
`compare_binary.normal_lines` took the clock, the date, the elapsed time, the memory and the
time-profile rows out.  Prints the number of differing lines per file and the first few of them.
"""

from __future__ import annotations

import difflib
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from compare_binary import normal_lines, read_text      # noqa: E402


def lines_of(path):
    """normal_lines, with the padding of the elapsed-time field (its width follows the number of digits) removed."""
    return [" ".join(line.split()) if "Total elapsed time" in line else line
            for line in normal_lines(read_text(path))]


def exact_diff(x, y):
    """The lines that differ, as "- line" / "+ line" (the lines of a unified diff without its headers).  Made with
    SequenceMatcher(autojunk=False): difflib.unified_diff takes the lines that occur often (blank lines, the
    cycle tables' rows) for junk in a file of more than 200 lines and then reports lines that are the same
    (step P-3 found this in a .lst of 1400 lines: 78 lines against the 14 that differ)."""
    diff = []
    for tag, i1, i2, j1, j2 in difflib.SequenceMatcher(None, x, y, autojunk=False).get_opcodes():
        if tag != "equal":
            diff += ["-" + line for line in x[i1:i2]] + ["+" + line for line in y[j1:j2]]
    return diff


def main(argv):
    a, b, name = Path(argv[0]), Path(argv[1]), argv[2]
    total = 0
    for filename in (name + ".res", name + ".lst", name + ".fcf", "stdout.txt"):
        if not (a / filename).exists() and not (b / filename).exists():
            continue
        x, y = lines_of(a / filename), lines_of(b / filename)
        diff = exact_diff(x, y)
        total += len(diff)
        print("%-16s %d differing lines (of %d)" % (filename, len(diff), len(x)))
        for line in diff[:int(argv[3]) if len(argv) > 3 else 6]:
            print("    " + line[:150])
    print("total differing lines: %d" % total)


if __name__ == "__main__":
    main(sys.argv[1:])
