"""Count and sort the differing lines of two takanawa output folders (step P-3).

    env/bin/python scripts/dev/probe_speed_diffs.py DIR_A DIR_B NAME [--show N]

The .res, .lst, .fcf and stdout.txt of the two folders are compared as probe_speed_compare.py does (the clock,
the date, the elapsed time, the memory and the time-profile rows taken out).  The number of differing lines is
the number of lines that differ on both sides (probe_speed_compare.exact_diff; difflib.unified_diff, which the first
versions of probe_speed_compare.py used, takes frequent lines for junk in a long file and counts too many).  Each pair of lines that
changed is sorted by what changed in it, token by token (the tokens are the words of the line):

    sign0    a printed zero with and without its minus sign (-0.000 and 0.000)
    name     a word that is not a number (an atom name), the numbers the same
    period   a number one unit away from the other (0.0000 and 1.0000: the same point of the lattice)
    last1    a number that differs by one in its last printed digit
    lastN    a number that differs by more than one in its last printed digit, the relative difference
             at most 1e-3
    other    anything else (also a line without a partner: only in one of the two)

A pair gets the classes of its tokens joined with '+'.  The two lines that name the number of threads (`Command line
parameters: ... -tN` and `Running N threads on M processors`) are made equal before the comparison: they differ
whenever two runs with different -t are compared, and say nothing about the numbers.  Importable: `diff_folders(a, b, name)` returns
{file: (n_lines_of_unified_diff, [(klass, line_a, line_b)])}.
"""

from __future__ import annotations

import difflib
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from probe_speed_compare import exact_diff, lines_of      # noqa: E402

THREAD_LINES = re.compile(r"Command line parameters:|Running\s+\d+ threads on\s+\d+ processors")
NUMBER = re.compile(r"^[+-]?(\d+\.\d*|\.\d+|\d+)$")


def lines_without_threads(path):
    return ["<the threads>" if THREAD_LINES.search(line) else line for line in lines_of(path)]


def decimals(token):
    return len(token.split(".")[1]) if "." in token else 0


def classify_token(a, b):
    if a == b:
        return None
    if NUMBER.match(a) and NUMBER.match(b):
        x, y = float(a), float(b)
        if x == y == 0.0:
            return "sign0"
        unit = 10.0 ** -max(decimals(a), decimals(b))
        if "." in a and "." in b and abs(abs(x - y) - 1.0) < unit / 2:
            return "period"
        steps = abs(x - y) / unit
        if steps < 1.5:
            return "last1"
        if abs(x - y) <= 1e-3 * max(abs(x), abs(y), 1e-300):
            return "lastN"
        return "other"
    if not NUMBER.match(a) and not NUMBER.match(b):
        return "name"
    return "other"


def classify_pair(a, b):
    ta, tb = a.split(), b.split()
    if len(ta) != len(tb):
        # a printed zero may carry a sign in one of them and make a different split ("-0.000" is one word, so no)
        return "other"
    kinds = sorted({k for k in (classify_token(x, y) for x, y in zip(ta, tb)) if k})
    return "+".join(kinds) if kinds else "spacing"


def diff_lines(x, y):
    """(number of lines of the unified diff, [(class, line_a, line_b)]) of two lists of lines."""
    count = len(exact_diff(x, y))
    pairs = []
    matcher = difflib.SequenceMatcher(None, x, y, autojunk=False)
    for tag, i1, i2, j1, j2 in matcher.get_opcodes():
        if tag == "equal":
            continue
        common = min(i2 - i1, j2 - j1)
        for k in range(common):
            pairs.append((classify_pair(x[i1 + k], y[j1 + k]), x[i1 + k], y[j1 + k]))
        for k in range(common, i2 - i1):
            pairs.append(("other", x[i1 + k], ""))
        for k in range(common, j2 - j1):
            pairs.append(("other", "", y[j1 + k]))
    return count, pairs


def diff_folders(a, b, name):
    a, b = Path(a), Path(b)
    result = {}
    for filename in (name + ".res", name + ".lst", name + ".fcf", "stdout.txt"):
        if not (a / filename).exists() and not (b / filename).exists():
            continue
        if not (a / filename).exists() or not (b / filename).exists():
            result[filename] = (-1, [("missing", str(a / filename), str(b / filename))])
            continue
        result[filename] = diff_lines(lines_without_threads(a / filename), lines_without_threads(b / filename))
    return result


def total(result):
    return sum(max(n, 0) for n, _ in result.values())


def main(argv):
    a, b, name = argv[0], argv[1], argv[2]
    show = int(argv[argv.index("--show") + 1]) if "--show" in argv else 3
    result = diff_folders(a, b, name)
    for filename, (count, pairs) in result.items():
        classes = {}
        for klass, la, lb in pairs:
            classes.setdefault(klass, []).append((la, lb))
        print("%-16s %d differing lines%s" % (filename, count, "" if not classes else ": " + ", ".join(
            "%s %d" % (k, len(v)) for k, v in sorted(classes.items()))))
        for klass, items in sorted(classes.items()):
            for la, lb in items[:show]:
                print("    [%s] A: %s" % (klass, la[:110]))
                print("    [%s] B: %s" % (klass, lb[:110]))
    print("total differing lines: %d" % total(result))


if __name__ == "__main__":
    main(sys.argv[1:])
