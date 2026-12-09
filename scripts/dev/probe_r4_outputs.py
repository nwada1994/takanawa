"""Step R-4: the outputs of two takanawa runs of one input (main and the branch) told apart by what differs (a line classifier on top of
probe_speed_compare.lines_of).

    env/bin/python scripts/dev/probe_r4_outputs.py DIR_A DIR_B NAME [N_OTHER]

.res: the largest difference of an atom's x, y or z (fractional, and in A with the cell of the .ins) and of the other numbers; .fcf: the
largest relative difference of Fc^2; .lst and standard output: the differing lines in kinds (the esd of the atom table, the parameter table and
its shift/esd, `Mean shift/esd` of the cycles, the correlation matrix, the esd in parentheses of the geometry, the rest).  The first N_OTHER
lines of the rest are printed (default 8)."""
import difflib
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from probe_speed_compare import lines_of          # noqa: E402

NUMBER = re.compile(r"-?\d+\.\d+")


def kind(line):
    s = line[2:]
    if "shift/esd" in s or "Max. shift" in s:
        return "cycle shift/esd"
    if re.match(r"\s+\d+\s+-?[\d.]+\s+-?[\d.]+\s+-?[\d.]+\s+\S", s):
        return "parameter table (esd, shift/esd)"
    if re.search(r"\(\s*\d+\.\d+\s*\)", s):
        return "geometry or esd in parentheses"
    if "rounding is unverified" in s:
        return "warning with a restraint value"
    if re.fullmatch(r"[\s\d.\-]+", s) and NUMBER.search(s):
        return "atom table (esd, correlation, numbers)"
    if re.match(r"\s*[A-Za-z0-9^$'\"]+\s+[-\d.]+\s+[-\d.]+", s):
        return "named row with numbers"
    return "other"


def cell(path):
    for line in Path(path).read_text(encoding="latin-1").splitlines():
        if line.startswith("CELL"):
            return [float(w) for w in line.split()[2:5]]
    return [1.0, 1.0, 1.0]


def res_difference(a, b, name):
    la = [l for l in (a / (name + ".res")).read_text(encoding="latin-1").splitlines() if re.match(r"[A-Za-z]\w*\s+\d+\s+-?\d", l)]
    lb = [l for l in (b / (name + ".res")).read_text(encoding="latin-1").splitlines() if re.match(r"[A-Za-z]\w*\s+\d+\s+-?\d", l)]
    lengths = cell(a / (name + ".ins"))
    worst_xyz = [0.0, 0.0, 0.0]
    worst_other = 0.0
    n = 0
    for x, y in zip(la, lb):
        wx, wy = x.split(), y.split()
        if wx == wy:
            continue
        n += 1
        for i in range(3):
            worst_xyz[i] = max(worst_xyz[i], abs(float(wx[2 + i]) - float(wy[2 + i])))
        for u, v in zip(wx[5:], wy[5:]):
            try:
                worst_other = max(worst_other, abs(float(u) - float(v)))
            except ValueError:
                pass
    return n, worst_xyz, [w * l for w, l in zip(worst_xyz, lengths)], worst_other


def fcf_difference(a, b, name):
    worst, n = 0.0, 0
    la, lb = (a / (name + ".fcf")).read_text().splitlines(), (b / (name + ".fcf")).read_text().splitlines()
    for x, y in zip(la, lb):
        wx, wy = x.split(), y.split()
        if wx != wy and len(wx) >= 6:
            try:
                n += 1
                worst = max(worst, abs(float(wx[3]) - float(wy[3])) / max(abs(float(wx[3])), 1.0))
            except ValueError:
                pass
    return n, worst


def main(argv):
    a, b, name = Path(argv[0]), Path(argv[1]), argv[2]
    n_other = int(argv[3]) if len(argv) > 3 else 8
    n, xyz, angstrom, other = res_difference(a, b, name)
    print("%s.res: %d atom lines differ; largest |dx dy dz| %s (A: %s); other numbers %.1e" % (
        name, n, ["%.1e" % v for v in xyz], ["%.1e" % v for v in angstrom], other))
    if (a / (name + ".fcf")).exists() and (b / (name + ".fcf")).exists():
        n, rel = fcf_difference(a, b, name)
        print("%s.fcf: %d lines differ; largest relative difference of Fc^2 %.1e" % (name, n, rel))
    for filename in (name + ".lst", "stdout.txt"):
        x, y = lines_of(a / filename), lines_of(b / filename)
        if len(x) == len(y):        # the same number of lines: the lines that differ, in pairs (difflib may pair a block with another)
            diff = ["- " + u if i % 2 == 0 else "+ " + v for u, v in zip(x, y) if u != v for i, (u, v) in enumerate([(u, v)] * 2)]
        else:
            diff = [l for l in difflib.unified_diff(x, y, "A", "B", lineterm="", n=0) if not l.startswith(("@@", "---", "+++"))]
        kinds = {}
        others = []
        for line in diff:
            k = kind(line)
            kinds[k] = kinds.get(k, 0) + 1
            if k == "other":
                others.append(line)
        print("%s: %d differing lines of %d: %s" % (filename, len(diff), len(x), ", ".join("%s %d" % kv for kv in sorted(kinds.items()))))
        for line in others[:n_other]:
            print("     other:", line[:140])


if __name__ == "__main__":
    main(sys.argv[1:])
