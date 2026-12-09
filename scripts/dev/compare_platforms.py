"""Compare the results of the same inputs run on two machines (for example a CI runner and the Mac).

    python scripts/dev/compare_platforms.py DIR_A DIR_B [--label-a A] [--label-b B] [--side ref]

DIR_A and DIR_B each hold `<label>/<side>/<name>.{res,lst,fcf}` and `<label>/<side>/stdout.txt`, the
layout that scripts/dev/compare_binary.py leaves under its --work folder (default side `ref`, the
env version; `exe` is the executable).  The inputs were made from the same CIF by the same code, so
their .ins are the same; for each label in both folders the table gives

  xyz max        the largest difference of an atom's coordinates in the .res (A); the fractional
                 difference is reduced into [-0.5, 0.5) and made Cartesian with the cell of the .res
  U max          the largest difference of Uiso or of a Uij of the .res (A^2)
  sof max        the largest difference of the occupancy column of the .res (free variable
                 numbers included, so a changed free variable shows up here too)
  su xyz, su U   the largest difference of the su rows in the last ATOM table of the .lst
                 (xyz in A, from the fractional su times the cell edge; U in A^2). A riding atom's
                 row has no coordinates and is read from its sof column, not from the xyz columns
  su rows not    the su rows of the two .lst files that differ in form or in length: not compared,
                 but counted (0 when all are compared)
  R1 wR2 GooF    the figures that the last lines of the standard output print, as `a/b` when they
                 differ and `=` when they are the same
  lines          the numbers of the lines that differ in .res/.lst/.fcf/standard output (the line ends,
                 the time and the memory fields do not count), as `res+lst+fcf+stdout`, and the kinds
                 of the .lst, .fcf and standard output lines (see `kind`)

`kind` of a differing line: `sign0` (only the sign of a zero), `1ulp` (the numbers differ by one in
their last printed digit), `few` (2 to 9 in the last digit), `many` (10 or more), `order` (the same
words and numbers in another order, in the line or among the lines of a block: the neighbours of an
atom that are at the same distance), `text` (the words or the number of the numbers differ: another
atom named, another message, another number of cycles).
With --lines the differing lines are listed as well.
"""

from __future__ import annotations

import argparse
import difflib
import math
import re
import sys
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import compare_binary  # noqa: E402  (the time and memory fields that are normalised there)

NUMBER = re.compile(r"[-+]?\d+\.\d+(?:[eE][-+]?\d+)?")
PROCESSORS = re.compile(r"(Running +\d+ threads on +)\d+( processors)")
ORDER = ("sign0", "1ulp", "few", "many", "order", "text")


def lines_of(path):
    """The normalised lines of a result file, as compare_binary.compare reads them."""
    text = compare_binary.read_text(path)
    return [PROCESSORS.sub(r"\1N\2", line) for line in compare_binary.normal_lines(text)]


def skeleton(line):
    """The line without its numbers, and with its runs of spaces as one (a sign moves the columns)."""
    return re.sub(r"\s+", " ", NUMBER.sub("#", line)).strip()


def classify(a, b):
    """The kind of a pair of lines (see the module's docstring)."""
    na, nb = NUMBER.findall(a), NUMBER.findall(b)
    if sorted(a.split()) == sorted(b.split()) and a.split() != b.split():
        return "order"
    if len(na) != len(nb) or skeleton(a) != skeleton(b):
        return "text"
    kind = 0
    for x, y in zip(na, nb):
        if x == y:
            continue
        decimals = len(x.split(".")[1].split("e")[0].split("E")[0])
        units = abs(float(x) - float(y)) / 10.0 ** -decimals
        if float(x) == 0.0 and float(y) == 0.0:
            this = 0           # -0.00 and 0.00
        elif units < 1.5:
            this = 1
        elif units < 9.5:
            this = 2
        else:
            this = 3
        kind = max(kind, this)
    return ORDER[kind]


def differences(path_a, path_b):
    """(number of differing lines, Counter of kinds, [(a line, b line, kind)...]) of two files."""
    a, b = lines_of(path_a), lines_of(path_b)
    count, kinds, shown = 0, Counter(), []
    matcher = difflib.SequenceMatcher(None, a, b, autojunk=False)
    for tag, i1, i2, j1, j2 in matcher.get_opcodes():
        if tag == "equal":
            continue
        left, right = a[i1:i2], b[j1:j2]
        if tag == "replace" and sorted(left) == sorted(right):
            # the same lines in another order (the neighbours of an atom at the same distance)
            for x, y in zip(left, right):
                count += 1
                kinds["order"] += 1
                shown.append((x, y, "order"))
            continue
        if tag == "replace" and len(left) == len(right):
            pairs = list(zip(left, right))
        else:
            pairs = [(x, "") for x in left] + [("", y) for y in right]
        for x, y in pairs:
            kind = classify(x, y) if x and y else "text"
            count += 1
            kinds[kind] += 1
            shown.append((x, y, kind))
    return count, kinds, shown


def read_res(path):
    """(cell [a, b, c, alpha, beta, gamma], [(name, x, y, z, sof, [U values])]) of a .res."""
    text = compare_binary.read_text(path)
    joined = re.sub(r"=[ \t]*\r?\n[ \t]*", " ", text)
    cell, atoms, in_atoms = None, [], False
    for line in joined.splitlines():
        words = line.split()
        if not words:
            continue
        key = words[0].upper()
        if key == "CELL":
            cell = [float(w) for w in words[2:8]]
        elif key == "FVAR":
            in_atoms = True
        elif key == "HKLF":
            break
        elif in_atoms and len(words) >= 6 and re.fullmatch(r"\d+", words[1]) \
                and all(re.fullmatch(r"[-+]?\d*\.\d+", w) for w in words[2:6]):
            atoms.append((words[0], *[float(w) for w in words[2:6]], [float(w) for w in words[6:]]))
    return cell, atoms


def orthogonalization(cell):
    a, b, c, alpha, beta, gamma = cell
    ca, cb, cg = (math.cos(math.radians(v)) for v in (alpha, beta, gamma))
    sg = math.sin(math.radians(gamma))
    volume = a * b * c * math.sqrt(1 - ca * ca - cb * cb - cg * cg + 2 * ca * cb * cg)
    return [[a, b * cg, c * cb], [0.0, b * sg, c * (ca - cb * cg) / sg],
            [0.0, 0.0, volume / (a * b * sg)]]


def res_differences(path_a, path_b):
    """(xyz max in A, U max in A^2, sof max, the number of atoms or None) of two .res files."""
    cell_a, atoms_a = read_res(path_a)
    cell_b, atoms_b = read_res(path_b)
    if cell_a is None or cell_b is None or [x[0] for x in atoms_a] != [x[0] for x in atoms_b]:
        return None, None, None, None
    m = orthogonalization(cell_a)
    xyz = u = sof = 0.0
    for (_, *pa, ua), (_, *pb, ub) in zip(atoms_a, atoms_b):
        d = [(pb[i] - pa[i] + 0.5) % 1.0 - 0.5 for i in range(3)]
        cart = [sum(m[r][c] * d[c] for c in range(3)) for r in range(3)]
        xyz = max(xyz, math.sqrt(sum(v * v for v in cart)))
        sof = max(sof, abs(pb[3] - pa[3]))
        if len(ua) == len(ub):
            u = max([u] + [abs(x - y) for x, y in zip(ua, ub)])
    return xyz, u, sof, len(atoms_a)


def read_su_rows(path):
    """The su rows of the last ATOM table of a .lst: [(name, riding, [su values])].

    A riding atom has no coordinates, so its row starts with 38 blanks (listing.atom_su_row): its
    values are [sof su, U su ...].  Any other row is [first column, su x, su y, su z, sof su, U su ...]."""
    lines = compare_binary.read_text(path).splitlines()
    start = None
    for i, line in enumerate(lines):
        if re.match(r"^ ATOM +x +y +z +sof", line):
            start = i
    if start is None:
        return []
    rows, pending = [], None
    for line in lines[start + 1:]:
        words = line.split()
        if not words:
            continue
        try:
            values = [float(w) for w in words]
            numeric = True
        except ValueError:
            numeric = False
        if numeric and pending is not None:
            rows.append((pending, line[:38].strip() == "", values))
            pending = None
        elif not numeric and len(words) >= 5 and all(NUMBER.fullmatch(w) for w in words[1:5]):
            pending = words[0]
        else:
            break
    return rows


def su_differences(path_a, path_b, cell):
    """(xyz su max in A, U su max in A^2, number of su rows not compared) of the su rows of two .lst files.

    The columns are read by the form of the row (see read_su_rows).  A pair of rows that differ in form
    or in length is not compared, but it is counted (in the last column of the table), not skipped."""
    rows_a, rows_b = read_su_rows(path_a), read_su_rows(path_b)
    if not rows_a or [r[0] for r in rows_a] != [r[0] for r in rows_b] or cell is None:
        return None, None, None
    xyz = u = 0.0
    not_compared = 0
    for (_, riding_a, va), (_, riding_b, vb) in zip(rows_a, rows_b):
        if riding_a != riding_b or len(va) != len(vb):
            not_compared += 1
            continue
        if riding_a:
            xyz_columns, u_columns = [], range(1, len(va))              # [sof su, U su ...]
        else:
            xyz_columns, u_columns = [1, 2, 3], range(5, len(va))        # [first, x, y, z, sof, U ...]
        for i in xyz_columns:
            xyz = max(xyz, abs(va[i] - vb[i]) * cell[i - 1])
        for i in u_columns:
            u = max(u, abs(va[i] - vb[i]))
    return xyz, u, not_compared


FIGURES = {
    "R1": re.compile(r"^ R1 = (\S+) for +\d+ Fo > 4sig\(Fo\) and (\S+) for all +\d+ data"),
    "wR2": re.compile(r"^ wR2 = (\S+), GooF = S = (\S+), Restrained GooF = (\S+) for all data"),
}


def read_figures(path):
    """{'R1': (R1 Fo>4sig, R1 all), 'wR2': ..., 'GooF': ...} from the last lines of the standard output."""
    found = {}
    for line in compare_binary.read_text(path).splitlines():
        m = FIGURES["R1"].match(line)
        if m:
            found["R1"] = m.group(1) + "/" + m.group(2)
        m = FIGURES["wR2"].match(line)
        if m:
            found["wR2"] = m.group(1)
            found["GooF"] = m.group(2) + "/" + m.group(3)
    return found


def same_or(a, b):
    if a is None or b is None:
        return "?"
    return "=" if a == b else "%s|%s" % (a, b)


def fmt(value, digits=6):
    return "?" if value is None else ("%.*g" % (digits, value) if value else "0")


def kind_text(kinds):
    return ",".join("%d %s" % (kinds[k], k) for k in ORDER if kinds[k]) or "-"


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("dir_a")
    parser.add_argument("dir_b")
    parser.add_argument("--side", default="ref", help="ref (the env version, default) or exe")
    parser.add_argument("--lines", action="store_true", help="list the differing lines as well")
    args = parser.parse_args(argv)
    root_a, root_b = Path(args.dir_a), Path(args.dir_b)
    labels = sorted(p.name for p in root_a.iterdir() if (p / args.side).is_dir() and (root_b / p.name / args.side).is_dir())
    only = set(p.name for p in root_a.iterdir() if p.is_dir()) ^ set(p.name for p in root_b.iterdir() if p.is_dir())
    print("| input | atoms | xyz max (A) | U max (A^2) | sof max | su xyz max (A) | su U max (A^2) "
          "| su rows not compared | R1 | wR2 | GooF | lines res+lst+fcf+stdout | kinds of the .lst, .fcf and stdout lines |")
    print("|---|---|---|---|---|---|---|---|---|---|---|---|---|")
    worst = {"xyz": 0.0, "u": 0.0}
    for label in labels:
        name = label.split("+")[0]
        fa, fb = root_a / label / args.side, root_b / label / args.side
        xyz, u, sof, atoms = res_differences(fa / (name + ".res"), fb / (name + ".res"))
        cell = read_res(fa / (name + ".res"))[0]
        su_xyz, su_u, su_skipped = su_differences(fa / (name + ".lst"), fb / (name + ".lst"), cell)
        figures_a, figures_b = read_figures(fa / "stdout.txt"), read_figures(fb / "stdout.txt")
        counts, kinds, shown = [], Counter(), {}
        for suffix in (".res", ".lst", ".fcf", "stdout.txt"):
            filename = suffix if suffix == "stdout.txt" else name + suffix
            count, k, lines = differences(fa / filename, fb / filename)
            counts.append(str(count))
            if suffix != ".res":
                kinds.update(k)
            shown[suffix] = lines
        print("| %s | %s | %s | %s | %s | %s | %s | %s | %s | %s | %s | %s | %s |" % (
            label, atoms, fmt(xyz), fmt(u), fmt(sof), fmt(su_xyz), fmt(su_u),
            "?" if su_skipped is None else su_skipped,
            same_or(figures_a.get("R1"), figures_b.get("R1")),
            same_or(figures_a.get("wR2"), figures_b.get("wR2")),
            same_or(figures_a.get("GooF"), figures_b.get("GooF")),
            "+".join(counts), kind_text(kinds)))
        worst["xyz"] = max(worst["xyz"], xyz or 0.0)
        worst["u"] = max(worst["u"], u or 0.0)
        if args.lines:
            for suffix, lines in shown.items():
                for x, y, kind in lines[:40]:
                    print("    %s %s: %r | %r" % (suffix, kind, x, y))
    if only:
        print("not in both folders: " + ", ".join(sorted(only)))
    print("largest over the inputs: xyz %s A, U %s A^2" % (fmt(worst["xyz"]), fmt(worst["u"])))
    return 0


if __name__ == "__main__":
    sys.exit(main())
