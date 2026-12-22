"""What an ACTA changes in shelxl's output (docs/findings/acta.md).

For each COD structure of tests/data/cod, shelxl (-t1) is run on the deposit's .res with every instruction that ACTA implies taken
out (L.S. 3), in three forms: as it is (`bare`), with an `ACTA` (`acta`), and with the instructions that ACTA is found to stand
for in its place (`explicit`: BOND, FMAP 2, LIST 4).  The lines of name.lst, name.res, name.fcf and the terminal that differ are
counted, with the digits of each line as '#', for bare against acta (what ACTA changes) and for explicit against acta (what it
changes beyond those three instructions).

    env/bin/python scripts/dev/probe_acta.py out/acta            # all the structures: a minute or two a form
    env/bin/python scripts/dev/probe_acta.py out/acta 2243923    # some
"""

import collections
import difflib
import re
import sys
from pathlib import Path

from takanawa.dev import cifref, shelxl

COD = Path(__file__).resolve().parents[2] / "tests" / "data" / "cod"
IMPLIED = {"ACTA", "BOND", "CONF", "HTAB", "MPLA", "RTAB", "LIST", "FMAP", "PLAN", "GRID", "WPDB", "SIZE"}
FORMS = {"bare": [], "acta": ["ACTA"], "explicit": ["BOND", "FMAP 2", "LIST 4"]}
TIME = re.compile(r"\d\d:\d\d:\d\d")
MEMORY = re.compile(r"(Memory required =|Maximum memory for data reduction =)[ \d/]+")


def normal(text):
    """The lines of a file without the times and the memory, which differ from run to run."""
    out = []
    for line in text.splitlines():
        line = TIME.sub("HH:MM:SS", MEMORY.sub(r"\1 M", line))
        line = re.sub(r"Total elapsed time:\s+[\d.]+ secs", "Total elapsed time: T", line)
        out.append(re.sub(r"^\s+\d+\.\d\d: ", "   T: ", line))
    return out


def run(directory, cod):
    d = cifref.read_deposit(next(COD.glob("**/%s.cif" % cod)))
    for form, add in FORMS.items():
        work = directory / cod / form
        work.mkdir(parents=True, exist_ok=True)
        (work / "x.ins").write_text(shelxl.edited(d.res_text, drop=IMPLIED, ls_cycles=3, add=add), encoding="latin-1")
        (work / "x.hkl").write_text(d.hkl_text, encoding="latin-1")
        proc = shelxl.run(work, "x", flags=("-t1",), mem="2g")
        (work / "stdout.txt").write_text(proc.stdout)


def read(directory, cod, form):
    work = directory / cod / form
    return {suffix: (work / ("x" + suffix)).read_text(encoding="latin-1") if (work / ("x" + suffix)).exists() else ""
            for suffix in (".lst", ".res", ".fcf")} | {"terminal": (work / "stdout.txt").read_text()}


def differences(a, b):
    """{(file, '+' or '-', the line with its digits as '#')} of the lines of b that a does not have and the reverse."""
    out = set()
    for name in a:
        for line in difflib.unified_diff(normal(a[name]), normal(b[name]), lineterm="", n=0):
            if line[:1] in "+-" and not line.startswith(("+++", "---")):
                out.add((name, line[0], re.sub(r"\d", "#", line[1:].strip())[:90]))
    return out


def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    directory = Path(argv[0])
    names = argv[1:] or sorted(p.stem for p in COD.glob("**/*.cif"))
    for cod in names:
        run(directory, cod)
    for first, second, title in (("bare", "acta", "what ACTA changes"), ("explicit", "acta", "what it changes beyond BOND, FMAP 2 and LIST 4")):
        counts = collections.Counter()
        for cod in names:
            a, b = read(directory, cod, first), read(directory, cod, second)
            if b[".lst"] and a[".lst"] and b[".res"]:
                counts.update(differences(a, b))
        print("== %s (%d structures)" % (title, len(names)))
        for (name, sign, line), n in sorted(counts.items(), key=lambda x: (x[0][0], -x[1])):
            if name == ".fcf" and re.fullmatch(r"[-# ]+ [-#. ]+ [-#. ]+ [-#.o ]+", line):
                continue                # the rows of the reflections
            print("%4d  %-8s %s %s" % (n, name, sign, line))


if __name__ == "__main__":
    main()
