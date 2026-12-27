"""Compare the format sections of step L-6a (docs/findings/listing-format.md) with shelxl's.

The sections whose values takanawa holds and whose form is only a format, and the blank lines and the
trailing blanks around every line both programs write, are compared in shelxl's name.lst and standard
output and in takanawa's:

- the frames: the bars equal, the time line of the same layout (digits as '#'), and no text of
  SHELXL's (its name, its copyright) in takanawa's;
- the Command line parameters line, exactly (the paragraph of explanations is not written);
- Unique reflections, the table of X-H distances, the contents of the cell, the Weight line of each
  cycle and the occupancy sum: the lines exactly; Recommended weighting scheme: the layout;
- the time profile: the 30 rows in order, the times as layout;
- the sections that SHELXL leaves out (the connectivity table, the principal values and the Most
  Disagreeable table with MORE 0, the principal values when no atom is anisotropic) are not written
  by takanawa either, and the ones it writes are (the number of headings is compared);
- the blank lines between two lines that stand next to each other in both listings (lines that only
  one program writes, as the sections takanawa leaves to later steps and its own warnings, break the
  neighbourhood), and the lengths of the lines of equal layout (SHELXL fills some lines with
  blanks);
- the lines that only takanawa writes: those that are no warning (` ** ... **`; the line ` GPU: ...` of
  `--gpu`, spec D-156, and the line ` SIMU without atom names ...`, spec D-163, are allowed) are counted and must be none, and the blank lines between the two lines that both write round a run of them (a warning
  too) must be as many as shelxl writes between those two lines (step L-6r, review 2-1).

Development tool (needs shelxl through dev.shelxl.run).  Run it on a CIF:
    env/bin/python -m takanawa.dev.listing_format_check tests/data/cod/1573263.cif
"""

from __future__ import annotations

import argparse
import contextlib
import difflib
import io
import os
import re
import tempfile
from pathlib import Path

from .. import job
from . import cifref, listing_basics_check as lbc, shelxl

Pair = lbc.Pair
Report = lbc.Report

# the headings, as the survey tool of step L-6-0 reads them (scripts/dev/listing_sections2.py)
HEADINGS = {
    "command": r"^ Command line parameters:",
    "connectivity": r"^ Covalent radii and connectivity table",
    "operators": r"^ Operators for generating equivalent atoms",
    "unique": r"Unique reflections, of which",
    "xh": r"^ Default effective X-H",
    "contents": r"^ Unit-cell contents from UNIT",
    "weight": r"^ Weight = ",
    "occupancy": r"^ Occupancy sum of asymmetric unit",
    "principal": r"^ Principal mean square atomic displacements U",
    "recommended": r"^ Recommended weighting scheme",
    "worst": r"^ Most Disagreeable Reflections",
    "profile": r"^ Time profile in seconds",
}
_HEADINGS = {name: re.compile(rx) for name, rx in HEADINGS.items()}
BAR = re.compile(r"^ \++$")
# the sections compared line for line, and the ones compared by layout
EXACT = ("command", "unique", "weight", "occupancy")
LAYOUT = ("recommended",)
# the sections whose number of headings is compared
PRESENCE = ("command", "connectivity", "operators", "unique", "xh", "contents", "weight",
            "occupancy", "principal", "recommended", "worst", "profile")
ROW = re.compile(r"^ +\d+\.\d\d: (.*)$")


def layout(line):
    """The line with its digits as '#', so that two lines of the same layout compare equal."""
    return re.sub(r"\d", "#", line)


def _lines(text):
    return text.split("\n") if text else []


def _of(name, lines):
    rx = _HEADINGS[name]
    return [line for line in lines if rx.search(line)]


def _xh_block(lines):
    """The heading of the X-H table with the two lines after it."""
    for k, line in enumerate(lines):
        if _HEADINGS["xh"].search(line):
            return lines[k:k + 3]
    return []


def _contents_rows(lines):
    """The heading of the cell contents with its rows."""
    for k, line in enumerate(lines):
        if _HEADINGS["contents"].search(line):
            rows = []
            for row in lines[k + 2:]:
                if not row.strip() or row.lstrip().startswith("**"):      # a warning of takanawa's ends the rows
                    break
                rows.append(row)
            return [line] + rows
    return []


def _profile_rows(lines):
    for k, line in enumerate(lines):
        if _HEADINGS["profile"].search(line):
            return [ROW.match(row) for row in lines[k + 2:k + 40] if ROW.match(row)]
    return []


def _frame(lines, start):
    """The lines of the first (start: five lines) or the last (three lines) frame, bars included, or
    []: a frame is the bar lines with the text lines between them."""
    bars = [k for k, line in enumerate(lines) if BAR.match(line)]
    if start:
        return lines[bars[0]:bars[0] + 5] if len(bars) >= 2 and BAR.match(lines[bars[0] + 4]) else []
    return lines[bars[-1] - 2:bars[-1] + 1] if len(bars) >= 2 and BAR.match(lines[bars[-1] - 2]) else []


def neighbour_gaps(shelxl_text, takanawa_text):
    """([(shelxl blank lines, takanawa blank lines, the two lines)], number of pairs compared): for
    each pair of lines that stand next to each other (blank lines apart) in both listings with the
    same layout, those with a different number of blank lines between them."""
    def prepared(text):
        lines = _lines(text)
        return [(k, layout(line.rstrip())) for k, line in enumerate(lines) if line.strip()]
    a, b = prepared(shelxl_text), prepared(takanawa_text)
    matcher = difflib.SequenceMatcher(None, [x[1] for x in a], [x[1] for x in b], autojunk=False)
    found, compared = [], 0
    for block in matcher.get_matching_blocks():
        for j in range(block.size - 1):
            (ka, la), (ka2, lb) = a[block.a + j], a[block.a + j + 1]
            (kb, _), (kb2, _) = b[block.b + j], b[block.b + j + 1]
            compared += 1
            if ka2 - ka - 1 != kb2 - kb - 1:
                found.append((ka2 - ka - 1, kb2 - kb - 1, la.strip()[:50], lb.strip()[:50]))
    return found, compared


def loose(line):
    """The line with its digits as '#' and every run of blanks as one blank: lines that only differ in the width of
    a field compare equal (the one-sided lines are the lines that match no line of the other listing)."""
    return re.sub(r"\s+", " ", layout(line)).strip()


def _aligned(shelxl_text, takanawa_text):
    """((index, line) of the non-blank lines of each listing, the opcodes of their alignment by `loose`)."""
    a = [(k, line) for k, line in enumerate(_lines(shelxl_text)) if line.strip()]
    b = [(k, line) for k, line in enumerate(_lines(takanawa_text)) if line.strip()]
    matcher = difflib.SequenceMatcher(None, [loose(x[1]) for x in a], [loose(x[1]) for x in b], autojunk=False)
    return a, b, matcher.get_opcodes()


def kind_of(line):
    """The kind of a line: its first two words of four letters or more (the words of the heading or the text), or ''
    for a row of numbers and short labels (a row of a table: its atoms and values differ from one run to the next)."""
    words = re.findall(r"[A-Za-z][A-Za-z'/.]{3,}", line)
    return " ".join(words[:2])


# the lines of takanawa's own that are no warning
OWN_NOTE = re.compile(r" (GPU: |SIMU(_\S+)? without atom names )")


def takanawa_only_lines(shelxl_text, takanawa_text):
    """The lines takanawa writes and shelxl has nothing like (step L-6r, review 2-1), as (the line, the line before
    it that both write): the lines that the alignment finds only in takanawa's listing, whose kind (`kind_of`) no
    line of shelxl's listing has, without the warnings (` ** ... **`, which are takanawa's own by the decision D-89)
    and without the rows of the tables (an extra row of a table both write is a value that differs).  A line that
    takes the place of another is not one-sided."""
    a, b, opcodes = _aligned(shelxl_text, takanawa_text)
    kinds = {kind_of(line) for _, line in a}
    found = []
    for tag, i1, i2, j1, j2 in opcodes:
        if tag != "insert":
            continue
        before = b[j1 - 1][1].strip()[:50] if j1 else ""
        found += [(line.rstrip(), before) for _, line in b[j1:j2]
                  if not line.strip().startswith("**") and not OWN_NOTE.match(line)
                  and kind_of(line) and kind_of(line) not in kinds]
    return found


# the warnings under the last row of the table above them that a blank line sets off (step L-6c, review 4-1: a warning
# stood right under the last row of the correlation table), which makes one blank line more than shelxl writes there
SET_OFF_WARNINGS = ("the first column of the esds", "the esds of the atoms, of the BOND tables")


def one_sided_gaps(shelxl_text, takanawa_text):
    """([(blank lines in shelxl, blank lines in takanawa, the line before, the first one-sided line, the line
    after)], number of runs compared): for each run of lines that only takanawa writes (warnings, and the lines of a
    kind shelxl does not have; not the extra rows of a table) between two lines that both write, the blank lines
    between those two lines (the one-sided lines taken out) must be as many as in shelxl's listing, where the two
    lines stand next to each other (the review's example: R1, a blank line, the free variables, a blank line, the
    occupancy sum, against R1, a blank line, the occupancy sum).  A run next to a line that only shelxl writes (a
    paragraph of explanations that takanawa leaves out) is not compared."""
    a, b, opcodes = _aligned(shelxl_text, takanawa_text)
    kinds = {kind_of(line) for _, line in a}
    found, compared = [], 0
    for n, (tag, i1, i2, j1, j2) in enumerate(opcodes):
        if tag != "insert" or n == 0 or n == len(opcodes) - 1:
            continue
        if opcodes[n - 1][0] != "equal" or opcodes[n + 1][0] != "equal":
            continue
        if not all(line.strip().startswith("**") or (kind_of(line) and kind_of(line) not in kinds)
                   for _, line in b[j1:j2]):
            continue
        (ka, la), (ka2, lb) = a[i1 - 1], a[i1]
        (kb, _), (kb2, _) = b[j1 - 1], b[j2]
        compared += 1
        shelxl_blank = ka2 - ka - 1
        takanawa_blank = (kb2 - kb - 1) - (j2 - j1)        # the lines between the two, less the one-sided ones
        if shelxl_blank != takanawa_blank:
            if takanawa_blank == shelxl_blank + 1 and any(text in b[j1][1] for text in SET_OFF_WARNINGS):
                continue            # the decision of step L-6c (review 4-1), named in the findings
            found.append((shelxl_blank, takanawa_blank, loose(la)[:40], loose(b[j1][1])[:40], loose(lb)[:40]))
    return found, compared


def trailing_differences(shelxl_text, takanawa_text):
    """([(shelxl length, takanawa length, the layout)], number of lines compared): the lines of the
    same layout in both listings (blanks at the end dropped) that differ in length."""
    sa = [line for line in _lines(shelxl_text) if line.strip()]
    ta = [line for line in _lines(takanawa_text) if line.strip()]
    matcher = difflib.SequenceMatcher(None, [layout(x.rstrip()) for x in sa],
                                      [layout(x.rstrip()) for x in ta], autojunk=False)
    found, compared = [], 0
    for block in matcher.get_matching_blocks():
        for k in range(block.size):
            s, t = sa[block.a + k], ta[block.b + k]
            compared += 1
            if len(s) != len(t):
                found.append((len(s), len(t), layout(s.rstrip())[:60]))
    return found, compared


def check(shelxl_out, shelxl_lst, takanawa_out, takanawa_lst, name, later=()):
    """The Report of one input.  `later` names the sections (PRESENCE) that shelxl writes and
    takanawa leaves to a later step of L-6 (their number of headings is not compared)."""
    report = Report(name)
    sl, tl = _lines(shelxl_lst), _lines(takanawa_lst)
    so, to = _lines(shelxl_out), _lines(takanawa_out)

    # the frames
    for label, start in (("frame start", True), ("frame end", False)):
        s, t = _frame(sl, start), _frame(tl, start)
        ok = bool(s) and len(s) == len(t) and all(
            (x == y) if BAR.match(x) else (len(x) == len(y)) for x, y in zip(s, t))
        report.pairs.append(Pair(label, "\n".join(s), "\n".join(t), ok))
    text = "\n".join(_frame(tl, True) + _frame(tl, False))
    report.pairs.append(Pair("no text of SHELXL in the frames", "", text,
                             bool(text) and "SHELXL -" not in text and "Sheldrick" not in text
                             and "Copyright" not in text))
    s = [x for x in sl + so if "started at" in x or "finished at" in x]
    t = [x for x in tl + to if "started at" in x or "finished at" in x]
    # (the seconds are as wide as they need: 10.19 in one program and 0.69 in the other is no difference of the format)
    seconds = lambda x: re.sub(r"(time:)([ \d.]+)(secs)", lambda m: m[1] + "#" * len(m[2]) + m[3], x)
    report.pairs.append(Pair("frame time lines (layout)", "\n".join(s), "\n".join(t),
                             [layout(seconds(x)) for x in s] == [layout(seconds(x)) for x in t]))

    # the lines compared exactly, the terminal's command line too
    for kind in EXACT:
        s, t = _of(kind, sl), _of(kind, tl)
        report.pairs.append(Pair(kind + " (name.lst)", "\n".join(s), "\n".join(t), s == t))
    s, t = _xh_block(sl), _xh_block(tl)
    report.pairs.append(Pair("X-H distances (name.lst)", "\n".join(s), "\n".join(t), s == t))
    s, t = _contents_rows(sl), _contents_rows(tl)
    report.pairs.append(Pair("cell contents (name.lst)", "\n".join(s), "\n".join(t), s == t))
    s, t = _of("command", so), _of("command", to)
    report.pairs.append(Pair("command line (terminal)", "\n".join(s), "\n".join(t), s == t))
    for kind in LAYOUT:
        s, t = _of(kind, sl), _of(kind, tl)
        report.pairs.append(Pair(kind + " (layout)", "\n".join(s), "\n".join(t),
                                 [layout(x) for x in s] == [layout(x) for x in t]))

    # the time profile: the rows in order, the times as layout
    s, t = _profile_rows(sl), _profile_rows(tl)
    report.pairs.append(Pair("time profile rows", str([m.group(1) for m in s]), str([m.group(1) for m in t]),
                             [m.group(1) for m in s] == [m.group(1) for m in t] and len(s) == 30))
    report.pairs.append(Pair("time profile (layout)", str(len(s)), str(len(t)),
                             [layout(m.group(0)) for m in s] == [layout(m.group(0)) for m in t]))

    # which sections are written
    for kind in PRESENCE:
        if kind in later:
            continue
        s, t = len(_of(kind, sl)), len(_of(kind, tl))
        report.pairs.append(Pair("sections written: " + kind, str(s), str(t), s == t))

    # the blank lines and the trailing blanks
    for label, a, b in (("name.lst", shelxl_lst, takanawa_lst), ("terminal", shelxl_out, takanawa_out)):
        gaps, compared = neighbour_gaps(a, b)
        report.pairs.append(Pair("blank lines (%s, %d pairs)" % (label, compared),
                                 "0", str(len(gaps)), not gaps, note=str(gaps[:3])))
        # the lines only takanawa writes: the ones that are no warning are counted (they are not allowed), and the
        # blank lines round every run of them (warnings too) must be as many as in shelxl's listing (step L-6r)
        if a.strip():
            only = takanawa_only_lines(a, b)
            report.pairs.append(Pair("lines only takanawa writes, not warnings (%s)" % label, "0", str(len(only)),
                                     not only, note=str(only[:3])))
            sided, compared = one_sided_gaps(a, b)
            report.pairs.append(Pair("blank lines round the lines only takanawa writes (%s, %d runs)" % (label, compared),
                                     "0", str(len(sided)), not sided, note=str(sided[:3])))
        lengths, compared = trailing_differences(a, b)
        report.pairs.append(Pair("trailing blanks (%s, %d lines)" % (label, compared),
                                 "0", str(len(lengths)), not lengths, note=str(lengths[:3])))
    return report


def format_report(report):
    lines = ["%s: %d pairs, %d failures" % (report.name, len(report.pairs), len(report.failures))]
    for p in report.pairs:
        flag = {True: "ok", False: "FAIL", None: "(recorded)"}[p.ok]
        lines.append("  %-44s %s" % (p.kind, flag))
        if p.ok is False:
            lines.append("      shelxl:   %s" % p.shelxl[:400])
            lines.append("      takanawa: %s %s" % (p.takanawa[:400], p.note))
    return "\n".join(lines)


@contextlib.contextmanager
def _chdir(path):
    old = os.getcwd()
    os.chdir(path)
    try:
        yield
    finally:
        os.chdir(old)


def run_both(ins_text, hkl_text, workdir, name, mem="2g", flags=("-t1",), fab_text=None, shelxl_may_stop=False):
    """shelxl and takanawa on the same input, both started in the directory of the input with the
    name alone as `shelxl name -t1` is: {program: (standard output, name.lst)}.
    ShelxlStopped if shelxl does not go through, unless `shelxl_may_stop` (a run where it is to stop)."""
    workdir = Path(workdir)
    for program in ("shelxl", "takanawa"):
        d = workdir / program
        d.mkdir(parents=True, exist_ok=True)
        for suffix in (".res", ".lst", ".fcf", ".cif", ".fab"):
            (d / (name + suffix)).unlink(missing_ok=True)
        (d / (name + ".ins")).write_text(ins_text, encoding="latin-1")
        (d / (name + ".hkl")).write_text(hkl_text, encoding="latin-1")
        if fab_text is not None:
            (d / (name + ".fab")).write_text(fab_text, encoding="latin-1")
    out = {}
    proc = shelxl.run(workdir / "shelxl", name, flags=flags, mem=mem)
    out["shelxl"] = (proc.stdout, (workdir / "shelxl" / (name + ".lst")).read_text(encoding="latin-1"))
    if not shelxl_may_stop:
        shelxl.require_finished(out["shelxl"][1], "shelxl on %s" % name, proc)
    buf = io.StringIO()
    letters = {flag[1]: int(flag[2:]) for flag in flags}
    with _chdir(workdir / "takanawa"):
        job.run(name, threads=letters.get("t"), stream=buf, flags=letters)
    out["takanawa"] = (buf.getvalue(), (workdir / "takanawa" / (name + ".lst")).read_text(encoding="latin-1"))
    return out


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("cif", type=Path, help="a SHELXL CIF with _shelx_res_file")
    parser.add_argument("--cycles", type=int, default=2)
    args = parser.parse_args(argv)
    d = cifref.read_deposit(args.cif)
    ins = shelxl.edited(d.res_text, drop={"ACTA"}, ls_cycles=args.cycles)
    with tempfile.TemporaryDirectory(prefix="listing_format_") as tmp:
        out = run_both(ins, d.hkl_text, tmp, args.cif.stem)
        report = check(out["shelxl"][0], out["shelxl"][1], out["takanawa"][0], out["takanawa"][1],
                       args.cif.stem)
    print(format_report(report))
    return 1 if report.failures else 0


if __name__ == "__main__":
    raise SystemExit(main())
