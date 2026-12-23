"""Compare the lines of the listing basics (docs/findings/listing-basics.md) with shelxl's.

The lines are picked out of shelxl's standard output and name.lst, and of takanawa's, by the
same words (the same test on both), and each kind is checked:

- echo: the lines of the .ins that shelxl writes, from the first line after the Running line up to
  and including its HKLF (or its MORE 0), line by line and in number (blank lines included), the
  cell summary line counted and compared by its values below;
- cell summary: V, F(000) and Mu are compared (V within the last printed digit, and to 1e-6 relative
  for a large cell: a large CCDC cell differs by 0.01 A^3, so V is adjusted with that input;
  Mu within 0.011 mm-1, the absorption tables differing in the second decimal for copper); Cell Wt
  and Rho are not compared but recorded (cctbx's weights differ from shelxl's: the findings, 1.3);
- memory and cycle headers: the number of the memory lines, the cycle numbers, and the number of
  l.s. parameters (the memory figures are not compared: takanawa measures them, shelxl's are its own);
- after the echo, in name.lst: the FMAP and GRID lines, each exactly as written and in number, in
  order; the 'FMAP and GRID set by program' blocks (the heading, the blank lines, the FMAP and GRID
  lines, their number and order: the shape of each block, so a missing heading or a doubled block
  shows); the Electron density lines, in number.  Highest peak and Deepest hole are compared by the
  other checks (listing_check.py);
- rms lines of DFIX and DANG, in the standard output and in name.lst separately: the count, and
  the printed values agree within one unit of the last printed digit (4 decimals A, 2 decimals
  deg.), with and without refinement (the rounding of the printed value is all that may differ);
- standard output: 'Read instructions and data' and 'Systematic absence violations' lines in number,
  the numbers of the absences equal (the bad equivalents are not counted by takanawa: 0, see the
  findings).

Development tool (needs shelxl through dev.shelxl.run).  Run it on a CIF:
    env/bin/python -m takanawa.dev.listing_basics_check tests/data/cod/1573263.cif
"""

from __future__ import annotations

import argparse
import io
import re
import tempfile
from dataclasses import dataclass, field
from pathlib import Path

from .. import job, listing
from . import cifref, shelxl

NUMBER = r"[-+]?\d+(?:\.\d+)?"
CELL_SUMMARY = re.compile(r" V =\s*(%s) +F\(000\) =\s*(%s) +Mu =\s*(%s) mm-1 +Cell Wt =\s*(%s) +Rho =\s*(%s)"
                          % (NUMBER, NUMBER, NUMBER, NUMBER, NUMBER))
V_LINE = re.compile(r" V =")
RMS_BOND = re.compile(r"R\.m\.s\. bond length deviation \(from DFIX values\)\s*(%s) \(A\)" % NUMBER)
RMS_ANGLE = re.compile(r"R\.m\.s\. bond angle deviation \(estimated from DANG\)\s*(%s) \(deg\.\)" % NUMBER)
ABSENCES = re.compile(r"Systematic absence violations:\s*(\d+)\s+Bad equivalents:\s*(\d+)")
CYCLE = re.compile(r" Least-squares cycle\s+(\d+)")
TOTAL = re.compile(r"Total number of l\.s\. parameters =\s*(\d+)")
MEMORY = re.compile(r" Maximum memory for data reduction =")
# the layer count is negative for the 103-node sections (e.g. FMAP 2 3 -87), and its sign
# follows the axis without a blank (` FMAP   2   3-103`)
FMAP = re.compile(r" FMAP\s+%s\s+\d+\s*%s$" % (NUMBER, NUMBER))
GRID = re.compile(r" GRID\s+%s\s+%s\s+%s\s+%s\s+%s\s+%s$" % ((NUMBER,) * 6))
ELECTRON = re.compile(r"Electron density synthesis with coefficients Fo-Fc")
READ = re.compile(r"Read instructions and data")
MORE_0 = re.compile(r" MORE 0\s*$")

# the tolerances of the values (see the module docstring)
V_TOLERANCE = 0.0051        # V: the last printed digit
V_RELATIVE = 1e-6           # V of a large cell
MU_TOLERANCE = 0.011        # mm-1
RMS_BOND_UNIT = 0.0001      # A: one unit of the 4th decimal, the rounding of the printed value
RMS_ANGLE_UNIT = 0.01       # deg: one unit of the 2nd decimal, the rounding of the printed value


@dataclass
class Pair:
    kind: str
    shelxl: str
    takanawa: str
    ok: bool | None             # None: recorded only, or a presence check that holds on both sides
    note: str = ""


@dataclass
class Report:
    name: str
    pairs: list = field(default_factory=list)

    @property
    def failures(self):
        return [p for p in self.pairs if p.ok is False]


def _echo(lst):
    """(the echo, the index of its last line) of name.lst, or (None, None) when there is no Running
    line or the echo does not reach an HKLF or a MORE 0.  The echo is the lines after the Running line
    (the blank lines before its first line left out), up to and including the HKLF or the MORE 0; the
    cell summary line is written as a marker, its values are compared by the cell summary check."""
    lines = lst.split("\n")
    start = next((i for i, line in enumerate(lines) if line.startswith(" Running")), None)
    if start is None:
        return None, None
    block = []
    for i in range(start + 1, len(lines)):
        line = lines[i]
        if line.startswith(" **") or line.startswith(" Time profile"):
            return None, None
        if line.strip() == "" and not block:
            continue
        block.append("<cell summary>" if V_LINE.match(line) else line)
        if line.strip().startswith("HKLF") or MORE_0.match(line):
            return block, i
    return None, None


_GRID_START = re.compile(r"-?\d+\.(\d+)")


def allow_known_grid_difference(shelxl_line, takanawa_line):
    """takanawa's GRID line when it differs from shelxl's only in the layer start (the first number of the
    line) by at most one unit of its last printed digit (the known difference of the layer start of a large
    grid, findings section 5); otherwise shelxl's line, which then differs from takanawa's.  Every other
    digit and blank must be the same, so the result equals takanawa's line exactly when that number is the
    only difference."""
    a, b = _GRID_START.search(shelxl_line), _GRID_START.search(takanawa_line)
    if a and b and len(a.group(1)) == len(b.group(1)) \
            and (shelxl_line[:a.start()], shelxl_line[a.end():]) == (takanawa_line[:b.start()], takanawa_line[b.end():]) \
            and abs(float(a.group()) - float(b.group())) <= 10.0 ** -len(a.group(1)) * (1 + 1e-9):
        return takanawa_line
    return shelxl_line


def _first(pattern, lines):
    return next((line for line in lines if pattern.search(line)), None)


def _all(pattern, lines):
    return [line for line in lines if pattern.search(line)]


def _values(line, pattern):
    m = pattern.search(line) if line is not None else None
    return tuple(float(x) for x in m.groups()) if m else None


def _numbers(pattern, lines):
    return [float(pattern.search(line).group(1)) for line in lines]


def _kind(line):
    if line == listing.FMAP_HEADER:
        return "heading"
    if line.strip() == "":
        return "blank"
    if FMAP.search(line):
        return "FMAP"
    if GRID.search(line):
        return "GRID"
    return "other"


def _block_shapes(lines):
    """The shape of each 'FMAP and GRID set by program' block: its five lines (the heading, a blank,
    the FMAP line, the GRID line, a blank) by kind, in order (listing-basics.md, section 5).  A block
    that lacks its heading, a line or a blank, or a block written twice, has another shape; the lines
    themselves are compared by the FMAP and GRID pairs."""
    return [tuple(_kind(line) for line in lines[i:i + 5])
            for i, line in enumerate(lines) if line == listing.FMAP_HEADER]


def check(shelxl_out, shelxl_lst, takanawa_out, takanawa_lst, name="case"):
    """The Report of the listing basics of one input (the module docstring)."""
    report = Report(name)
    a_lst, b_lst = shelxl_lst.split("\n"), takanawa_lst.split("\n")
    a_out, b_out = shelxl_out.split("\n"), takanawa_out.split("\n")

    echo_a, end_a = _echo(shelxl_lst)
    echo_b, end_b = _echo(takanawa_lst)
    if echo_a is None or echo_b is None:
        report.pairs.append(Pair("echo", str(echo_a is not None), str(echo_b is not None), False,
                                 "no echo up to HKLF or MORE 0"))
    else:
        same = echo_a == echo_b
        report.pairs.append(Pair("echo", "%d lines" % len(echo_a), "%d lines" % len(echo_b), same,
                                 "" if same else "the echo differs (in text or in number of lines)"))
    # the lines after the echo: FMAP, GRID and the Electron density line are read there
    tail_a = a_lst[end_a + 1:] if end_a is not None else a_lst
    tail_b = b_lst[end_b + 1:] if end_b is not None else b_lst

    va, vb = _values(_first(V_LINE, a_lst), CELL_SUMMARY), _values(_first(V_LINE, b_lst), CELL_SUMMARY)
    if va is None or vb is None:
        report.pairs.append(Pair("cell summary", str(va), str(vb), False, "not read"))
    else:
        v_ok = (abs(va[0] - vb[0]) <= V_TOLERANCE + V_RELATIVE * va[0] and va[1] == vb[1]
                and abs(va[2] - vb[2]) <= MU_TOLERANCE)
        report.pairs.append(Pair("cell summary", " ".join("%g" % x for x in va[:3]),
                                 " ".join("%g" % x for x in vb[:3]), v_ok,
                                 "" if v_ok else "outside the tolerances (V, F(000), Mu)"))
        report.pairs.append(Pair("cell weight and density", "Cell Wt %g, Rho %g" % (va[3], va[4]),
                                 "Cell Wt %g, Rho %g" % (vb[3], vb[4]), None,
                                 "recorded, not compared: Cell Wt %+.2f, Rho %+.4f (takanawa minus shelxl)"
                                 % (vb[3] - va[3], vb[4] - va[4])))

    for kind, pattern in (("memory", MEMORY), ("cycle", CYCLE), ("total", TOTAL)):
        sa, sb = _all(pattern, a_lst), _all(pattern, b_lst)
        if kind == "cycle":
            ok = [CYCLE.search(line).group(1) for line in sa] == [CYCLE.search(line).group(1) for line in sb]
            note = "" if ok else "cycle numbers differ"
        elif kind == "total":
            ok = [TOTAL.search(line).group(1) for line in sa] == [TOTAL.search(line).group(1) for line in sb]
            note = "" if ok else "parameter counts differ"
        else:
            ok = len(sa) == len(sb)
            note = "" if ok else "the number of lines differs"
        report.pairs.append(Pair(kind, "%d" % len(sa), "%d" % len(sb), ok, note))

    for kind, pattern in (("FMAP", FMAP), ("GRID", GRID)):
        fa, fb = _all(pattern, tail_a), _all(pattern, tail_b)
        ok = fa == fb
        report.pairs.append(Pair(kind, " | ".join(fa), " | ".join(fb), ok,
                                 "" if ok else "the lines, their number or their order differ"))
    blocks_a, blocks_b = _block_shapes(tail_a), _block_shapes(tail_b)
    ok = blocks_a == blocks_b
    report.pairs.append(Pair("FMAP and GRID block", str(len(blocks_a)), str(len(blocks_b)), ok,
                             "" if ok else "a block differs in its heading, blank lines, FMAP and GRID lines, "
                                           "or in number"))
    ea, eb = _all(ELECTRON, tail_a), _all(ELECTRON, tail_b)
    report.pairs.append(Pair("electron density", str(len(ea)), str(len(eb)), len(ea) == len(eb),
                             "" if len(ea) == len(eb) else "the number of lines differs"))

    for kind, pattern, unit in (("rms DFIX", RMS_BOND, RMS_BOND_UNIT), ("rms DANG", RMS_ANGLE, RMS_ANGLE_UNIT)):
        for where, text_a, text_b in (("standard output", a_out, b_out), ("name.lst", a_lst, b_lst)):
            ra = _numbers(pattern, _all(pattern, text_a))
            rb = _numbers(pattern, _all(pattern, text_b))
            ok = len(ra) == len(rb) and all(abs(x - y) <= unit + 1e-9 for x, y in zip(ra, rb))
            report.pairs.append(Pair("%s (%s)" % (kind, where), " ".join("%g" % x for x in ra),
                                     " ".join("%g" % x for x in rb), ok,
                                     "" if ok else "outside one unit of the last digit (%g), or the count differs"
                                     % unit))

    ab = _first(ABSENCES, a_out)
    bb = _first(ABSENCES, b_out)
    if ab is None or bb is None:
        report.pairs.append(Pair("absences", str(ab), str(bb), False, "not read"))
    else:
        na, nb = ABSENCES.search(ab).group(1, 2), ABSENCES.search(bb).group(1, 2)
        counted = len(_all(ABSENCES, a_out)) == len(_all(ABSENCES, b_out))
        ok = na == nb and counted          # the violations and the bad equivalents (step L-6b)
        report.pairs.append(Pair("absences", ab.strip(), bb.strip(), ok,
                                 "" if ok else "violations or bad equivalents differ, or the number of lines"))
    ra_, rb_ = len(_all(READ, a_out)), len(_all(READ, b_out))
    report.pairs.append(Pair("read instructions", str(ra_), str(rb_), ra_ == rb_,
                             "" if ra_ == rb_ else "the number of lines differs"))
    return report


def format_report(report):
    lines = ["## %s" % report.name, "",
             "| kind | shelxl | takanawa | ok | note |", "|---|---|---|---|---|"]
    for p in report.pairs:
        verdict = {True: "yes", False: "**no**", None: "-"}[p.ok]
        lines.append("| %s | `%s` | `%s` | %s | %s |" % (p.kind, p.shelxl, p.takanawa, verdict, p.note))
    return "\n".join(lines) + "\n"


def run_both(ins_text, hkl_text, workdir, name, mem="2g", shelxl_may_stop=False):
    """shelxl and takanawa on the same input, both with one thread: {program: (standard output,
    name.lst)}.  The input is not changed (unlike listing_check.run_both, which adds DISP lines with
    mu 0 where an element has none: the absorption of the cell summary is then not tested).
    ShelxlStopped if shelxl does not go through, unless `shelxl_may_stop` (a run where it is to stop)."""
    workdir = Path(workdir)
    for program in ("shelxl", "takanawa"):
        d = workdir / program
        d.mkdir(parents=True, exist_ok=True)
        for suffix in (".res", ".lst", ".fcf", ".cif"):
            (d / (name + suffix)).unlink(missing_ok=True)
        (d / (name + ".ins")).write_text(ins_text, encoding="latin-1")
        (d / (name + ".hkl")).write_text(hkl_text, encoding="latin-1")
    out = {}
    proc = shelxl.run(workdir / "shelxl", name, flags=("-t1",), mem=mem)
    out["shelxl"] = (proc.stdout, (workdir / "shelxl" / (name + ".lst")).read_text(encoding="latin-1"))
    if not shelxl_may_stop:
        shelxl.require_finished(out["shelxl"][1], "shelxl on %s" % name, proc)
    buf = io.StringIO()
    job.run(str(workdir / "takanawa" / name), threads=1, stream=buf)
    out["takanawa"] = (buf.getvalue(), (workdir / "takanawa" / (name + ".lst")).read_text(encoding="latin-1"))
    return out


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("cif", type=Path, help="a SHELXL CIF with _shelx_res_file")
    parser.add_argument("--cycles", type=int, default=10)
    args = parser.parse_args(argv)
    d = cifref.read_deposit(args.cif)
    ins = shelxl.edited(d.res_text, drop={"ACTA"}, ls_cycles=args.cycles)
    with tempfile.TemporaryDirectory(prefix="listing_basics_") as tmp:
        out = run_both(ins, d.hkl_text, tmp, args.cif.stem)
        report = check(out["shelxl"][0], out["shelxl"][1],
                       out["takanawa"][0], out["takanawa"][1], args.cif.stem)
    print(format_report(report))
    return 1 if report.failures else 0


if __name__ == "__main__":
    raise SystemExit(main())
