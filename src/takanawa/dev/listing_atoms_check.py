"""Compare the tables of the atoms and of the cycles of takanawa's name.lst with shelxl's (step L-6c,
docs/findings/listing-atoms.md): the table of the atoms (`ATOM x y z sof U11 ... Ueq` with the rows of esds),
the parameter tables (`N value esd shift/esd parameter`) of the cycles, and the tables of the largest
correlation matrix elements.

Readers take the three tables out of a listing; `check` compares two listings:

- the form: the heading lines, the blank lines and the number of the rows; the rows of each table with their
  digits as '#' (the lines that SHELXL fills with blanks are compared with the blanks);
- the values, with the criteria of spec §2: coordinates, U and sof within 0.05 of shelxl's su, the esds within
  1% (an esd below 0.0005 has too few printed digits to judge, and is judged by the printing only: one unit of
  the last digit), the value of a parameter in the same way, and the correlations within 0.01 (the two programs' matrices differ by up to 0.007 on 2-cycle inputs).

Development tool; the listing of shelxl comes from `lfc.run_both` or from a saved run.
"""

from __future__ import annotations

import re
from dataclasses import dataclass, field

NUMBER = r"-?\d+\.\d+"
ROW = re.compile(r"^ *(\d+) +(" + NUMBER + r") +(" + NUMBER + r") +(" + NUMBER + r") +(\S.*?) *$")
ENTRY = re.compile(r"(" + NUMBER + r") (.+?) / (.+?)(?=\s{3,}" + NUMBER + r" |\s*$)")


@dataclass
class Atom:
    name: str
    row: str                    # the atom's row as written
    values: list                # x y z sof then the U's (1 or 6) and Ueq of a tensor
    su_row: str | None          # the esd row as written, or None
    su: list | None             # first column, x y z, sof su, U esds (and Ueq esd); None for a riding atom's blanks


@dataclass
class AtomTable:
    lines: list
    title: str | None
    atoms: list = field(default_factory=list)


def lines_of(text):
    return text.split("\n") if text else []


def read_atom_table(text):
    """The table of the atoms of a listing, or None.  `lines` are all the lines from the title to the last row."""
    lines = lines_of(text)
    start = next((k for k, line in enumerate(lines) if line.startswith(" ATOM ")), None)
    if start is None:
        return None
    end = next((k for k in range(start, len(lines)) if lines[k].startswith(" Final Structure")), len(lines))
    title = None
    for k in range(start - 1, max(start - 6, -1), -1):
        if lines[k].strip():
            title = lines[k]
            break
    table = AtomTable(lines[start - 3:end], title)
    body = [line for line in lines[start + 1:end] if not line.startswith(" **")]
    k = 0
    while k < len(body):
        line = body[k]
        if not line.strip():
            k += 1
            continue
        values = [float(x) for x in re.findall(NUMBER, line[11:])]
        su_row = None
        su = None
        if k + 1 < len(body) and body[k + 1].strip() and re.match(r"^ +-?\d", body[k + 1]):
            su_row = body[k + 1]
            riding = not su_row[:38].strip()
            su = [float(x) for x in re.findall(NUMBER, su_row)]
            if riding:
                su = [None, None, None, None] + su
            k += 1
        table.atoms.append(Atom(line[1:11].strip(), line, values, su_row, su))
        k += 1
    return table


def read_parameter_tables(text):
    """The parameter tables of the cycles in order: each a list of (number, value, esd, shift/esd, name)."""
    lines = lines_of(text)
    tables = []
    k = 0
    while k < len(lines):
        if "shift/esd  parameter" in lines[k]:
            rows = []
            j = k + 1
            while j < len(lines) and (not lines[j].strip() or ROW.match(lines[j])):
                m = ROW.match(lines[j])
                if m:
                    rows.append((int(m.group(1)), float(m.group(2)), float(m.group(3)), float(m.group(4)),
                                 m.group(5)))
                j += 1
                if j < len(lines) and lines[j].lstrip().startswith(("Mean shift", "Max. shift")):
                    break
            tables.append(rows)
            k = j
        k += 1
    return tables


def read_correlations(text):
    """The correlation tables in order: each a list of (r, name, other) or None (`No correlation matrix
    elements larger than ...`), with the lines of the table."""
    lines = lines_of(text)
    tables = []
    k = 0
    while k < len(lines):
        if lines[k].startswith(" Largest correlation matrix elements"):
            j = k + 2
            elements = []
            block = []
            while j < len(lines) and lines[j].strip():
                block.append(lines[j])
                for m in ENTRY.finditer(lines[j]):
                    elements.append((float(m.group(1)), m.group(2), m.group(3)))
                j += 1
            tables.append((elements, block))
            k = j
        elif lines[k].startswith(" No correlation matrix elements"):
            tables.append((None, [lines[k]]))
        k += 1
    return tables


def layout(line):
    """The line with its digits as '#' and the sign of a number blanked: whether a value is negative is its
    value, not the form of the row (a zero or a small number is written -0.00000 or 0.00001 by the noise of
    the programs' arithmetic).  The width of a number, which the sign takes from the blanks before it, is the
    same either way."""
    return re.sub(r"\d", "#", re.sub(r"-(?=\d|\.\d)", " ", line))


def _tolerance(value, su):
    # 0.05 of the esd, and the rounding of both printed values (half a unit of the fifth decimal each)
    return 0.05 * su + 1.0e-5 + 1e-9


def atom_differences(shelxl, takanawa):
    """([(what, atom, shelxl, takanawa)] differences, counts): the table's form and values."""
    out = []
    counts = {"atoms": 0, "values": 0, "values_ok": 0, "su": 0, "su_judged": 0, "su_ok": 0,
              "first": 0, "first_ok": 0}
    if shelxl is None or takanawa is None:
        return [("table", None, shelxl is not None, takanawa is not None)], counts
    if [a.name for a in shelxl.atoms] != [a.name for a in takanawa.atoms]:
        return [("names", None, [a.name for a in shelxl.atoms][:5], [a.name for a in takanawa.atoms][:5])], counts
    if layout(shelxl.title or "") != layout(takanawa.title or ""):
        out.append(("title line", None, shelxl.title, takanawa.title))
    for a, b in zip(shelxl.atoms, takanawa.atoms):
        counts["atoms"] += 1
        if (a.su_row is None) != (b.su_row is None):
            out.append(("esd row", a.name, a.su_row is not None, b.su_row is not None))
            continue
        if layout(a.row) != layout(b.row):
            out.append(("row form", a.name, a.row, b.row))
        if a.su_row is not None and layout(a.su_row) != layout(b.su_row):
            out.append(("esd row form", a.name, a.su_row, b.su_row))
        su = a.su
        for index, (x, y) in enumerate(zip(a.values, b.values)):
            counts["values"] += 1
            # the esds of the values of the row: x y z sof then the U's; Ueq is the last esd
            if su is None:
                column = None
            elif index < 3:
                column = su[1 + index]
            elif index == 3:
                column = su[4]
            elif len(a.values) == 5:
                column = su[5] if len(su) > 5 else None
            else:
                column = su[index + 1] if len(su) > index + 1 else None
            tolerance = _tolerance(x, column or 0.0)
            if abs(x - y) <= tolerance:
                counts["values_ok"] += 1
            else:
                out.append(("value %d" % index, a.name, x, y))
        if a.su is not None and b.su is not None and len(a.su) == len(b.su):
            for index, (x, y) in enumerate(zip(a.su, b.su)):
                if x is None or y is None:
                    continue
                if index == 0:
                    counts["first"] += 1
                    if abs(x - y) <= 0.03 * x + 1.0e-5:
                        counts["first_ok"] += 1
                    continue
                counts["su"] += 1
                if x >= 0.0005:
                    counts["su_judged"] += 1
                    if abs(x - y) <= 0.01 * x + 1.0e-5:
                        counts["su_ok"] += 1
                    else:
                        out.append(("esd %d" % index, a.name, x, y))
                elif abs(x - y) > 1.0e-5 + 1e-9:
                    out.append(("esd %d (rounding)" % index, a.name, x, y))
                else:
                    counts["su_ok"] += 1
    return out, counts


def parameter_differences(shelxl_tables, takanawa_tables):
    """The last table of the listings: names and numbers equal; the values within 0.05 esd of shelxl's, the esds
    within 1% (the shifts are not compared: the programs' cycles do not move alike)."""
    out = []
    counts = {"rows": 0, "values_ok": 0, "su_ok": 0, "su_judged": 0}
    if len(shelxl_tables) != len(takanawa_tables):
        out.append(("number of tables", None, len(shelxl_tables), len(takanawa_tables)))
    if not shelxl_tables or not takanawa_tables:
        return out, counts
    a, b = shelxl_tables[-1], takanawa_tables[-1]
    if [(n, name) for n, _, _, _, name in a] != [(n, name) for n, _, _, _, name in b]:
        out.append(("rows of the last table", None, [(n, name) for n, _, _, _, name in a][:6],
                    [(n, name) for n, _, _, _, name in b][:6]))
        return out, counts
    for (n, v1, s1, _, name), (_, v2, s2, _, _) in zip(a, b):
        counts["rows"] += 1
        if abs(v1 - v2) <= _tolerance(v1, s1) or s1 >= 9.9:
            counts["values_ok"] += 1
        else:
            out.append(("value", name, v1, v2))
        if s1 >= 0.0005:
            counts["su_judged"] += 1
            if abs(s1 - s2) <= 0.01 * s1 + 1.0e-5:
                counts["su_ok"] += 1
            else:
                out.append(("esd", name, s1, s2))
        elif abs(s1 - s2) <= 1.0e-5 + 1e-9:
            counts["su_ok"] += 1
        else:
            out.append(("esd (rounding)", name, s1, s2))
    return out, counts


def correlation_differences(shelxl_tables, takanawa_tables):
    """The last table of the listings: the pairs (as sets of the two names) with their values."""
    out = []
    counts = {"pairs": 0, "ok": 0, "max_diff": 0.0, "same_place": 0, "same_set": 0}
    if len(shelxl_tables) != len(takanawa_tables):
        out.append(("number of tables", None, len(shelxl_tables), len(takanawa_tables)))
    if not shelxl_tables or not takanawa_tables:
        return out, counts
    (a, _), (b, _) = shelxl_tables[-1], takanawa_tables[-1]
    if a is None or b is None:
        if (a is None) != (b is None):
            out.append(("none", None, a is None, b is None))
        return out, counts
    left = {frozenset((x, y)): r for r, x, y in a}
    right = {frozenset((x, y)): r for r, x, y in b}
    counts["same_set"] = int(set(left) == set(right))
    counts["same_place"] = sum(1 for (r1, x1, y1), (r2, x2, y2) in zip(a, b)
                               if (x1, y1) == (x2.strip(), y2.strip()) or (x1.strip(), y1.strip()) == (x2.strip(), y2.strip()))
    for pair, r in left.items():
        counts["pairs"] += 1
        if pair in right:
            counts["max_diff"] = max(counts["max_diff"], abs(right[pair] - r))
        if pair in right and abs(right[pair] - r) <= 0.01:
            counts["ok"] += 1
        else:
            out.append(("pair", " / ".join(sorted(pair)), r, right.get(pair)))
    for pair, r in right.items():
        if pair not in left:
            out.append(("pair only in takanawa", " / ".join(sorted(pair)), None, r))
    return out, counts
