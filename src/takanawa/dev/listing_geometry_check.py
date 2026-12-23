"""Compare the tables of the geometry of takanawa's name.lst with shelxl's (step L-6d,
docs/findings/listing-geometry.md): the torsion angles of CONF, the tables of RTAB (Distance DIST and CONT,
Angle ANGL, Dihedral angle TORS), the specified hydrogen bonds of `HTAB D A`, the least-squares planes of MPLA
and the table of the HTAB search.

`sections` cuts the five kinds out of a listing (the heading and the lines to the next section, with the blank
lines), `differences` compares two listings:

- the form: the heading, the number of the lines and the blank lines among them, the blank lines in front of the
  heading, and each line with its digits as '#' (and the sign of a number blanked: whether a value that is nearly
  zero is negative is noise);
- the values, token by token: a value within 0.05 of shelxl's su and the rounding of the last printed digit, a
  number without su within the rounding of the last digit; a su within 1 % (judged where shelxl's su is at least
  5 units of the last digit) and the rounding.

Development tool; the listing of shelxl comes from a saved run."""

from __future__ import annotations

import re

HEADINGS = (
    ("conf", r"^ Selected torsion angles"),
    ("DIST", r"^ Distance DIST"),
    ("CONT", r"^ Distance CONT"),
    ("ANGL", r"^ Angle ANGL"),
    ("TORS", r"^ Dihedral angle TORS"),
    ("specified", r"^ Specified hydrogen bonds"),
    ("mpla", r"^ Least-squares planes"),
    ("htab", r"^ Hydrogen bonds with"),
)
ENDS = r"^ (FMAP and GRID|R1 = .* unique reflections after merging|Electron density synthesis|Time profile)"
NUMBER = re.compile(r"(-?\d+\.\d+|-?\d+)(?:\(\s*(\d+)\s*\)|\s*\(\s*(\d+\.\d+)\s*\))?")


def sections(text):
    """{kind: [lines]} of the tables of the listing (kinds of HEADINGS); the lines run from the heading to the
    line before the next heading of a table or of the Fourier part, without the blank lines at the end."""
    lines = text.split("\n")
    marks = []
    for k, line in enumerate(lines):
        for kind, rx in HEADINGS:
            if re.match(rx, line):
                marks.append((k, kind))
                break
        else:
            if re.match(ENDS, line) or re.match(r"^ Bond lengths and angles", line):
                marks.append((k, None))
    out = {}
    for (k, kind), (end, _) in zip(marks, marks[1:] + [(len(lines), None)]):
        if kind is None:
            continue
        # a warning line ('** ... **': SHELXL's of an HTAB without a hydrogen atom stays; takanawa's notes go)
        # and the blank lines at the end are not the table's
        body = [line for line in lines[k:end] if not line.startswith((" ** Warning", " GPU: "))]
        while body and not body[-1].strip():
            body.pop()
        out[kind] = body
    return out


def blanks_before(text):
    """{kind: the blank lines in front of the heading of each table}: the lines between the heading and the last line
    before it that is neither blank nor a warning (a warning does not count, as in `sections`; nor does the ' GPU: ' line of `--gpu`)."""
    lines = text.split("\n")
    out = {}
    for k, line in enumerate(lines):
        for kind, rx in HEADINGS:
            if re.match(rx, line):
                count, j = 0, k - 1
                while j >= 0 and (not lines[j].strip() or lines[j].startswith((" ** Warning", " GPU: "))):
                    count += not lines[j].strip()
                    j -= 1
                out[kind] = count
                break
    return out


def layout(line):
    """The line with its digits as '#' and the sign of a number blanked."""
    return re.sub(r"\d", "#", re.sub(r"-(?=\d|\.\d)", " ", line))


def tokens(line):
    """[(value, su or None, decimals)] of the numbers of a line (a number in an atom name is left out by taking
    only those with a decimal point or in brackets after a number)."""
    out = []
    for m in NUMBER.finditer(line):
        text, digits, decimal = m.groups()
        if "." not in text:
            continue
        decimals = len(text.split(".")[1])
        value = float(text)
        su = None
        if digits is not None:
            su = int(digits) * 10 ** -decimals
        elif decimal is not None:
            su = float(decimal)
        out.append((value, su, decimals))
    return out


def _tolerance(value, su, decimals):
    return 0.05 * (su or 0.0) + 10 ** -decimals + 1e-9


def differences(shelxl, takanawa):
    """([(kind, what, shelxl, takanawa)] differences, counts) of the tables of the two listings."""
    a, b = sections(shelxl), sections(takanawa)
    before_a, before_b = blanks_before(shelxl), blanks_before(takanawa)
    out = []
    counts = {"tables": 0, "form_ok": 0, "values": 0, "values_ok": 0, "su": 0, "su_judged": 0, "su_ok": 0}
    per_kind = counts["by_kind"] = {}
    for kind in sorted(set(a) | set(b)):
        if kind not in a or kind not in b:
            out.append((kind, "table", kind in a, kind in b))
            continue
        counts["tables"] += 1
        mine = per_kind.setdefault(kind, {"tables": 1, "form_ok": 0, "values": 0, "values_ok": 0, "su": 0,
                                          "su_judged": 0, "su_ok": 0})
        left, right = a[kind], b[kind]
        if before_a.get(kind) != before_b.get(kind):
            out.append((kind, "blank lines before the heading", before_a.get(kind), before_b.get(kind)))
        form_ok = len(left) == len(right) and all(layout(x) == layout(y) for x, y in zip(left, right))
        if form_ok:
            counts["form_ok"] += 1
            mine["form_ok"] += 1
        else:
            if len(left) != len(right):
                out.append((kind, "number of lines", len(left), len(right)))
            for x, y in zip(left, right):
                if layout(x) != layout(y):
                    out.append((kind, "form", x, y))
                    break
        for x, y in zip(left, right):
            if layout(x) != layout(y):
                continue
            for (v1, s1, d1), (v2, s2, d2) in zip(tokens(x), tokens(y)):
                for c in (counts, mine):
                    c["values"] += 1
                if abs(v1 - v2) <= _tolerance(v1, s1, d1):
                    for c in (counts, mine):
                        c["values_ok"] += 1
                else:
                    out.append((kind, "value", x.strip(), y.strip()))
                if s1 is not None and s2 is not None:
                    for c in (counts, mine):
                        c["su"] += 1
                    unit = 10 ** -d1
                    if s1 >= 5 * unit:
                        for c in (counts, mine):
                            c["su_judged"] += 1
                        if abs(s1 - s2) <= 0.01 * s1 + unit + 1e-9:
                            for c in (counts, mine):
                                c["su_ok"] += 1
                        else:
                            out.append((kind, "su", x.strip(), y.strip()))
                    elif abs(s1 - s2) <= unit + 1e-9:
                        for c in (counts, mine):
                            c["su_ok"] += 1
                    else:
                        out.append((kind, "su (rounding)", x.strip(), y.strip()))
    return out, counts
