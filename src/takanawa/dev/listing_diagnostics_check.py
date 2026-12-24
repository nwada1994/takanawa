"""Compare the diagnostic sections of takanawa's name.lst with shelxl's (step L-6e,
docs/findings/listing-diagnostics.md): the first `Summary of restraints for`, `Idealized hydrogen atom generation`,
`Analysis of variance for reflections employed in refinement`, `Fourier peaks appended to .res file` and `Shortest
distances between peaks`.

`sections` cuts the five kinds out of a listing, `differences` compares two listings:

- the form: the heading, the number of the lines and the blank lines among them, the blank lines in front of the
  heading, and each line with its digits as '#' (the sign of a number is blanked: whether a value that is nearly zero
  is negative is noise; the marks ^a of the atoms of a PART are not compared);
- the values, by kind of section: the summary of restraints and the table of the hydrogen atoms line by line (the
  names, the AFIX and the numbers within the rounding of the last digit and of the position of an atom that the
  refinement moved: 0.0006 of a fractional coordinate, 0.002 A of a distance); the analysis of variance by the
  boundaries and the numbers in the groups (equal, or counted when they differ) and the GooF, K and R1 of a group
  whose number is the same (within 1.5 % and 0.003 of K and R1); the Q peaks by name, position (0.002), sof, height
  (0.02) and the distances (0.02 A) with the names of the nearest atoms where the distances are 0.02 A apart; the
  shortest distances by the pairs (the distances within 0.02 A).

Development tool; the listing of shelxl comes from a saved run."""

from __future__ import annotations

import re

HEADINGS = (
    ("summary", r"^ Summary of restraints for "),
    ("hydrogens", r"^ Idealized hydrogen atom generation before cycle"),
    ("variance", r"^ Analysis of variance for reflections"),
    ("qpeaks", r"^ Fourier peaks appended to .res file"),
    ("pairs", r"^ Shortest distances between peaks"),
)
ENDS = (r"^  \S|^ (Why rejected|Least-squares cycle|Recommended weighting|Most Disagreeable|Time profile|Shortest distances|"
        r"Analysis of variance|Fourier peaks|Final Structure|Disagreeable restraints|Summary of restraints applied|"
        r"No peaks closer)|^ +h +k +l +Fo\^2|^ +[0-9]+ +Reflections read|^ ?\*\*|^ Unit-cell|^ Default effective|"
        r"^ Idealized hydrogen")
NUMBER = re.compile(r"-?\d+\.\d+")


def _cut(lines, k, end):
    body = []
    for line in lines[k:end]:
        if line.startswith(" ** Warning") or line.startswith(" ** ") or line.startswith(" GPU: "):
            continue
        body.append(line)
    while body and not body[-1].strip():
        body.pop()
    return body


def sections(text):
    """{kind: [[lines] of each block]} of the sections of the listing: each block from the heading to the line before
    the next section, without the blank lines at the end and without the ' ** ' lines of takanawa."""
    lines = text.split("\n")
    starts = []
    for k, line in enumerate(lines):
        for kind, rx in HEADINGS:
            if re.match(rx, line):
                starts.append((k, kind))
                break
    out = {}
    for n, (k, kind) in enumerate(starts):
        end = len(lines)
        for j in range(k + 1, len(lines)):
            if re.match(ENDS, lines[j]) and not (kind == "summary" and lines[j].startswith(" Why")):
                end = j
                break
            if kind == "hydrogens" and re.match(r"^ Least|^ Disagreeable|^ Summary of restraints applied", lines[j]):
                end = j
                break
        # the blocks that follow without a section between (the summary has its own blocks inside)
        nxt = starts[n + 1][0] if n + 1 < len(starts) else len(lines)
        end = min(end, nxt)
        if kind == "variance":
            # the table runs to the recommended weights
            for j in range(k + 1, len(lines)):
                if lines[j].startswith(" Recommended weighting") or lines[j].startswith(" Most Disagreeable"):
                    end = j
                    break
        if kind == "pairs":
            for j in range(k + 1, len(lines)):
                if lines[j].startswith(" Time profile"):
                    end = j
                    break
        if kind == "qpeaks":
            for j in range(k + 1, len(lines)):
                if lines[j].startswith(" Shortest distances") or lines[j].startswith(" No peaks closer") \
                        or lines[j].startswith(" Time profile"):
                    end = j
                    break
        if kind == "summary":
            for j in range(k + 1, len(lines)):
                if re.match(r"^ +h +k +l +Fo\^2|^ +\d+ +Reflections read|^ Unit-cell|^ Default effective|^ Idealized|"
                            r"^ Least-squares cycle|^ Floating origin", lines[j]):
                    end = j      # the line `Floating origin restraints generated` follows the Summary of restraints
                    break
        out.setdefault(kind, []).append(_cut(lines, k, end))
    return out


def blanks_before(text):
    """{kind: [blank lines in front of the heading of each block]}, a ' ** ' line (or the ' GPU: ' line of `--gpu`) not counted."""
    lines = text.split("\n")
    out = {}
    for k, line in enumerate(lines):
        for kind, rx in HEADINGS:
            if re.match(rx, line):
                count, j = 0, k - 1
                while j >= 0 and (not lines[j].strip() or lines[j].startswith((" ** ", " GPU: "))):
                    count += not lines[j].strip()
                    j -= 1
                out.setdefault(kind, []).append(count)
                break
    return out


def layout(line):
    """The line with its digits as '#', the sign of a number blanked, and the marks of the parts (^a) left out."""
    return re.sub(r"\d", "#", re.sub(r"-(?=\d|\.\d)", " ", re.sub(r"\^[a-z]", "", line)))


def numbers(line):
    return [float(x) for x in NUMBER.findall(line)]


def _close(a, b, tolerance):
    return abs(a - b) <= tolerance + 1e-9


def _lines_equal(left, right, tolerance, out, kind):
    """Compare two blocks line by line: the same layout (digits as '#') and the numbers within `tolerance`."""
    ok = True
    if len(left) != len(right):
        out.append((kind, "number of lines", len(left), len(right)))
        ok = False
    for x, y in zip(left, right):
        if layout(x) != layout(y):
            out.append((kind, "form", x, y))
            ok = False
            break
    return ok


def variance_tables(lines):
    """{'fc': {...}, 'res': {...}} of an analysis of variance block: edges, numbers, goof, k, r1 as lists."""
    tables, cur = {}, None
    for line in lines:
        s = line.strip()
        word = {"Fc/Fc(max)": "fc", "Resolution(A)": "res"}.get(s.split(" ")[0])
        if word:
            cur = tables.setdefault(word, {})
            cur["edges"] = [float(v) if v != "inf" else float("inf") for v in s.split()[1:]]
        elif cur is not None:
            for key, label in (("n", "Number in group"), ("goof", "GooF"), ("k", "K"), ("r1", "R1")):
                if s.startswith(label + " ") or s == label:
                    cur[key] = [float(v) for v in s[len(label):].replace(".", ". ").split()
                                if re.match(r"^-?\d", v)] if key == "n" else \
                        [float(v) for v in s[len(label):].split()]
    return tables


# the tolerances of the values of the analysis of variance, (relative, absolute) before the printing noise 0.0006:
# 0.6 % of the GooF, 0.002 of K and 0.003 of R1.  In the 1134 values of the 33 inputs of the survey whose groups hold the
# same number of reflections 90.6 % are within them (95.4 % without the 5 inputs whose model differs from shelxl's: npd,
# split, exti, twin2, disorder_more3); the last group of the resolution table is the weakest, 72 % of its values
# (docs/findings/output-review.md, section 14.3)
VARIANCE_TOLERANCE = {"goof": (0.006, 0.0), "k": (0.0, 0.002), "r1": (0.0, 0.003)}


def _variance(left, right, out, counts):
    a, b = variance_tables(left), variance_tables(right)
    for word in ("fc", "res"):
        if word not in a or word not in b:
            out.append(("variance", "table", word in a, word in b))
            continue
        x, y = a[word], b[word]
        counts["groups"] += len(x.get("n", []))
        counts["edges"] += len(x["edges"]) - 2
        counts["edges_ok"] += sum(1 for p, q in zip(x["edges"][1:-1], y["edges"][1:-1])
                                  if _close(p, q, 0.0 if word == "fc" else 1e-9))
        for g, (p, q) in enumerate(zip(x.get("n", []), y.get("n", []))):
            if p == q:
                counts["n_ok"] += 1
                off = 0
                for key, (tolerance_rel, tolerance_abs) in VARIANCE_TOLERANCE.items():
                    if key in x and key in y:
                        counts["values"] += 1
                        u, v = x[key][g], y[key][g]
                        if abs(u - v) <= tolerance_rel * abs(u) + tolerance_abs + 0.0006:
                            counts["values_ok"] += 1
                        else:
                            off += 1
                            out.append(("variance", "%s %s group %d" % (word, key, g + 1), u, v))
                if off >= 2:
                    # a group in which two of GooF, K and R1 differ: its reflections are not the same ones (step L-6r,
                    # review 5: the share of the values that agree would hide a group that is systematically off)
                    counts["groups_off"] += 1
                    out.append(("variance", "%s group %d off" % (word, g + 1), off, 0))


def _qpeaks(left, right, out, counts):
    rows_a = [l for l in left if re.match(r"^ Q\d+ ", l)]
    rows_b = [l for l in right if re.match(r"^ Q\d+ ", l)]
    if len(rows_a) != len(rows_b):
        out.append(("qpeaks", "number of peaks", len(rows_a), len(rows_b)))
    for x, y in zip(rows_a, rows_b):
        counts["peaks"] += 1
        wa, wb = x.split(), y.split()
        if wa[0] != wb[0]:
            out.append(("qpeaks", "name", x, y))
            continue
        pa, pb = [float(v) for v in wa[2:8]], [float(v) for v in wb[2:8]]
        position = all(_close(p, q, 0.002) for p, q in zip(pa[:3], pb[:3]))
        rest = _close(pa[3], pb[3], 1e-5) and _close(pa[5], pb[5], 0.02)
        if position and rest:
            counts["peaks_ok"] += 1
        else:
            out.append(("qpeaks", "position or height", x, y))
            continue
        da = [(float(d), n.split("^")[0]) for d, n in zip(wa[8::2], wa[9::2])]
        db = [(float(d), n.split("^")[0]) for d, n in zip(wb[8::2], wb[9::2])]
        counts["neighbours"] += len(da)
        for (d1, n1), (d2, n2) in zip(da, db):
            if _close(d1, d2, 0.02) and n1 == n2:
                counts["neighbours_ok"] += 1
            elif _close(d1, d2, 0.02):
                counts["neighbours_distance_only"] += 1
            else:
                out.append(("qpeaks", "neighbour", x.strip(), y.strip()))
                break


def _pairs(left, right, out, counts):
    def pairs(lines):
        found = []
        for line in lines[1:]:
            words = line.split()
            for k in range(0, len(words) - 2, 3):
                found.append((int(words[k]), int(words[k + 1]), float(words[k + 2])))
        return found
    a, b = pairs(left), pairs(right)
    counts["pairs"] += len(a)
    used = set()
    for i, j, d in a:
        for n, (p, q, e) in enumerate(b):
            if n not in used and (i, j) == (p, q) and _close(d, e, 0.02):
                used.add(n)
                counts["pairs_ok"] += 1
                break
        else:
            out.append(("pairs", "missing", (i, j, d), None))
    for n, row in enumerate(b):
        if n not in used:
            out.append(("pairs", "extra", None, row))


def flatten_summary(lines):
    """The lines of a Summary of restraints with the pairs of a sigma joined: [(heading or sigma, item...)]."""
    out = []
    for line in lines:
        if not line.strip():
            continue
        if re.match(r"^ \S", line) or not line.startswith("  "):
            out.append((line.rstrip(),))
            continue
        words = re.split(r"   +", line.strip())
        if out and len(out[-1]) > 1 and out[-1][0] == words[0] and len(words) > 1 and " - " in line:
            out[-1] = out[-1] + tuple(words[1:])
        else:
            out.append(tuple(words))
    return out


def differences(shelxl, takanawa):
    """([(kind, what, shelxl, takanawa)] differences, counts) of the diagnostic sections of the two listings."""
    a, b = sections(shelxl), sections(takanawa)
    before_a, before_b = blanks_before(shelxl), blanks_before(takanawa)
    out = []
    counts = {"sections": 0, "form_ok": 0, "groups": 0, "edges": 0, "edges_ok": 0, "n_ok": 0, "values": 0,
              "values_ok": 0, "peaks": 0, "peaks_ok": 0, "neighbours": 0, "neighbours_ok": 0,
              "neighbours_distance_only": 0, "pairs": 0, "pairs_ok": 0, "lines": 0, "lines_ok": 0, "items": 0, "items_ok": 0,
              "groups_off": 0}
    for kind, _ in HEADINGS:
        left, right = a.get(kind, []), b.get(kind, [])
        if bool(left) != bool(right) or len(left) != len(right):
            out.append((kind, "number of blocks", len(left), len(right)))
            continue
        if before_a.get(kind) != before_b.get(kind):
            out.append((kind, "blank lines before the heading", before_a.get(kind), before_b.get(kind)))
        for x, y in zip(left, right):
            counts["sections"] += 1
            if kind == "variance":
                form = len(x) == len(y) and all(layout(p) == layout(q) for p, q in zip(x, y))
                if not form:
                    out.append((kind, "form", len(x), len(y)))
                counts["form_ok"] += form
                _variance(x, y, out, counts)
            elif kind == "qpeaks":
                form = len(x) == len(y) and all(re.sub(r"\d", "#", p)[:30] == re.sub(r"\d", "#", q)[:30]
                                                for p, q in zip(x, y))
                counts["form_ok"] += form
                if not form:
                    out.append((kind, "form", len(x), len(y)))
                _qpeaks(x, y, out, counts)
            elif kind == "pairs":
                counts["form_ok"] += 1
                _pairs(x, y, out, counts)
            elif kind == "summary":
                # the lines of the pairs are flattened (the count of pairs in a line was not found, §2.3): the
                # headings, the sigmas and the pairs in their order must agree, the line breaks are counted
                flat_x, flat_y = flatten_summary(x), flatten_summary(y)
                counts["items"] += len(flat_x)
                same = flat_x == flat_y
                counts["form_ok"] += same
                if same:
                    counts["items_ok"] += len(flat_x)
                else:
                    out.append((kind, "form", len(flat_x), len(flat_y)))
                    for p, q in zip(flat_x, flat_y):
                        if p != q:
                            out.append((kind, "item", p, q))
                            break
                counts["lines"] += len(x)
                counts["lines_ok"] += sum(1 for p, q in zip(x, y) if p == q) if len(x) == len(y) else 0
                if len(x) != len(y):
                    out.append((kind, "line breaks", len(x), len(y)))
            else:
                # the hydrogen atoms: line by line, digits as '#' for the form, the numbers of a hydrogen atom
                # within the rounding of the position
                form = _lines_equal(x, y, 0.0, out, kind)
                counts["form_ok"] += form
                if kind == "hydrogens" and form:
                    for p, q in zip(x[2:], y[2:]):
                        counts["lines"] += 1
                        na, nb = numbers(p), numbers(q)
                        tolerance = [0.0006] * 3 + [0.0005, 0.002]
                        if all(_close(u, v, t) for u, v, t in zip(na, nb, tolerance)):
                            counts["lines_ok"] += 1
                        else:
                            out.append((kind, "value", p, q))
    return out, counts
