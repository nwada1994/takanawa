"""Compare the name.cif of takanawa with that of SHELXL 2025/1, item by item and loop row by loop row (development tool).

    python scripts/dev/compare_cif.py --work DIR [--jobs 4] SHELXL.cif ...

Each argument is a name.cif that SHELXL wrote, with the name.ins of the run beside it (name.hkl and name.fab beside it, or
taken from the text that the CIF embeds).  takanawa runs on a copy of the input in DIR/<n>; the f' and f'' of the CIF go into
the copy as DISP (mu unchanged, as takanawa would have found it), so that the two runs scatter alike.  Nothing is compared of
the program's own name and of the sentences that each program writes in its own words (OWN_WORDS).  The sentences that say
what was done (MEANINGS: the twin, the completeness, the .fab, the merging, the absolute structure) are compared by what they
say (`meaning`), not by their words.

For every item: same, close (a difference of the order of the last digit or of the su), different, ours '?' where SHELXL
has a value, or missing.  For every loop: rows missing or extra, rows out of order, and each column as for the items.  The
shape of the file (the order of the tags and of the blank lines, and the column of each value) is compared apart.
The totals go to DIR/summary.json, the differences of each case to DIR/<n>/diff.txt.
"""

from __future__ import annotations

import argparse
import collections
import difflib
import json
import math
import re
import subprocess
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

# items whose text each program writes itself, or that name the program
OWN_WORDS = {
    "_audit_creation_method", "_computing_structure_refinement", "_shelx_space_group_comment", "_geom_special_details",
    "_atom_type_scat_source", "_refine_ls_extinction_method", "_shelx_res_file", "_shelx_res_checksum",
}
# items with a sentence in each program's words that says what was done: the meaning is compared
MEANINGS = {"_reflns_special_details", "_refine_special_details", "_refine_ls_abs_structure_details"}
LEFT_OUT = {"_shelx_shelxl_version_number"}
# the columns that name a row of each loop
KEYS = {
    "_atom_type_symbol": 1, "_space_group_symop_operation_xyz": 1, "_atom_site_label": 1, "_atom_site_aniso_label": 1,
}


def tokens(text):
    """(kind, value) of the words of a CIF: data, loop, tag, bare, quoted, text."""
    lines = text.replace("\r\n", "\n").split("\n")
    i = 0
    while i < len(lines):
        line = lines[i]
        pos = 0
        if line.startswith(";"):
            body = [line[1:]]
            i += 1
            while i < len(lines) and not lines[i].startswith(";"):
                body.append(lines[i])
                i += 1
            yield "text", "\n".join(body)
            line = lines[i][1:] if i < len(lines) else ""
        while pos < len(line):
            c = line[pos]
            if c in " \t\r":
                pos += 1
                continue
            if c == "#":
                break
            if c in "'\"":
                end = pos + 1
                while True:
                    end = line.find(c, end)
                    if end < 0:
                        end = len(line)
                        break
                    if end + 1 >= len(line) or line[end + 1] in " \t\r":
                        break
                    end += 1
                yield "quoted", line[pos + 1:end]
                pos = end + 1
                continue
            end = pos
            while end < len(line) and line[end] not in " \t\r":
                end += 1
            word = line[pos:end]
            pos = end
            lower = word.lower()
            if lower.startswith("data_"):
                yield "data", word[5:]
            elif lower == "loop_":
                yield "loop", word
            elif word.startswith("_"):
                yield "tag", word
            else:
                yield "bare", word
        i += 1


def parse(text):
    """({tag: value} of the single items, {first tag of a loop: (tags, rows)}, the tags in the order of the file)."""
    words = list(tokens(text))
    items, loops, order = {}, {}, []
    k = 0
    values = ("bare", "quoted", "text")
    while k < len(words):
        kind, value = words[k]
        if kind == "tag":
            tag = value.lower()
            order.append(tag)
            if k + 1 < len(words) and words[k + 1][0] in values:
                items[tag] = words[k + 1][1]
                k += 1
            else:
                items[tag] = None
        elif kind == "loop":
            tags = []
            k += 1
            while k < len(words) and words[k][0] == "tag":
                tags.append(words[k][1].lower())
                k += 1
            row_values = []
            while k < len(words) and words[k][0] in values:
                row_values.append(words[k][1])
                k += 1
            order += tags
            loops[tags[0]] = (tags, [tuple(row_values[a:a + len(tags)]) for a in range(0, len(row_values), len(tags))])
            continue
        k += 1
    return items, loops, order


NUMBER = re.compile(r"^([-+]?)(\d*)(\.(\d*))?(\((\d+)\))?$")


def read_number(text):
    """(value, su or None, unit of the last digit) of 1.234(5), or None."""
    m = NUMBER.match(text)
    if not m or not (m.group(2) or m.group(4)):
        return None
    value = float(m.group(1) + (m.group(2) or "0") + (m.group(3) or ""))
    unit = 10.0 ** -len(m.group(4) or "")
    su = int(m.group(6)) * unit if m.group(6) else None
    return value, su, unit


def meaning(tag, text):
    """What a sentence of `tag` says, in either program's words: '?', or a tuple of the facts in it."""
    words = " ".join((text or "").split())
    if words == "?":
        return "?"

    def number(pattern):
        found = re.search(pattern, words)
        return int(found.group(1)) if found else None

    if tag == "_refine_special_details":
        return ("components", number(r"(\d+)[- ]components?"), "inversion twin", "inversion twin" in words,
                "perfect", "perfect" in words)
    if tag == "_reflns_special_details":
        return ("merged", "Reflections were merged" in words or "averaged equivalent reflections" in words,
                "fab", ".fab" in words, "completeness of component", number(r"twin component (\d+)"))
    quotients = number(r"(\d+) quotients")
    if quotients is not None:
        return ("quotients", quotients)
    lower = words.lower()
    for fact, pattern in (("classical preferred", r"classical.*lower"), ("classical, no quotients", r"no quotients"),
                          ("perfect inversion twin", r"perfect inversion twin"),
                          ("inversion twin", r"refined as an inversion twin"),
                          ("the twinning inverts", r"(involves|includes an) inversion"),
                          ("no f''", r"(are|is) zero")):
        if re.search(pattern, lower):
            return (fact,)
    return ("other", words)


def grade(ours, theirs):
    """'same', 'close', 'different' or 'unknown' (ours is '?' where theirs is not)."""
    if ours == theirs:
        return "same"
    if ours == "?" and theirs != "?":
        return "unknown"
    a, b = read_number(ours or ""), read_number(theirs or "")
    if a is None or b is None:
        return "different"
    unit = max(a[2], b[2])
    su = max(a[1] or 0.0, b[1] or 0.0)
    if abs(a[0] - b[0]) > max(2.01 * unit, 0.51 * su):
        return "different"
    if (a[1] is None) != (b[1] is None):
        return "different" if su > 2.01 * unit else "close"
    if a[1] is not None and abs(a[1] - b[1]) > max(1.01 * unit, 0.15 * su):
        return "different"
    return "close"


def row_key(loop, row):
    """What makes a row of a loop that row: the labels of its atoms and their symmetry codes."""
    tags = loop
    if tags[0] in KEYS:
        return row[:KEYS[tags[0]]]
    return tuple(v for tag, v in zip(tags, row) if "label" in tag or "site_symmetry" in tag)


def shape(text):
    """The lines of a CIF without the values: tags with the column of their value, blank lines, loop_."""
    out = []
    in_text = False
    in_rows = False
    for line in text.replace("\r\n", "\n").split("\n"):
        if in_text:
            if line.startswith(";"):
                in_text = False
                out.append(";")
            continue
        if line.startswith(";"):
            in_text = True
            out.append(";")
        elif line.startswith("_"):
            words = line.split(None, 1)
            if words[0].lower() in LEFT_OUT:
                continue
            column = ""
            if len(words) > 1 and words[0].lower() not in OWN_WORDS | MEANINGS and not words[0].startswith("_refine_diff"):
                column = " %d" % (len(line) - len(words[1].lstrip()))
            out.append(words[0] + column)
            in_rows = False
        elif line.startswith(" _"):
            out.append(line)
            in_rows = True
        elif line.strip() == "" or line == "loop_":
            out.append(repr(line))
            in_rows = False
        elif not in_rows:
            out.append("value")
    return out


def compare(ours_text, theirs_text):
    """(Counter of (name, grade), lines of the differences)."""
    ours_items, ours_loops, ours_order = parse(ours_text)
    items, loops, order = parse(theirs_text)
    counts, lines = collections.Counter(), []

    def note(name, result, detail=""):
        counts[(name, result)] += 1
        if result not in ("same",):
            lines.append("%s %s %s" % (result, name, detail))

    loop_tags = {tag for tags, _ in loops.values() for tag in tags}
    for tag, value in items.items():
        if tag in OWN_WORDS or tag in LEFT_OUT:
            continue
        if tag not in ours_items:
            note(tag, "missing", repr(value)[:80])
        elif tag in MEANINGS:
            a, b = meaning(tag, ours_items[tag]), meaning(tag, value)
            note(tag, "same" if a == b else "unknown" if a == "?" else "different", "ours %s theirs %s" % (a, b))
        else:
            note(tag, grade(ours_items[tag], value), "ours %s theirs %s" % (repr(ours_items[tag])[:60], repr(value)[:60]))
    for tag in ours_items:
        if tag not in items and tag not in loop_tags and tag not in OWN_WORDS:
            note(tag, "extra", repr(ours_items[tag])[:80])
    for first, (tags, rows) in loops.items():
        ours_tags, ours_rows = ours_loops.get(first, (tags, []))
        keys = [row_key(tags, row) for row in rows]
        ours_keys = [row_key(ours_tags, row) for row in ours_rows]
        theirs_by_key = dict(zip(keys, rows))
        ours_by_key = dict(zip(ours_keys, ours_rows))
        for key in keys:
            if key not in ours_by_key:
                note(first + " rows", "missing", " ".join(key))
        for key in ours_keys:
            if key not in theirs_by_key:
                note(first + " rows", "extra", " ".join(key))
        common = [k for k in keys if k in ours_by_key]
        ours_common = [k for k in ours_keys if k in theirs_by_key]
        matcher = difflib.SequenceMatcher(a=common, b=ours_common, autojunk=False)
        ordered = sum(block.size for block in matcher.get_matching_blocks())
        counts[(first + " rows", "same")] += ordered
        if ordered < len(common):
            counts[(first + " rows", "order")] += len(common) - ordered
            lines.append("order %s: %d rows out of place" % (first, len(common) - ordered))
        for key in common:
            for tag, a, b in zip(tags, ours_by_key[key], theirs_by_key[key]):
                if tag in OWN_WORDS or "label" in tag or first == "_space_group_symop_operation_xyz":
                    continue
                note(tag, grade(a, b), "%s ours %s theirs %s" % (" ".join(key), a, b))
    for first in ours_loops:
        if first not in loops:
            note(first + " rows", "extra", "the whole loop (%d rows)" % len(ours_loops[first][1]))
    a, b = shape(theirs_text), shape(ours_text)
    differences = [line for line in difflib.unified_diff(a, b, lineterm="", n=0) if line[:1] in "+-"
                   and not line.startswith(("+++", "---"))]
    counts[("shape", "same" if not differences else "different")] += 1
    lines += ["shape " + line for line in differences]
    return counts, lines


def embedded(cif_text, tag):
    """The text that the CIF holds under `tag`, or None."""
    lines = cif_text.split("\n")
    for i, line in enumerate(lines):
        if line.rstrip() == tag:
            start = next(j for j in range(i + 1, len(lines)) if lines[j].startswith(";"))
            end = next(j for j in range(start + 1, len(lines)) if lines[j].startswith(";"))
            body = [lines[start][1:]] + lines[start + 1:end]
            if body and body[0] == "":
                body = body[1:]
            return "\n".join(body) + "\n"
    return None


def with_disp(ins_text, cif_text):
    """The .ins with DISP for every SFAC element without one, with the f' and f'' of SHELXL's CIF and the mu that takanawa
    finds without a DISP."""
    from takanawa import cellsummary
    from takanawa.shelx import insfile
    from cctbx.eltbx import attenuation_coefficient

    ins = insfile.read(ins_text)
    have = {label.upper() for label in ins.disp}
    _, loops, _ = parse(cif_text)
    tags, rows = loops.get("_atom_type_symbol", ((), []))
    table = {row[0].upper(): row for row in rows}
    added = []
    for label in ins.sfac:
        row = table.get(label.upper())
        if label.upper() in have or row is None:
            continue
        symbol, _ = cellsummary._element_and_mass(label)
        mu_rho = attenuation_coefficient.get_table(symbol).mu_rho_at_angstrom(ins.wavelength)
        mu = mu_rho * cellsummary.weight(symbol) / cellsummary.AVOGADRO * 1e24
        added.append("DISP $%s %s %s %.5f" % (label, row[tags.index("_atom_type_scat_dispersion_real")],
                                             row[tags.index("_atom_type_scat_dispersion_imag")], mu))
    out, done = [], False
    for line in ins_text.split("\n"):
        if not done and line[:4].upper() == "UNIT":
            out += added
            done = True
        out.append(line)
    return "\n".join(out)


def one(task):
    number_, cif_path, work, threads = task
    cif_path = Path(cif_path)
    theirs = cif_path.read_bytes().decode("latin-1")
    ins_path = cif_path.with_suffix(".ins")
    directory = Path(work) / str(number_)
    directory.mkdir(parents=True, exist_ok=True)
    for stale in directory.iterdir():
        stale.unlink()
    name = cif_path.stem
    try:
        ins_text = ins_path.read_bytes().decode("latin-1")
        (directory / (name + ".ins")).write_bytes(with_disp(ins_text, theirs).encode("latin-1"))
        for suffix, tag in ((".hkl", "_shelx_hkl_file"), (".fab", "_shelx_fab_file")):
            beside = cif_path.with_suffix(suffix)
            text = None if beside.exists() else embedded(theirs, tag)
            if beside.exists():
                (directory / (name + suffix)).write_bytes(beside.read_bytes())
            elif text is not None:
                (directory / (name + suffix)).write_bytes(text.encode("latin-1"))
        process = subprocess.run([sys.executable, "-m", "takanawa", "-t%d" % threads, name], cwd=directory,
                                 capture_output=True, timeout=3600)
        (directory / "stdout.txt").write_bytes(process.stdout + process.stderr)
        written = directory / (name + ".cif")
        if not written.exists():
            return str(cif_path), None, "takanawa wrote no %s.cif" % name
        counts, lines = compare(written.read_bytes().decode("latin-1"), theirs)
    except Exception as error:      # noqa: BLE001 - one case must not stop the others
        return str(cif_path), None, "%s: %s" % (type(error).__name__, error)
    (directory / "diff.txt").write_text("%s\n%s\n" % (cif_path, "\n".join(lines)))
    return str(cif_path), dict(("%s\t%s" % key, n) for key, n in counts.items()), None


def table(total, cases):
    """Text lines: one per item with the numbers of its grades."""
    grades = ("same", "close", "different", "unknown", "missing", "extra", "order")
    names = {}
    for (name, result), n in total.items():
        names.setdefault(name, {})[result] = n
    lines = ["%-52s" % "item" + "".join("%10s" % g for g in grades) + "  cases with other than same"]
    for name, row in names.items():
        lines.append("%-52s" % name + "".join("%10d" % row.get(g, 0) for g in grades)
                     + "  %d" % len(cases.get(name, ())))
    return lines


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("cif", nargs="+")
    parser.add_argument("--work", required=True)
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument("--threads", type=int, default=1)
    args = parser.parse_args(argv)
    work = Path(args.work)
    work.mkdir(parents=True, exist_ok=True)
    tasks = [(k, path, str(work), args.threads) for k, path in enumerate(args.cif)]
    total, cases, failures = collections.Counter(), collections.defaultdict(set), []
    with ProcessPoolExecutor(max(1, args.jobs)) as pool:
        for k, (path, counts, error) in enumerate(pool.map(one, tasks)):
            if error:
                failures.append((k, path, error))
                continue
            for key, n in counts.items():
                name, result = key.split("\t")
                total[(name, result)] += n
                if result != "same":
                    cases[name].add(k)
    lines = table(total, cases)
    lines += ["", "%d cases, %d failed" % (len(tasks), len(failures))]
    lines += ["  %d %s: %s" % failure for failure in failures]
    (work / "summary.txt").write_text("\n".join(lines) + "\n")
    (work / "summary.json").write_text(json.dumps(
        {"counts": {"%s\t%s" % key: n for key, n in total.items()},
         "cases": {name: sorted(value) for name, value in cases.items()},
         "failures": failures, "paths": args.cif}))
    print("\n".join(lines))


if __name__ == "__main__":
    main()
