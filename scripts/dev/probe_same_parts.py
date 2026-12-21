"""SAME and FLAT with atoms in several PARTs: random disordered fragments, the distance groups (SAME) and the lists of atoms (FLAT) of
shelxl and of takanawa (docs/findings/same.md).

    PYTHONPATH=src env/bin/python scripts/dev/probe_same_parts.py KIND FIRST LAST     KIND: plain, ends, residues, more, binds or flat
    (PROBE_THREADS=1 for one shelxl at a time; 2 by default)

`plain`: `SAME` with a range, a list or names with a PART before the second of two fragments; `ends`: ranges whose ends are any two
atoms, named with their PART; `residues`: `SAME_TOL` and `SAME_*` over two or three residues; `more`: hydrogen atoms (named in the list too), an atom without
a bond among those that follow, `BIND 1 2`, names with the PARTs written for both, and the first fragment in a residue (`SAME_2 C1 > C5`,
`SAME C1_2 > C5_2`); `binds`: 3 to 5 PARTs with numbers that do not follow each other, positive and negative, in an order of the file, atoms of the same
names in several of them in the SAME list, and `BIND m n` by design (for 3 PARTs a chain with each of them in the middle, one link, all; for
4 or 5 all of them, cliques, one link, or a random graph that is a chain or a star; the numbers with or without their signs; sometimes one to a
PART that no atom is in), in a P1 cell (the fragments of the other kinds meet each other's inversion images, where the bond radii of the programs
differ); at the end it counts the inputs where the rule makes 2 columns or more (`rule`) and of them the chains of 3 PARTs (`chain3`);
`flat`: the same PARTs and `BIND` in a random graph with a FLAT of names, some with their PART
written, and the lists of atoms that the program makes of it (`Sigma and atoms for FLAT`).  A chain or a star of 4 PARTs or more is stopped by
takanawa by name (`BIND m n links some of`), which the probe counts as stopped, and no other error.  A fragment is a branched chain of carbon
atoms in which a run of atoms has positions in two or three PARTs, with names of their own, the same names, or both.  The groups are
read from `Sigma and equivalent (non)bonds for SAME, SADI and NCSY` of name.lst (L.S. 0, MORE 3).
"""
from __future__ import annotations

import os
import random
import re
import sys
from concurrent.futures import ThreadPoolExecutor
from itertools import combinations
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))
from takanawa import restraints  # noqa: E402
from takanawa.dev import shelxl  # noqa: E402
from takanawa.shelx import build  # noqa: E402

STOPPED = "BIND m n links some of"      # the message of the inputs that takanawa stops by name (a chain or a star of 4 PARTs or more)
CELL = (16., 17., 18.)
SHIFTS = ((-.5, .45, -.1), (.45, .55, -.4), (-.4, -.5, .5), (.5, -.6, -.45))   # of the 3rd PART on
LETTERS = 'abcdefghij'
SOF = {0: "11", 1: "21", 2: "-21", 3: "10.3", -1: "21", -2: "-21"}


def ins_text(items, extra=(), cycles=0, more=3, osf=0.9, shake=0.0, seed=1, latt=1):
    """`items`: (name, part, xyz in A), or a string for lines as they are.  `latt`: -1 for P1 (the fragments of `binds` would meet the
    inversion images of each other, where the programs' bond radii differ: spec D-22)."""
    rng = random.Random(seed)
    lines = ["TITL same", "CELL 0.71073 16 17 18 90 90 90", "ZERR 2 0 0 0 0 0 0", "LATT %d" % latt, "SFAC C H", "DISP C 0 0 0", "DISP H 0 0 0",
             "UNIT 60 40",
             "L.S. %d" % cycles, "MORE %d" % more, *extra, "WGHT .1", "FVAR %g .6" % osf]
    part = 0
    for item in items:
        if isinstance(item, str):
            lines.append(item)
            part = 0 if "PART 0" in item else part
            continue
        name, p, xyz = item
        if p != part:
            lines.append("PART %d" % p)
            part = p
        xyz = (np.array(xyz) + [rng.gauss(0, shake) for _ in range(3)]) / CELL
        lines.append("%-4s %d %.5f %.5f %.5f %s .04" % (name, 2 if name[0] == "H" else 1, *xyz, SOF.get(p, "10.3")))
    return "\n".join(lines + ["PART 0", "HKLF 4", "END", ""])


def noise_hkl():
    rng = np.random.default_rng(1)
    lines = ["%4d%4d%4d%8.2f%8.2f" % (h, k, l, rng.uniform(1, 500), 5.) for h in range(-6, 7) for k in range(7) for l in range(7)
             if (h, k, l) > (0, 0, 0)]
    return "\n".join(lines) + "\n   0   0   0    0.00    0.00\n"


def model_hkl(ins):
    """The data of the model of `ins`, with noise."""
    xs = build.build(ins).xray_structure
    ms = xs.build_miller_set(anomalous_flag=False, d_min=.95)
    f = ms.structure_factors_from_scatterers(xs, algorithm="direct").f_calc().norm().data()
    k, rng = 9000 / max(f), np.random.default_rng(3)
    lines = ["%4d%4d%4d%8.2f%8.2f" % (*h, v * k + rng.normal(0, .02 * v * k + 1), .02 * v * k + 1) for h, v in zip(ms.indices(), f)]
    return "\n".join(lines) + "\n   0   0   0    0.00    0.00\n"


def fragment(rng, origin, n, prefix, parts, style, disordered):
    sites = [np.zeros(3)]
    for i in range(1, n):
        back = sites[i - 1] if i % 4 != 3 or i < 2 else sites[i - 2]
        for _ in range(200):
            v = np.array([rng.gauss(0, 1) for _ in range(3)])
            site = back + v / np.linalg.norm(v) * 1.48
            if all(np.linalg.norm(site - s) > 2.15 for s in sites if s is not back):
                break
        sites.append(site)
    out, k = [], 0
    while k < n:
        if k not in disordered:
            out.append(("%s%d" % (prefix, k + 1), 0, sites[k] + origin))
            k += 1
            continue
        end = k
        while end < n and end in disordered:
            end += 1
        for q, part in enumerate(parts):
            shift = np.array((.12, -.2, .62)) * q if q < 2 else np.array(SHIFTS[q - 2])
            for m in range(k, end):
                letter = "ABDEFG"[q] if style == "letters" or (style == "mixed" and m % 2) else ""
                out.append(("%s%d%s" % (prefix, m + 1, letter), part, sites[m] + origin + shift))
        k = end
    return out


def run_of(rng, n):
    start = rng.randint(0, n - 1)
    return set(range(start, min(n, start + rng.randint(1, 3))))


def clear(atoms, linked=False, tight=False, links=None):
    """No two atoms at a distance where the bond radii of the programs could differ (spec D-22), and no name twice in PART n and -n.
    `tight`: no two atoms of different names closer than 1 A (a fragment that was not laid out leaves some).  `links`: the pairs of
    PART numbers (without their signs) that a `BIND` links; then only the pairs of atoms that a bond table can bond are looked at (an
    atom of PART 0, two of the same PART, two of linked PARTs), and `tight` means 0.6 A (shelxl does not bond atoms closer than 0.5 A)."""
    if len({(name, abs(part)) for name, part, _ in atoms}) < len(atoms):
        return False
    if links is not None:
        def bonded(a, b):
            return not a[1] or not b[1] or abs(a[1]) == abs(b[1]) or frozenset((abs(a[1]), abs(b[1]))) in links
        pairs = [(a, b) for i, a in enumerate(atoms) for b in atoms[:i] if bonded(a, b)]
        return not any(1.9 < (d := np.linalg.norm(np.array(a[2]) - np.array(b[2]))) < 2.16 or (tight and a[0] != b[0] and d < .6)
                       for a, b in pairs)
    if tight and any(np.linalg.norm(np.array(a[2]) - np.array(b[2])) < 1. for i, a in enumerate(atoms) for b in atoms[:i] if a[0] != b[0]):
        return False
    return not any(1.9 < np.linalg.norm(np.array(a[2]) - np.array(b[2])) < 2.16 for i, a in enumerate(atoms) for b in atoms[:i]
                   if linked or not (a[1] and b[1] and abs(a[1]) != abs(b[1])))


def tag(atom):
    return atom[0] + ("^" + LETTERS[abs(atom[1]) - 1] if atom[1] else "")


def two_fragments(seed, ends, parts=None, disordered=False):
    """`disordered`: the first fragment has a run of atoms in all the PARTs, with the same names in them for some (`binds`)."""
    rng = random.Random(seed)
    n = rng.randint(4, 7)
    parts = parts or rng.choice([(1, 2), (1, 2), (2, 1), (-1, -2), (1, 2, 3), (1, -1)])
    style = rng.choice(["names", "mixed"] if ends or disordered else ["letters", "names", "mixed"])
    first = fragment(rng, (4, 4, 4), n, "C", parts, style, set() if rng.random() < .2 and not disordered else run_of(rng, n))
    second = fragment(rng, (9.5, 12, 13), n, "C1", rng.choice([parts, (1, 2)]), rng.choice(["letters", "names", "mixed"]),
                      set() if rng.random() < .25 else run_of(rng, n))
    names = [a[0] for a in first]
    unique = list(dict.fromkeys(names))
    single = [x for x in unique if names.count(x) == 1]
    form = "ends" if ends else rng.choice(["range", "range", "list", "partial", "back", "parts"])
    if form == "ends":
        i, j = sorted(rng.sample(range(len(first)), 2))
        words = "%s > %s" % (tag(first[i]), tag(first[j])) if rng.random() < .75 else "%s < %s" % (tag(first[j]), tag(first[i]))
    elif form in ("range", "back") and len(single) >= 2:
        i, j = sorted(rng.sample(range(len(single)), 2))
        words = "%s > %s" % (single[i], single[j]) if form == "range" else "%s < %s" % (single[j], single[i])
    elif form == "parts" and any(a[1] for a in first):
        part = abs(rng.choice([a[1] for a in first if a[1]]))
        words = " ".join(x if names.count(x) == 1 else x + "^" + LETTERS[part - 1] for x in unique)
    else:
        words = " ".join(rng.sample(unique, max(2, len(unique) - 1)) if form == "partial" else unique)
    # atoms after the second fragment, one of them without a bond
    rest = [("C2%d" % i, 0, (13. + 1.45 * (i % 2), 3. + 2.9 * (i // 2), 9.)) for i in range(1 if rng.random() < .5 else 2, 6)]
    return first + ["SAME " + words] + second + rest


def bind_lines(rng, parts):
    """`BIND m n` lines over `parts` (signed PART numbers in the order of the file): for 3 PARTs a chain (the middle one is any of the 3: BIND
    1 2 and 2 3, 1 2 and 1 3, 1 3 and 2 3), one link (the third PART is not linked), all three; for 4 or 5 PARTs all of them linked each
    to each, cliques, one link, or a random graph (a chain or a star that takanawa stops).  Each line has the numbers as in the file or,
    now and then, without their signs; now and then there is one to a PART that no atom is in."""
    count = len(parts)
    links = []
    if count == 3:
        form = rng.choice(["chain"] * 5 + ["one"] * 2 + ["all"] * 2 + ["graph"])
        centre = rng.choice(parts)
        if form == "chain":
            links = [(centre, p) for p in parts if p != centre]
        elif form == "one":
            links = [tuple(rng.sample(parts, 2))]
        elif form == "all":
            links = list(combinations(parts, 2))
    else:
        form = rng.choice(["all"] * 3 + ["cliques"] * 2 + ["clique"] * 2 + ["one", "graph", "graph"])
        shuffled = rng.sample(parts, count)
        if form == "all":
            links = list(combinations(parts, 2))
        elif form == "cliques":
            cut = rng.randint(2, count - 2) if count > 3 else 2
            links = list(combinations(shuffled[:cut], 2)) + list(combinations(shuffled[cut:], 2))
        elif form == "clique":
            links = list(combinations(shuffled[:rng.randint(2, count - 1)], 2))
        elif form == "one":
            links = [tuple(shuffled[:2])]
    if form == "graph" or not links:
        links = [tuple(rng.sample(parts, 2)) for _ in range(rng.randint(2, 5))]
    outside = [q for q in (8, -9, 11) if q not in parts]
    if rng.random() < .15:
        links.append((rng.choice(parts), rng.choice(outside)))
    lines = []
    for a, b in links:
        if rng.random() < .2:
            a, b = abs(a), abs(b)
        lines.append("BIND %d %d" % ((a, b) if rng.random() < .5 else (b, a)))
    rng.shuffle(lines)
    return lines


def chains(seed):
    """`two_fragments` over 3 to 5 PARTs of numbers that do not follow each other, with the `BIND m n` of `bind_lines` over them; the first
    fragment is in all the PARTs, in some with the same names."""
    rng = random.Random(seed * 11 + 5)
    count = rng.choice([3] * 4 + [4] * 5 + [5])
    parts = tuple(q if rng.random() > .3 else -q for q in rng.sample(range(1, 8), count))
    return [*bind_lines(rng, parts), *two_fragments(seed, False, parts, disordered=True)]


def effect(items):
    """What the rule of the lists has to work on in the first SAME of an input (no shelxl): `parts`, the PARTs of its reference list;
    `shared`, whether a name is in two PARTs or more; `linked`, the pairs of those PARTs that `BIND m n` links; `groups`, the number of
    groups that `_part_groups` makes of them (the columns of the correspondences; None where there is no name in two PARTs, or where
    takanawa stops the input), `chain3`, 3 PARTs of which 2 pairs are linked; `rule`, the lists are split by the rule (two columns or
    more)."""
    from takanawa.shelx import insfile, restraints as source
    ins = insfile.read(input_text(items))
    instruction = next(i for i in source.read_instructions(ins) if i.keyword == "SAME")
    resolved, = source.Resolver(ins).resolve(instruction)
    ordered = resolved.ordered_atoms or resolved.atoms
    parts = list(dict.fromkeys(ref.part for ref in ordered if ref.part))
    names = {}
    for ref in ordered:
        names.setdefault((ins.atoms[ref.index].residue_number, ins.atoms[ref.index].name.upper()), set()).add(ref.part)
    shared = len(parts) > 1 and any(len(found) > 1 for found in names.values())
    links = source.part_links(ins)
    linked = sum(frozenset(pair) in links for pair in combinations(parts, 2))
    groups = None
    if shared:
        try:
            groups = len(restraints._part_groups(links, parts, "SAME", None))
        except insfile.ShelxError:
            pass
    return dict(parts=len(parts), shared=shared, linked=linked, groups=groups, chain3=len(parts) == 3 and linked == 2,
                rule=bool(groups and groups > 1))


def residues(seed):
    rng = random.Random(seed)
    n, count, style = rng.randint(3, 6), rng.choice([2, 2, 3]), rng.choice(["names", "names", "letters"])
    parts, shared, alike = rng.choice([(1, 2), (2, 1), (1, 2, 3)]), run_of(rng, n), rng.random() < .6
    every = [fragment(rng, [(3.5, 3.5, 4), (9.5, 11.5, 13), (4, 13, 9.5)][r], n, "C", parts, style,
                      shared if alike else set() if rng.random() < .3 else set(range(rng.randint(0, n - 1), n))) for r in range(count)]
    common = [x for x in dict.fromkeys(a[0] for a in every[-1]) if all(x in [a[0] for a in one] for one in every)]
    single = [x for x in common if all([a[0] for a in one].count(x) == 1 for one in every)]
    if len(common) < 2:
        return None
    words = " ".join(common)
    if len(single) >= 2 and rng.random() < .6:
        i, j = sorted(rng.sample(range(len(single)), 2))
        words = "%s > %s" % (single[i], single[j])
    out = ["SAME%s %s" % (rng.choice(["_TOL", "_*"]), words)]
    for r, one in enumerate(every):
        out += ["PART 0\nRESI %d TOL" % (r + 1), *one]
    return out


def more(seed):
    """`two_fragments` with what the first three kinds do not have."""
    rng = random.Random(seed * 7 + 1)
    items = two_fragments(seed, False)
    at = next(i for i, item in enumerate(items) if isinstance(item, str))
    first, rest = items[:at], items[at + 1:]
    names = [a[0] for a in first]
    single = [a for a in first if names.count(a[0]) == 1]
    form = rng.choice(["tagged", "tagged", "range", "list"])
    if form == "range" and len(single) >= 2:
        i, j = sorted(rng.sample(range(len(single)), 2))
        words = [single[i][0], ">", single[j][0]]
    elif form == "tagged":
        chosen = [a for a in first if rng.random() < .85] or first
        words = [tag(a) for a in chosen] if rng.random() < .5 else [tag(a) for a in sorted(chosen, key=lambda a: a[0])]
    else:
        words = list(dict.fromkeys(names))
    if rng.random() < .5:
        def with_hydrogen(atoms):
            out = []
            for name, part, xyz in atoms:
                out.append((name, part, xyz))
                if rng.random() < .4:
                    out.append(("H" + name[1:], part, np.array(xyz) + np.array((.3, -.5, .75))))
            return out

        first, rest = with_hydrogen(first), with_hydrogen(rest[:-4]) + rest[-4:]
        hydrogens = [a for a in first if a[0][0] == "H"]
        if hydrogens and form != "range" and rng.random() < .5:
            words.insert(rng.randint(1, len(words)), tag(rng.choice(hydrogens)))
        elif hydrogens and form == "range" and [a[0] for a in first].count(hydrogens[-1][0]) == 1 and first.index(hydrogens[-1]) > 0:
            words = [first[0][0], ">", hydrogens[-1][0]] if names.count(first[0][0]) == 1 else words
    if rng.random() < .4:
        rest.insert(rng.randint(0, 5), ("C30", 0, (13., 3., 4.5)))
    line = "SAME"
    if rng.random() < .35:
        first = ["PART 0\nRESI 2 TOL", *first, "PART 0\nRESI 1 TOL"]
        if rng.random() < .5:
            line = "SAME_2"
        else:
            words = [w if w == ">" else w.split("^")[0] + "_2" + ("^" + w.split("^")[1] if "^" in w else "") for w in words]
    bind = ["BIND 1 2"] if rng.random() < .3 else []
    return [*bind, *first, line + " " + " ".join(words), *rest]


def case(kind, seed):
    """The items of the input of this number: the first that `clear` takes of those made from it (for `binds`, those that have a name in
    two PARTs or more in the list of the SAME)."""
    for k in range(4000):
        items = (residues(seed * 1000 + k) if kind == "residues" else more(seed * 1000 + k) if kind == "more"
                 else chains(seed * 1000 + k) if kind == "binds" else two_fragments(seed * 1000 + k, kind == "ends"))
        if items is None:
            continue
        atoms = [i for i in items if not isinstance(i, str) and i[0][0] != "H"]
        if kind == "residues":          # names are those of a residue
            atoms = [(name + str(i), part, xyz) for i, (name, part, xyz) in enumerate(atoms)]
        if kind == "binds":
            links = {frozenset(abs(int(w)) for w in i.split()[1:]) for i in items if isinstance(i, str) and i.startswith("BIND")}
            if clear(atoms, tight=True, links=links) and effect(items)["shared"]:
                return items
        elif clear(atoms, linked=any(isinstance(i, str) and i.startswith("BIND") for i in items)):
            return items
    raise ValueError("no input for %s %d" % (kind, seed))


def flat_case(seed):
    """(the items, the BIND lines and the FLAT line) of a FLAT over 3 to 5 PARTs: numbers that do not follow each other, positive and
    negative, in an order of the file; names in all of them or in some, an atom of a name of its own for some; 2 to 5 `BIND m n` in a random
    graph (also to a PART that no atom is in)."""
    rng = random.Random(seed)
    count = rng.choice([3, 3, 4, 4, 5])
    numbers = [q if rng.random() > .3 else -q for q in rng.sample(range(1, 8), count)]
    order = list(numbers)
    mode = rng.choice(["ascending", "descending", "random", "random", "random"])
    if mode == "random":
        rng.shuffle(order)
    else:
        order.sort(reverse=mode == "descending")
    shared = rng.sample(["C3", "C4", "C7", "C8", "C9"], rng.choice([3, 3, 4]))
    members = {name: set(numbers) if rng.random() < .6 else set(rng.sample(numbers, rng.randint(2, count))) for name in shared}
    own = {q: ["N%d" % abs(q)] if rng.random() < .3 or not any(q in m for m in members.values()) else [] for q in numbers}
    sites = []

    def site():
        while True:
            xyz = np.array([rng.uniform(3.5, 7.5) for _ in range(3)])
            if all(np.linalg.norm(xyz - other) > .9 for other in sites):
                sites.append(xyz)
                return tuple(xyz)
    zero = [(name, 0, site()) for name in ("C1", "C5", "C6")]
    late = rng.random() < .25
    items, left = (zero[:1], zero[1:]) if late else (zero, [])
    for q in order:
        items += [(name, q, site()) for name in shared if q in members[name]] + [(name, q, site()) for name in own[q]]
        if left and rng.random() < .6:
            items.append(left.pop(0))
    items += left
    pool = ["C1", "C5", "C6"] + shared + [name for q in numbers for name in own[q]]
    for _ in range(100):
        words = rng.sample(pool, min(rng.randint(4, 8), len(pool)))
        if any(len(members.get(word, ())) > 1 for word in words):
            break
    flat = []
    for word in words:
        positive = [q for q in members.get(word, ()) if q > 0]
        if len(members.get(word, ())) > 1 and positive and rng.random() < .25:
            flat += ["%s^%s" % (word, LETTERS[q - 1]) for q in (rng.sample(positive, 2) if len(positive) > 1 and rng.random() < .4
                                                               else [rng.choice(positive)])]
        else:
            flat.append(word)
    outside = [q for q in (8, 9, -8, 11) if q not in numbers]
    pool = numbers + (rng.sample(outside, 1) if rng.random() < .15 else [])
    binds = ["BIND %d %d" % tuple(rng.sample(pool, 2)) for _ in range(rng.randint(2, 5))]
    return items, [*binds, "FLAT .01 " + " ".join(flat)]


def shelxl_faces(lst):
    """The atoms of each FLAT (`Sigma and atoms for FLAT` of name.lst), a list of the names with their PART."""
    section = re.search(r"Sigma and atoms for FLAT\n(.*?)\n\n\n", lst, re.S)
    faces = []
    for line in section[1].splitlines() if section else []:
        start = re.match(r"\s+(\d\.\d{4})\s+(.*)", line)
        if start:
            faces.append(start[2].split())
        elif faces:
            faces[-1] += line.split()
    return faces


def product_faces(ins):
    """The same of takanawa."""
    from takanawa import listing
    model = build.build(ins)
    return [[listing.restraint_atom(ref, model.ins) for ref in flat.atoms]
            for flat in restraints.compile_flat(model.ins, model.xray_structure)]


def compare_faces(seed, folder):
    """(the FLAT line, the lists of shelxl, those of takanawa or None where it refuses the input) of the input of this number."""
    from takanawa.shelx import insfile
    items, extra = flat_case(seed)
    ins = ins_text(items, extra=extra)
    folder = Path(folder) / ("flat%d" % seed)
    folder.mkdir(parents=True, exist_ok=True)
    (folder / "x.ins").write_text(ins)
    (folder / "x.hkl").write_text(noise_hkl())
    shelxl.run(folder, "x", flags=("-t1",), mem="2g")
    lst = (folder / "x.lst").read_text(encoding="latin-1")
    if "restraints" not in lst:
        raise RuntimeError("shelxl stopped: %s" % folder)
    try:
        ours = product_faces(ins)
    except insfile.ShelxError as error:
        if STOPPED not in str(error):
            raise
        ours = None
    return extra[-1], shelxl_faces(lst), ours


def product_groups(ins):
    """[(sigma, the pairs of names)] of takanawa, groups of one distance left out."""
    model = build.build(ins)

    def name(ref):
        atom = model.ins.atoms[ref.index]
        return (atom.name.upper() + ("_%d" % atom.residue_number if atom.residue_number else "")
                + ("^" + LETTERS[abs(atom.part) - 1] if atom.part else ""))

    groups = [("%.4f" % g.sigma, tuple(sorted(tuple(sorted((name(a), name(b)))) for a, b in g.pairs)))
              for g in restraints.compile_sadi(model.ins, model.xray_structure)]
    return sorted(g for g in groups if len(g[1]) > 1)


def shelxl_groups(lst):
    section = re.search(r"Sigma and equivalent \(non\)bonds for SAME, SADI and NCSY(.*?)\n\n\n", lst, re.S)
    out = []
    for line in section[1].splitlines() if section else []:
        start = re.match(r"\s+(\d\.\d{4})\s+(.*)", line)
        if start:
            out.append((start[1], []))
            line = start[2]
        for pair in re.findall(r"(\w+(?:\^[a-z])?) - (\w+(?:\^[a-z])?)", line):
            out[-1][1].append(tuple(sorted(re.sub(r"^\w+", lambda m: m[0].upper(), x) for x in pair)))
    return sorted((sigma, tuple(sorted(pairs))) for sigma, pairs in out)


def input_text(items, **keywords):
    """The .ins of the items of `case`: a BIND goes before the atoms."""
    bind = [i for i in items if isinstance(i, str) and i.startswith("BIND")]
    return ins_text([i for i in items if not (isinstance(i, str) and i.startswith("BIND"))], extra=bind, **keywords)


def compare_groups(kind, seed, folder):
    """(the SAME line, shelxl's groups, takanawa's groups or None where it refuses the input) of an input."""
    items = case(kind, seed)
    ins = input_text(items, latt=-1 if kind == "binds" else 1)
    folder = Path(folder) / ("%s%d" % (kind, seed))
    folder.mkdir(parents=True, exist_ok=True)
    (folder / "x.ins").write_text(ins)
    (folder / "x.hkl").write_text(noise_hkl())
    shelxl.run(folder, "x", flags=("-t1",), mem="2g")
    lst = (folder / "x.lst").read_text(encoding="latin-1")
    if "restraints" not in lst:
        raise RuntimeError("shelxl stopped: %s" % folder)
    from takanawa.shelx import insfile
    try:
        ours = product_groups(ins)
    except insfile.ShelxError as error:      # an input that takanawa stops by name (BIND over a chain of 4 PARTs or more); no other error
        if STOPPED not in str(error):
            raise
        ours = None
    return next(i for i in items if isinstance(i, str) and i.startswith("SAME")), shelxl_groups(lst), ours


def main(argv):
    if len(argv) != 3:
        raise SystemExit(__doc__)
    kind, first, last = argv[0], int(argv[1]), int(argv[2])
    same = refused = 0
    count = {}
    with ThreadPoolExecutor(int(os.environ.get("PROBE_THREADS", 2))) as pool:
        for seed, (line, theirs, ours) in zip(range(first, last), pool.map(
                lambda s: compare_faces(s, ROOT / "out" / "same-parts") if kind == "flat"
                else compare_groups(kind, s, ROOT / "out" / "same-parts"), range(first, last))):
            refused += ours is None
            same += ours is not None and theirs == ours
            if kind == "binds":
                found = effect(case(kind, seed))
                for key, hit in (("compared", ours is not None), ("rule", ours is not None and found["rule"]),
                                 ("chain3", ours is not None and found["chain3"] and found["rule"]),
                                 ("merged", ours is not None and found["groups"] == 1),
                                 ("stopped", ours is None), ("differ", ours is not None and theirs != ours)):
                    count[key] = count.get(key, 0) + hit
                if ours is not None and found["rule"]:
                    key = "%d PARTs, %d linked" % (found["parts"], found["linked"])
                    count[key] = count.get(key, 0) + 1
            if ours is None:
                print(kind, seed, line, "| stopped")
            elif theirs != ours:
                print(kind, seed, line, "| only shelxl", [g for g in theirs if g not in ours], "| only takanawa", [g for g in ours if g not in theirs])
    print("%s: %d of %d the same, %d stopped" % (kind, same, last - first - refused, refused))
    if count:
        print("binds: compared %(compared)d, split by the rule (2 columns or more) %(rule)d, of them chains of 3 PARTs %(chain3)d; merged by BIND %(merged)d; "
              "differ %(differ)d, stopped %(stopped)d" % {k: count.get(k, 0) for k in ("compared", "rule", "chain3", "merged", "differ", "stopped")})
        print("  by PARTs and links (split by the rule):", {k: v for k, v in sorted(count.items()) if "PARTs" in k})


if __name__ == "__main__":
    main(sys.argv[1:])
