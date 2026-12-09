"""Inputs for the comparisons of hydrogen atoms with shelxl: a COD structure
(tests/data/cod, CC0) without its hydrogen atoms and AFIX instructions, and one HFIX
line for each AFIX group it had.  L.S. 0, so that shelxl only places the atoms.
"""

from pathlib import Path

from takanawa.dev import cifref
from takanawa.shelx import lexer

COD = Path(__file__).parent.parent / "data" / "cod"
KEEP_OUT = ("ACTA", "LIST", "MERG", "FMAP", "PLAN", "BOND", "CONF", "HTAB", "WPDB", "MORE", "MPLA",
            "RTAB", "MOLE", "HOPE", "TIME")


def stripped(cod, ls_cycles=0, hfix=True, directory=None):
    """(ins text, hkl text, [(mn, name of the atom the group rides on)]); the CIF is
    `directory`/<cod>.cif (default: tests/data/cod)."""
    deposit = cifref.read_deposit((directory or COD) / (cod + ".cif"))
    sfac, groups, out = None, [], []
    first_atom = None
    current = None
    last_heavy = None
    records = lexer.lex(deposit.res_text)
    for r in records:
        if r.kind == lexer.INSTRUCTION and r.keyword == "SFAC":
            sfac = [w.upper() for w in r.words]
    h_sfac = sfac.index("H") + 1 if "H" in sfac else None
    for r in records:
        if r.kind in (lexer.ATOM, lexer.Q_PEAK):
            if int(r.words[0]) == h_sfac:
                if current is not None and current[1] is None:
                    current[1] = last_heavy
                    groups.append((current[0], last_heavy))
                continue
            last_heavy = r.keyword
            if first_atom is None:
                first_atom = len(out)
        elif r.kind == lexer.INSTRUCTION and r.keyword == "AFIX":
            mn = int(float(r.words[0])) if r.words else 0
            current = [mn, None] if mn else None
            continue
        elif r.kind == lexer.INSTRUCTION and r.keyword in ("L.S.", "CGLS"):
            out.append("L.S. %d" % ls_cycles)
            continue
        elif r.kind == lexer.INSTRUCTION and r.keyword in KEEP_OUT:
            continue
        out.extend(r.lines)
    if hfix:
        out[first_atom:first_atom] = ["HFIX %d %s" % g for g in groups]
    return "\n".join(out) + "\n", deposit.hkl_text, groups


def isotropic(ins_text, u=0.031):
    """The .ins with every atom isotropic (U = u + 0.001 n for the n-th atom)."""
    out = []
    n = 0
    for r in lexer.lex(ins_text):
        if r.kind == lexer.ATOM and len(r.words) >= 9:
            n += 1
            w = r.words
            out.append("%-4s %s %s %s %s %s %.5f" % (r.keyword, w[0], w[1], w[2], w[3], w[4],
                                                     u + 0.001 * n))
        else:
            out.extend(r.lines)
    return "\n".join(out) + "\n"


def with_line(ins_text, line, before_atom=None):
    """The .ins with `line` put before the atom number `before_atom` (counting the atoms
    from 0), or, if that is None, before the first atom."""
    records = lexer.lex(ins_text)
    out = []
    n = -1
    for r in records:
        if r.kind == lexer.ATOM:
            n += 1
            if n == (before_atom or 0):
                out.append(line)
        out.extend(r.lines)
    return "\n".join(out) + "\n"


# ---------------------------------------------------------------- synthetic structures
# Groups of atoms 6 A apart in a 30 A cubic P1 cell, each with a parent that gets hydrogen
# atoms from HFIX, bonded to neighbours at distances that differ (an exact tie lets shelxl's
# single precision decide the order of two neighbours, which no program can follow).

import math
import random

CELL = 30.0


def _norm(v):
    length = math.sqrt(sum(x * x for x in v))
    return tuple(x / length for x in v)


def _add(a, b):
    return tuple(x + y for x, y in zip(a, b))


def _mul(v, s):
    return tuple(x * s for x in v)


TET = [_norm(v) for v in [(1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)]]


def planar(degrees):
    a = math.radians(degrees)
    return (math.cos(a), math.sin(a), 0.0)


def _sub(direction, element="C", distance=1.52):
    return [(element, distance, _norm(_add(direction, (0.3, 0.2, -0.5))), [])]


def cone(*polar_azimuth, distance=1.76, element="B"):
    """Neighbours of a vertex of a polyhedron: below the parent (-z), `polar` degrees from the -z
    axis at the azimuth `azimuth`, 0.01 A apart in distance."""
    out = []
    for k, (polar, azimuth) in enumerate(polar_azimuth):
        t, a = math.radians(polar), math.radians(azimuth)
        out.append((element, round(distance + 0.01 * k, 3),
                    (math.sin(t) * math.cos(a), math.sin(t) * math.sin(a), -math.cos(t)), []))
    return out


# name: (HFIX mn, parent element, [(element, distance, direction, [(...) its own neighbours])])
GROUPS = {
    "N13_CCC": (13, "N", [("C", 1.49, TET[0], []), ("C", 1.50, TET[1], []), ("C", 1.51, TET[2], [])]),
    "N13_CCCu": (13, "N", [("C", 1.49, TET[0], []), ("C", 1.50, TET[1], []), ("Cu", 2.05, TET[2], [])]),
    "N13_CCB": (13, "N", [("C", 1.49, TET[0], []), ("C", 1.50, TET[1], []), ("B", 1.60, TET[2], [])]),
    "N23_CC": (23, "N", [("C", 1.47, TET[0], []), ("C", 1.49, TET[1], [])]),
    "N23_CCu": (23, "N", [("C", 1.48, TET[0], []), ("Cu", 2.05, TET[1], [])]),
    "N23_CN": (23, "N", [("C", 1.46, TET[0], []), ("N", 1.45, TET[1], [])]),
    "N33": (33, "N", [("C", 1.48, TET[0], _sub(TET[0]))]),
    "N33_B": (33, "N", [("B", 1.58, TET[0], [("C", 1.6, _norm(_add(TET[0], (0.3, 0.2, -0.5))), [])])]),
    "N43_CC": (43, "N", [("C", 1.34, planar(30), []), ("C", 1.36, planar(150), [])]),
    "N43_CN": (43, "N", [("C", 1.35, planar(30), []), ("N", 1.37, planar(150), [])]),
    "N93": (93, "N", [("C", 1.30, (1, 0, 0), [("C", 1.45, planar(60), []), ("C", 1.47, planar(-60), [])])]),
    "B13": (13, "B", [("B", 1.80, TET[0], []), ("B", 1.81, TET[1], []), ("B", 1.82, TET[2], [])]),
    "C13": (13, "C", [("C", 1.53, TET[0], []), ("C", 1.54, TET[1], []), ("C", 1.55, TET[2], [])]),
    "C23": (23, "C", [("C", 1.52, TET[0], []), ("C", 1.54, TET[1], [])]),
    "C33": (33, "C", [("C", 1.53, TET[0], _sub(TET[0]))]),
    "C37": (37, "C", [("C", 1.53, TET[0], _sub(TET[0]))]),      # H2 and H3 change places
    "C43": (43, "C", [("C", 1.38, planar(30), []), ("C", 1.40, planar(150), [])]),
    "C43_NN": (43, "C", [("N", 1.34, planar(30), []), ("N", 1.36, planar(150), [])]),
    "C93": (93, "C", [("C", 1.33, (1, 0, 0), [("C", 1.50, planar(60), []), ("C", 1.52, planar(-60), [])])]),
    "C163": (163, "C", [("C", 1.20, (1, 0, 0), [("C", 1.46, (1, 0, 0), [])])]),
    # the BH of a polyhedron (AFIX 153): four or five neighbours, none of them opposite to another
    "B153_4": (153, "B", cone((50, 10), (62, 100), (55, 190), (70, 250))),
    "B153_5": (153, "B", cone((50, 10), (62, 80), (55, 150), (70, 230), (58, 300))),
    # the groups whose torsion angle shelxl finds from the difference density
    "O83": (83, "O", [("C", 1.43, TET[0], _sub(TET[0]))]),
    "S83": (83, "S", [("C", 1.82, TET[0], _sub(TET[0]))]),
    "C137": (137, "C", [("C", 1.52, TET[0], _sub(TET[0]))]),
    "N137": (137, "N", [("C", 1.47, TET[0], _sub(TET[0]))]),
    "O147": (147, "O", [("C", 1.43, TET[0], _sub(TET[0]))]),
}
TORSION_GROUPS = ("O83", "S83", "C137", "N137", "O147")


def with_extra_neighbour(name, delta, element="Fe", direction=None):
    """A key of GROUPS: the group `name` with one more neighbour of its parent, `delta` A further
    than the last bond that the group needs, in the direction `direction` (the
    free tetrahedral direction, or perpendicular to the plane)."""
    mn, parent, neighbours = GROUPS[name]
    needed = {1: 3, 2: 2, 3: 1, 4: 2, 8: 1, 9: 1, 13: 1, 14: 1, 16: 1}[mn // 10]
    last = sorted(n[1] for n in neighbours)[needed - 1]
    if direction is None:
        used = len(neighbours)
        direction = TET[used] if used < 4 else (0.0, 0.0, 1.0)
        if mn // 10 in (4, 9, 16):
            direction = (0.0, 0.0, 1.0) if mn // 10 != 9 else (0.0, 1.0, 0.0)
        if mn // 10 == 16:
            direction = (0.0, 1.0, 0.0)
    key = "%s+%s%+.2f" % (name, element, delta)
    GROUPS[key] = (mn, parent, list(neighbours) + [(element, round(last + delta, 3), _norm(direction), [])])
    return key


def _random_hkl(n=3000, seed=7):
    rnd = random.Random(seed)
    seen, lines = set(), []
    while len(lines) < n:
        hkl = tuple(rnd.randint(-9, 9) for _ in range(3))
        if hkl == (0, 0, 0) or hkl in seen:
            continue
        seen.add(hkl)
        lines.append("%4d%4d%4d%8.2f%8.2f%4d" % (*hkl, rnd.uniform(5, 500), 6.0, 1))
    lines.append("   0   0   0    0.00    0.00   0")
    return "\n".join(lines) + "\n"


SYNTHETIC_HKL = _random_hkl()


def synthetic(names, temp=None, parent_names=None, u=0.03, fvar="0.9"):
    """(ins text, HKL) for the groups `names` (keys of GROUPS), L.S. 0.  The parents are
    named C1, C2, N3... by the element and the order of the groups, or by `parent_names`;
    their neighbours are Z001, Z002..."""
    atoms, hfix, count = [], [], [0]

    def neighbour(element, place):
        count[0] += 1
        atoms.append(("Z%03d" % count[0], element, place))

    for slot, g in enumerate(names):
        mn, element, neighbours = GROUPS[g]
        origin = (3.0 + 6.0 * (slot % 4), 3.0 + 6.0 * ((slot // 4) % 4), 3.0 + 6.0 * (slot // 16))
        parent = parent_names[slot] if parent_names else "%s%d" % (element, slot + 1)
        atoms.append((parent, element, origin))
        for el, distance, direction, subs in neighbours:
            place = _add(origin, _mul(direction, distance))
            neighbour(el, place)
            for sel, sdistance, sdirection, _ in subs:
                neighbour(sel, _add(place, _mul(sdirection, sdistance)))
        hfix.append("HFIX %d %s" % (mn, parent))
    elements = []
    for _, el, _ in atoms:
        if el not in elements:
            elements.append(el)
    if "H" not in elements:
        elements.append("H")
    unit = " ".join("40" if e == "H" else str(10 * sum(1 for a in atoms if a[1] == e))
                    for e in elements)
    lines = ["TITL synthetic", "CELL 0.71073 %.3f %.3f %.3f 90 90 90" % (CELL, CELL, CELL),
             "ZERR 1 0.001 0.001 0.001 0 0 0", "LATT -1", "SFAC " + " ".join(elements),
             "UNIT " + unit, "L.S. 0"]
    if temp is not None:
        lines.append("TEMP %g" % temp)
    lines += ["WGHT 0.1", "FVAR " + fvar] + hfix
    for name, el, p in atoms:
        lines.append("%-4s %d %.6f %.6f %.6f 11 %.4f" % (
            name, elements.index(el) + 1, p[0] / CELL, p[1] / CELL, p[2] / CELL, u))
    lines += ["HKLF 4", "END", ""]
    return "\n".join(lines), SYNTHETIC_HKL


def cell_of(ins_text):
    """The six cell constants of an .ins."""
    for r in lexer.lex(ins_text):
        if r.kind == lexer.INSTRUCTION and r.keyword == "CELL":
            return tuple(float(w) for w in r.words[1:7])
    raise ValueError("no CELL")
