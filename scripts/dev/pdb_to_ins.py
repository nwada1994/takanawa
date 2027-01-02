"""Make a SHELXL input of a protein or peptide from a PDB entry (development tool, spec §10).

    python scripts/dev/pdb_to_ins.py model.pdb model-sf.cif out/stem [options]

writes out/stem.ins and out/stem.hkl.  Only the fields of the standard PDB format are read (CRYST1, SCALE, ATOM,
HETATM, ANISOU, LINK); the text of the file is data and nothing in it is followed.  The restraints are not a dictionary
of ideal values: the targets of DFIX, DANG, CHIV and FLAT are the means, over the residues of one name, of the values of
the deposited model, and the peptide bonds are those of Engh & Huber (1991).  This is enough to run a large input with
residues, PART and restraints and to compare it with SHELXL; it is not a good refinement.

The data are |F| and sigma(F) of the structure factor file, written as F^2 and 2 F sigma (HKLF 4), or, with
--hklf3, as |F| and sigma (HKLF 3).  --hfix adds riding H atoms by the geometry of the model.
"""

from __future__ import annotations

import argparse
import itertools
import math
import sys
from collections import OrderedDict
from pathlib import Path

import numpy as np
from cctbx import adptbx, sgtbx, uctbx
from cctbx.eltbx import sasaki

RADII = {"C": 0.77, "N": 0.75, "O": 0.73, "S": 1.02, "P": 1.06, "H": 0.32, "SE": 1.17, "ZN": 1.25, "FE": 1.25,
         "CA": 1.74, "NA": 1.54, "CL": 0.99, "MG": 1.36, "K": 2.03, "CU": 1.28, "MN": 1.29}
ELEMENT_ORDER = ["C", "H", "N", "O", "S", "P"]
PEPTIDE = {"C_-,N": 1.329, "O_-,N": 2.250, "CA_-,N": 2.425, "C_-,CA": 2.432}


def read_pdb(path):
    """(cell, space group name, SCALE matrix or None, atoms, links) of the first model."""
    cell, sg, scale, atoms, aniso, links = None, None, [], [], {}, []
    for line in Path(path).read_text(errors="replace").splitlines():
        record = line[:6].strip()
        if record == "CRYST1":
            cell = [float(line[6:15]), float(line[15:24]), float(line[24:33]),
                    float(line[33:40]), float(line[40:47]), float(line[47:54])]
            sg = line[55:66].strip()
        elif record in ("SCALE1", "SCALE2", "SCALE3"):
            scale.append([float(line[10:20]), float(line[20:30]), float(line[30:40]), float(line[45:55])])
        elif record in ("ATOM", "HETATM"):
            element = line[76:78].strip().upper()
            name = line[12:16].strip()
            if not element:
                element = name.lstrip("0123456789")[:1].upper()
            atoms.append(dict(serial=int(line[6:11]), name=name, alt=line[16].strip(), resname=line[17:20].strip(),
                              chain=line[21], resseq=int(line[22:26]), icode=line[26].strip(),
                              xyz=np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])]),
                              occ=float(line[54:60]), b=float(line[60:66]), element=element,
                              hetatm=record == "HETATM"))
        elif record == "ANISOU":
            serial = int(line[6:11])
            v = [int(line[28 + 7 * i:35 + 7 * i]) * 1e-4 for i in range(6)]
            # PDB order U11 U22 U33 U12 U13 U23, cartesian
            aniso[serial] = (v[0], v[1], v[2], v[3], v[4], v[5])
        elif record == "LINK":
            links.append((line[12:16].strip(), line[21], int(line[22:26]), line[42:46].strip(), line[51],
                          int(line[52:56])))
        elif record == "ENDMDL":
            break
    for a in atoms:
        a["ucart"] = aniso.get(a["serial"])
    return cell, sg, scale, atoms, links


def read_sf(path):
    """[(h, k, l, F, sigma F)] of the _refln loop that has F_meas_au, and the wavelength."""
    tags, rows, wavelength, in_loop = [], [], None, False
    text = Path(path).read_text(errors="replace").splitlines()
    for i, line in enumerate(text):
        words = line.split()
        if not words:
            continue
        if words[0].startswith("_diffrn_radiation_wavelength.wavelength") and len(words) > 1:
            wavelength = float(words[1])
        if words[0] == "loop_":
            tags, in_loop = [], True
            continue
        if words[0].startswith("_"):
            if in_loop and words[0].startswith("_refln."):
                tags.append(words[0].split(".", 1)[1])
            continue
        if words[0].startswith("#"):
            in_loop = in_loop and not rows
            continue
        if in_loop and tags and len(words) >= len(tags):
            rows.append(dict(zip(tags, words)))
    out = []
    for r in rows:
        if r.get("F_meas_au") in (None, "?", "."):
            continue
        f = float(r["F_meas_au"])
        s = r.get("F_meas_sigma_au")
        s = float(s) if s not in (None, "?", ".") else max(0.05 * f, 0.1)
        out.append((int(r["index_h"]), int(r["index_k"]), int(r["index_l"]), f, s))
    return out, wavelength


def residues(atoms):
    """OrderedDict (chain, resseq, icode) -> list of atoms, hydrogen left out."""
    out = OrderedDict()
    for a in atoms:
        if a["element"] in ("H", "D"):
            continue
        out.setdefault((a["chain"], a["resseq"], a["icode"]), []).append(a)
    return out


def residue_numbers(res):
    """The RESI number of each residue: the PDB number where that gives unique positive numbers, else renumbered."""
    keys = list(res)
    plain = [k[1] for k in keys]
    if all(n > 0 for n in plain) and len(set(plain)) == len(plain) and all(not k[2] for k in keys):
        return dict(zip(keys, plain))
    out, next_number = {}, 1
    for k in keys:
        out[k] = next_number
        next_number += 1
    return out


def class_name(resname):
    name = "".join(c for c in resname.upper() if c.isalnum()) or "UNK"
    if not name[0].isalpha():
        name = "R" + name
    return name[:4]


def atom_name(name, used):
    name = name.replace("*", "'").upper()
    return name[:4]


def same_conformer(a, b):
    return not a["alt"] or not b["alt"] or a["alt"] == b["alt"]


def bonds_of(atoms, extra):
    """The pairs (i, j) of bonded atoms by the covalent radii, and the pairs of `extra` (the LINK records)."""
    out = set()
    xyz = np.array([a["xyz"] for a in atoms])
    for i, a in enumerate(atoms):
        d = np.linalg.norm(xyz - xyz[i], axis=1)
        for j in np.nonzero(d < 2.6)[0]:
            j = int(j)
            if j <= i or not same_conformer(a, atoms[j]):
                continue
            limit = RADII.get(a["element"], 1.5) + RADII.get(atoms[j]["element"], 1.5) + 0.4
            if 0.5 < d[j] < limit:
                out.add((i, j))
    out |= extra
    return out


def angle_at(a, b, c):
    u, v = a - b, c - b
    cos = float(np.dot(u, v) / (np.linalg.norm(u) * np.linalg.norm(v)))
    return math.degrees(math.acos(max(-1., min(1., cos))))


def chiral_volume(centre, neighbours):
    """(a-c).((b-c)x(d-c)) with the three neighbours in the order of their names (SHELXL's CHIV)."""
    a, b, d = (n["xyz"] - centre["xyz"] for n in neighbours)
    return float(np.dot(a, np.cross(b, d)))


def planar_deviation(points):
    centre = np.mean(points, axis=0)
    u, s, vt = np.linalg.svd(np.array(points) - centre)
    normal = vt[-1]
    return float(max(abs(np.dot(p - centre, normal)) for p in points))


def rings(members, neighbours):
    """Rings of 5 and 6 atoms of one residue, as sorted index tuples."""
    found = set()
    for start in members:
        stack = [(start, [start])]
        while stack:
            node, path = stack.pop()
            for nb in neighbours[node]:
                if nb not in members:
                    continue
                if nb == start and len(path) in (5, 6):
                    found.add(tuple(sorted(path)))
                elif nb not in path and len(path) < 6 and nb > start:
                    stack.append((nb, path + [nb]))
    return sorted(found)


def wrap(head, words, width=72):
    """Instruction lines `head words...`, as many as the words need."""
    lines, line = [], head
    for w in words:
        if len(line) + 1 + len(w) > width and line != head:
            lines.append(line)
            line = head
        line += " " + w
    if line != head:
        lines.append(line)
    return lines


class Model:
    def __init__(self, path, args):
        self.cell, self.sg_name, self.scale, atoms, links = read_pdb(path)
        self.uc = uctbx.unit_cell(self.cell)
        if args.residues:
            low, high = (int(x) for x in args.residues.split("-"))
            atoms = [a for a in atoms if low <= a["resseq"] <= high]
        if args.no_water:
            atoms = [a for a in atoms if a["resname"] != "HOH"]
        self.res = residues(atoms)
        self.numbers = residue_numbers(self.res)
        self.atoms = [a for group in self.res.values() for a in group]
        for i, a in enumerate(self.atoms):
            a["index"] = i
            key = (a["chain"], a["resseq"], a["icode"])
            a["resi"] = self.numbers[key]
            a["class"] = class_name(a["resname"])
            a["short"] = atom_name(a["name"], None)
        by_id = {(a["short"], a["chain"], a["resseq"]): a["index"] for a in self.atoms if a["alt"] in ("", "A")}
        extra = set()
        for n1, c1, r1, n2, c2, r2 in links:
            i, j = by_id.get((n1, c1, r1)), by_id.get((n2, c2, r2))
            if i is not None and j is not None and np.linalg.norm(self.atoms[i]["xyz"] - self.atoms[j]["xyz"]) < 2.6:
                extra.add((min(i, j), max(i, j)))
        self.bonds = bonds_of(self.atoms, extra)
        self.neighbours = [[] for _ in self.atoms]
        for i, j in self.bonds:
            self.neighbours[i].append(j)
            self.neighbours[j].append(i)
        for nb in self.neighbours:
            nb.sort()

    def representative(self, a):
        return a["alt"] in ("", "A")

    def frac(self, xyz):
        if self.scale:
            m = np.array([row[:3] for row in self.scale])
            t = np.array([row[3] for row in self.scale])
            return m @ xyz + t
        return np.array(self.uc.fractionalize(tuple(xyz)))

    def dist(self, i, j):
        return float(np.linalg.norm(self.atoms[i]["xyz"] - self.atoms[j]["xyz"]))


def restraints(m, args):
    """The restraint lines."""
    within = lambda i, j: m.atoms[i]["resi"] == m.atoms[j]["resi"]
    dist13 = OrderedDict()
    bond_values = OrderedDict()
    chiv_values = OrderedDict()
    flats = OrderedDict()
    inter_bonds = []
    for i, j in sorted(m.bonds):
        a, b = m.atoms[i], m.atoms[j]
        if not (m.representative(a) and m.representative(b)):
            continue
        if within(i, j):
            bond_values.setdefault((a["class"], a["short"], b["short"]), []).append(m.dist(i, j))
        else:
            inter_bonds.append((i, j))
    for c, atom in enumerate(m.atoms):
        if not m.representative(atom):
            continue
        nb = [n for n in m.neighbours[c] if m.representative(m.atoms[n])]
        for i, j in itertools.combinations(nb, 2):
            if within(i, c) and within(j, c):
                a, b = m.atoms[i], m.atoms[j]
                dist13.setdefault((atom["class"], a["short"], b["short"]), []).append(m.dist(i, j))
        if len(nb) == 3:
            order = sorted(nb, key=lambda n: (m.atoms[n]["short"], m.atoms[n]["resi"]))
            v = chiral_volume(atom, [m.atoms[n] for n in order])
            chiv_values.setdefault((atom["class"], atom["short"]), []).append(v)
    lines = []
    for (cls, n1, n2), values in bond_values.items():
        lines.append("DFIX_%s %.3f %s %s" % (cls, np.mean(values), n1, n2))
    for (cls, n1, n2), values in dist13.items():
        lines.append("DANG_%s %.3f %s %s" % (cls, np.mean(values), n1, n2))
    planar = []
    for (cls, name), values in chiv_values.items():
        v = float(np.mean(values))
        if abs(v) < 0.5:
            planar.append((cls, name))
        else:
            lines.append("CHIV_%s %.3f %s" % (cls, v, name))
    by_class = OrderedDict()
    for cls, name in planar:
        by_class.setdefault(cls, []).append(name)
    for cls, names in by_class.items():
        lines += wrap("CHIV_%s 0" % cls, names)
    # rings (FLAT): planar rings of the model with their direct substituents in the residue
    seen = set()
    for key, group in m.res.items():
        members = {a["index"] for a in group if m.representative(a)}
        for ring in rings(members, m.neighbours):
            if planar_deviation([m.atoms[i]["xyz"] for i in ring]) > 0.15:
                continue
            substituents = sorted({n for i in ring for n in m.neighbours[i] if n in members and n not in ring})
            flat = list(ring) + [n for n in substituents
                                 if planar_deviation([m.atoms[i]["xyz"] for i in list(ring) + [n]]) < 0.15]
            cls = m.atoms[ring[0]]["class"]
            names = tuple(m.atoms[i]["short"] for i in flat)
            if (cls, names) not in seen and len(names) >= 4:
                seen.add((cls, names))
                lines += wrap("FLAT_%s" % cls, names)
    lines += peptide_restraints(m, inter_bonds)
    return lines


def peptide_restraints(m, inter_bonds):
    """The peptide links as `DFIX_*` with `_-` where every pair of neighbouring residues has one, else with numbers."""
    lines = []
    keys = list(m.res)
    byname = {}
    for a in m.atoms:
        if m.representative(a):
            byname.setdefault(a["resi"], {})[a["short"]] = a["index"]
    linked = set()
    peptide = {(i, j) for i, j in inter_bonds
               if {m.atoms[i]["short"], m.atoms[j]["short"]} == {"C", "N"}
               and abs(m.atoms[i]["resi"] - m.atoms[j]["resi"]) == 1}
    numbers = [m.numbers[k] for k in keys]
    regular = True
    for r0, r1 in zip(numbers, numbers[1:]):
        if "C" in byname.get(r0, {}) and "N" in byname.get(r1, {}) and r1 == r0 + 1:
            i, j = byname[r0]["C"], byname[r1]["N"]
            if (min(i, j), max(i, j)) not in m.bonds:
                regular = False
    if regular and peptide:
        lines += ["DFIX_* %.3f C_- N" % PEPTIDE["C_-,N"]]
        lines += ["DANG_* %.3f %s N" % (PEPTIDE[k], k.split(",")[0]) for k in ("O_-,N", "CA_-,N")]
        lines += ["DANG_* %.3f C_- CA" % PEPTIDE["C_-,CA"], "FLAT_* 0.3 O_- CA_- N C_- CA"]
    else:
        for i, j in sorted(peptide):
            if m.atoms[i]["short"] == "N":
                i, j = j, i
            c, n = m.atoms[i], m.atoms[j]
            lines.append("DFIX %.3f C_%d N_%d" % (PEPTIDE["C_-,N"], c["resi"], n["resi"]))
    for i, j in inter_bonds:
        if (min(i, j), max(i, j)) in peptide:
            continue
        a, b = m.atoms[i], m.atoms[j]
        lines.append("DFIX %.3f %s_%d %s_%d" % (m.dist(i, j), a["short"], a["resi"], b["short"], b["resi"]))
    return lines


def hydrogen_count(m):
    """The H atoms that the HFIX lines of `hydrogen_codes` add."""
    return sum({13: 1, 23: 2, 33: 3, 43: 1, 93: 2}[code] * len(names) for code, names in hydrogen_codes(m).items())


def hydrogen_lines(m):
    lines = []
    for code, names in hydrogen_codes(m).items():
        lines += wrap("HFIX %d" % code, names)
    return lines


def hydrogen_codes(m):
    """HFIX code -> names of the riding H atoms by the geometry of the model (a rough choice, not a dictionary)."""
    codes = OrderedDict()
    for c, atom in enumerate(m.atoms):
        if not m.representative(atom) or atom["class"] == "HOH":
            continue
        nb = [n for n in m.neighbours[c] if m.representative(m.atoms[n])]
        el = atom["element"]
        code = None
        if el == "C":
            if len(nb) == 3:
                points = [m.atoms[i]["xyz"] for i in nb] + [atom["xyz"]]
                if planar_deviation(points) > 0.2:
                    code = 13
            elif len(nb) == 2:
                a, b = (m.atoms[i]["xyz"] for i in nb)
                code = 43 if angle_at(a, atom["xyz"], b) > 116 else 23
            elif len(nb) == 1:
                code = 93 if m.dist(c, nb[0]) < 1.40 else 33
        elif el == "N":
            if len(nb) == 2:
                code = 43
            elif len(nb) == 1:
                code = 33 if m.dist(c, nb[0]) > 1.42 else 93
        if code:
            codes.setdefault(code, []).append("%s_%d" % (atom["short"], atom["resi"]))
    return codes


def ins_text(m, data, wavelength, args, title):
    elements = sorted({a["element"] for a in m.atoms}, key=lambda e: (ELEMENT_ORDER.index(e)
                                                                      if e in ELEMENT_ORDER else 99, e))
    if args.hfix and "H" not in elements:
        elements = sorted(elements + ["H"], key=lambda e: (ELEMENT_ORDER.index(e) if e in ELEMENT_ORDER else 99, e))
    info = sgtbx.space_group_info(m.sg_name)
    group = info.group()
    z = group.order_z()
    lines = ["TITL %s" % title]
    lines.append("CELL %.5f %s" % (wavelength, " ".join("%.4f" % v for v in m.cell)))
    lines.append("ZERR %d 0.005 0.005 0.005 0 %s 0" % (z, "0.01" if abs(m.cell[4] - 90) > 1e-3 else "0"))
    centring = {"P": 1, "I": 2, "R": 3, "F": 4, "A": 5, "B": 6, "C": 7}[info.type().lookup_symbol()[0]]
    lines.append("LATT %d" % (centring if group.is_centric() else -centring))
    ltr = [list(t.num()) for t in group.ltr()]
    seen = set()
    for i, op in enumerate(group.all_ops()):
        key = (op.r().num(), )
        if key in seen:
            continue
        seen.add(key)
        if op.r().num() == (1, 0, 0, 0, 1, 0, 0, 0, 1):
            continue
        if group.is_centric() and op.r().num() == (-1, 0, 0, 0, -1, 0, 0, 0, -1):
            continue
        lines.append("SYMM %s" % op.as_xyz().upper().replace("+", "+"))
    lines.append("SFAC " + " ".join(e.capitalize() for e in elements))
    counts = []
    for e in elements:
        n = sum(a["occ"] for a in m.atoms if a["element"] == e)
        if e == "H" and args.hfix:
            n += hydrogen_count(m)
        counts.append(int(round(max(n, 1) * z)))
    for e in elements:
        if e == "H":
            lines.append("DISP H 0 0 0")
            continue
        s = sasaki.table(e.capitalize()).at_angstrom(wavelength)
        lines.append("DISP %s %.5f %.5f 0" % (e.capitalize(), s.fp(), s.fdp()))
    lines.append("UNIT " + " ".join(str(c) for c in counts))
    lines.append("%s %d" % ("CGLS" if args.cgls else "L.S.", args.cycles))
    lines.append("FMAP 2")
    lines.append("PLAN %d" % args.plan)
    lines.append("LIST %d" % args.list)
    if args.wpdb:
        lines.append("WPDB %s" % args.wpdb)
    lines += list(args.extra or [])
    lines.append("WGHT %s" % args.wght)
    lines.append("FVAR 1.0")
    if args.restraints:
        lines += restraints(m, args)
        if args.aniso:
            lines += ["SIMU 0.04 0.08 1.7", "DELU 0.01", "RIGU 0.004"]
            if any(a["class"] == "HOH" for a in m.atoms):
                lines.append("ISOR_HOH 0.1 O")
        else:
            lines += ["SIMU 0.08 0.16 1.7"]
    if args.hfix:
        lines += hydrogen_lines(m)
    sfac_number = {e: i + 1 for i, e in enumerate(elements)}
    for key, group_atoms in m.res.items():
        first = group_atoms[0]
        lines.append("RESI %d %s" % (first["resi"], first["class"]))
        blocks = OrderedDict()
        for a in group_atoms:
            blocks.setdefault(a["alt"], []).append(a)
        alts = sorted(k for k in blocks if k)
        for alt in [""] + alts:
            if alt not in blocks:
                continue
            if alt:
                lines.append("PART %d" % (alts.index(alt) + 1))
            for a in blocks[alt]:
                lines.append(atom_line(m, a, sfac_number, args))
            if alt:
                lines.append("PART 0")
    lines.append("HKLF %d" % (3 if args.hklf3 else 4))
    lines.append("END")
    return "\n".join(lines) + "\n"


def atom_line(m, a, sfac_number, args):
    f = m.frac(a["xyz"])
    sof = 11.0 if a["occ"] > 0.999 else 10.0 + round(a["occ"], 3)
    head = "%-4s %d %.6f %.6f %.6f %.5f" % (a["short"], sfac_number[a["element"]], f[0], f[1], f[2], sof)
    if args.aniso and a["ucart"] is not None and a["element"] != "H":
        ucif = adptbx.u_cart_as_u_cif(m.uc, a["ucart"][:3] + (a["ucart"][3], a["ucart"][4], a["ucart"][5]))
        # u_cif is U11 U22 U33 U12 U13 U23; SHELXL writes U11 U22 U33 U23 U13 U12
        u = (ucif[0], ucif[1], ucif[2], ucif[5], ucif[4], ucif[3])
        return head + " %.5f %.5f =\n    %.5f %.5f %.5f %.5f" % u
    return head + " %.5f" % max(a["b"] / (8 * math.pi ** 2), 0.01)


def hkl_text(data, args):
    if args.hklf3:
        values = [(h, k, l, f, s) for h, k, l, f, s in data]
    else:
        values = [(h, k, l, f * f, 2 * max(f, s) * s) for h, k, l, f, s in data]
    top = max(abs(v[3]) for v in values) or 1.0
    top_s = max(abs(v[4]) for v in values) or 1.0
    scale = min(1.0, 9999.0 / top, 9999.0 / top_s)
    out = []
    for h, k, l, f, s in values:
        if (h, k, l) == (0, 0, 0):
            continue
        out.append("%4d%4d%4d%8.2f%8.2f" % (h, k, l, f * scale, max(s * scale, 0.01)))
    out.append("%4d%4d%4d%8.2f%8.2f" % (0, 0, 0, 0, 0))
    return "\n".join(out) + "\n"


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("pdb")
    p.add_argument("sf")
    p.add_argument("stem")
    p.add_argument("--cycles", type=int, default=10)
    p.add_argument("--cgls", action="store_true", help="CGLS instead of L.S.")
    p.add_argument("--aniso", action="store_true", help="take ANISOU as anisotropic U")
    p.add_argument("--hfix", action="store_true", help="add riding H atoms")
    p.add_argument("--no-water", action="store_true")
    p.add_argument("--no-restraints", dest="restraints", action="store_false")
    p.add_argument("--hklf3", action="store_true")
    p.add_argument("--residues", help="only residues low-high (PDB numbers)")
    p.add_argument("--wght", default="0.1")
    p.add_argument("--plan", type=int, default=20)
    p.add_argument("--list", type=int, default=6)
    p.add_argument("--wpdb", help="the number of WPDB")
    p.add_argument("--extra", action="append", help="another instruction line (repeatable)")
    p.add_argument("--wavelength", type=float)
    args = p.parse_args(argv)
    m = Model(args.pdb, args)
    data, wavelength = read_sf(args.sf)
    wavelength = args.wavelength or wavelength or 0.71073
    stem = Path(args.stem)
    stem.parent.mkdir(parents=True, exist_ok=True)
    stem.with_suffix(".ins").write_text(ins_text(m, data, wavelength, args, stem.name))
    stem.with_suffix(".hkl").write_text(hkl_text(data, args))
    print("%s: %d atoms, %d residues, %d reflections" % (stem, len(m.atoms), len(m.res), len(data)))


if __name__ == "__main__":
    sys.exit(main())
