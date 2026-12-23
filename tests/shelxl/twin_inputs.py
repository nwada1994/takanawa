"""Made-up HKLF 4 twins in many space groups for runs against shelxl (docs/findings/twin.md, 0.4.0 part).

The cell is made so that the lattice keeps its metric under the twin law (the law and the point group of the space group
generate a finite group of integer matrices, and the metric is averaged over it), the atoms are those of
`groups_synth.make`, and the data are k * sum_j x_j |F(L_j h)|^2 with Gaussian noise, where L_j are the laws of the
components.  The laws are written here again, from the manual's wording (the matrix is read in rows; component k has the
index M^(k-1) h; a negative n has the first |n|/2 and then the same with the sign changed), so that the inputs do not
depend on takanawa's own reading of TWIN.  Everything comes from the seed.
"""

from __future__ import annotations

import itertools
import random

import numpy as np
from cctbx import sgtbx, uctbx
from cctbx.array_family import flex

import fourier_synth
import groups_synth
from takanawa import fourier_data
from takanawa import twin as twin_module
from takanawa.shelx import build

# f' and f'' written in the .ins, so that both programs use the same values (the numbers are made up)
DISP = {"C": (0.0033, 0.0016, 0.5), "N": (0.0061, 0.0033, 0.8), "O": (0.0106, 0.0060, 1.1), "S": (0.3331, 0.5567, 9.0)}
LATT_CODE = fourier_synth.LATT


def component_laws(matrix, n):
    """The integer matrices L_j with which the index of component j is L_j h (the first is the identity)."""
    matrix = np.asarray(matrix).reshape(3, 3)
    if np.array_equal(matrix, np.rint(matrix)):
        matrix = matrix.astype(np.int64)
    ordinary = n if n > 0 else abs(n) // 2
    powers = [np.eye(3, dtype=np.int64)]
    for _ in range(1, ordinary):
        powers.append(powers[-1] @ matrix)
    return powers if n > 0 else powers + [-p for p in powers]


def reciprocal_operations(group):
    """The matrices P (h -> P h) of the point-group operations of a space group."""
    return [np.array(op.r().num(), dtype=np.int64).reshape(3, 3).T for op in group.smx()]


def generated_group(matrices, limit=400):
    """The closure under products of integer matrices, or None where it is beyond `limit` elements (an infinite group)."""
    found = {tuple(m.flat): m for m in matrices}
    todo = list(found.values())
    while todo:
        new = []
        for a in todo:
            for b in list(found.values()):
                for c in (a @ b, b @ a):
                    key = tuple(c.flat)
                    if key not in found:
                        if len(found) >= limit or np.abs(c).max() > 6:
                            return None
                        found[key] = c
                        new.append(c)
        todo = new
    return list(found.values())


def cell_for(cell, group, matrix, n):
    """`cell` with its metric averaged over the point group of `group` and the law, so that the law keeps the lattice.  None
    where the law and the group generate an infinite group (no such cell)."""
    laws = component_laws(matrix, n)
    elements = generated_group(reciprocal_operations(group) + laws + [-np.eye(3, dtype=np.int64)])
    if elements is None:
        return None
    unit_cell = uctbx.unit_cell(cell)
    m = unit_cell.reciprocal_metrical_matrix()      # g00 g11 g22 g01 g02 g12
    g_star = np.array([[m[0], m[3], m[4]], [m[3], m[1], m[5]], [m[4], m[5], m[2]]])
    average = sum(p.T @ g_star @ p for p in elements) / len(elements)
    direct = np.linalg.inv(average)
    a, b, c = (float(np.sqrt(direct[i, i])) for i in range(3))
    angles = [float(np.degrees(np.arccos(direct[j, k] / np.sqrt(direct[j, j] * direct[k, k]))))
              for j, k in ((1, 2), (0, 2), (0, 1))]
    return tuple(round(x, 3) for x in (a, b, c, *angles))


def anisotropic(text, seed, atoms_from=1):
    """`text` with the U of the atoms (all of them but the first `atoms_from` - 1) made anisotropic: three diagonal values of 0.02 to
    0.06 and three off-diagonal ones of up to 0.008 (positive definite), from the seed."""
    rng = random.Random(seed * 7 + 1)
    out = []
    for line in text.split("\n"):
        words = line.split()
        if (len(words) == 7 and words[0][0].isalpha() and words[1].isdigit() and words[0] not in ("TITL", "CELL", "ZERR", "LATT", "SYMM")
                and "." in words[2] and words[6] == "0.03"):
            u = [rng.uniform(0.02, 0.06) for _ in range(3)] + [rng.uniform(-0.008, 0.008) for _ in range(3)]
            # (U11 U22 U33 U23 U13 U12)
            line = "%s %s %s %s %s %s %.5f %.5f =\n  %.5f %.5f %.5f %.5f" % (
                words[0], words[1], words[2], words[3], words[4], words[5], u[0], u[1], u[2], u[3], u[4], u[5])
        out.append(line)
    return "\n".join(out)


def ins_for(cell, group, atoms, matrix, n, start, cycles, extra=()):
    """The .ins of a twin: TWIN, BASF (None: fixed) and the lines of `extra` (put before TWIN)."""
    text = fourier_synth.ins_text(cell, group, atoms, False, ls=cycles)
    text = text.replace("FMAP 2\nPLAN 20\n", "")
    for element, (f1, f2, mu) in DISP.items():
        text = text.replace("DISP $%s 0 0 0" % element, "DISP $%s %.4f %.4f %.1f" % (element, f1, f2, mu))
    twin = "TWIN " + " ".join("%g" % v for v in matrix) + (" %d" % n if n != 2 else "")
    lines = list(extra) + [twin]
    if start:
        lines.append("BASF " + " ".join("%.4f" % v for v in start))
    return text.replace("FVAR 1.0", "\n".join(lines) + "\nFVAR 1.0")


def classes_with_absent(xs, d_min, anomalous=True):
    """The unique reflections of the structure's lattice and point group down to `d_min`, the systematic absences of the space group among
    them (cctbx's `build_miller_set` leaves them out): an index at which some component of a twin is present can be the first
    component's absence."""
    from cctbx import crystal, miller
    cs = xs.crystal_symmetry()
    full = miller.build_set(crystal.symmetry(unit_cell=cs.unit_cell(), space_group_symbol="P1"), anomalous_flag=True, d_min=d_min)
    classes = miller.set(cs, full.indices(), anomalous_flag=anomalous and not cs.space_group().is_centric()).map_to_asu()
    return sorted({tuple(int(v) for v in row) for row in classes.indices()}, key=lambda row: (row[2], row[1], row[0]))


def hkl_for(ins, matrix, n, fractions, seed, d_min=1.0, scale=3000.0, noise=True, anomalous=True, absent=False, absolute=None, consistent=False):
    """The HKLF 4 text: `fractions` are the fractions of all the components (the first included; they sum to 1).  `absent`: the indices that
    the space group extinguishes are in the data too, where some component is present (a measurement of a twin whose first component
    is absent: the data of a real twin in a centred lattice have them; the others are left out, as a data reduction does).
    `consistent`: the data are what the programs take them for: every class is written under its representative (the largest (l, k, h):
    the index that shelxl and takanawa make the matrices' indices of) and the lines of the components have the form factors of that
    measurement (`fourier_data.component_factors`, the least squares' rule).  Otherwise the class is written under the index of cctbx's
    asymmetric unit and the lines have the form factors of their own indices; with a matrix that does not keep the point group (or the
    metric of the lattice) these data are not the intensities that the model gives at the programs' lines, and shelxl's own estimate of
    the scale (it does not take the first FVAR for the search of the torsion angle of a group with no coordinates) is then not the FVAR
    that the data were made at (0.87 times it for COD 2243994 with the law `1 0 1 0 -1 0 0 0 -1` and BASF 0.45)."""
    laws = component_laws(matrix, n)
    assert len(laws) == len(fractions)
    xs = build.build(ins).xray_structure
    if absent:
        indices = classes_with_absent(xs, d_min, anomalous)
    else:
        indices = list(xs.build_miller_set(anomalous_flag=anomalous and not xs.space_group().is_centric(), d_min=d_min).indices())
    h = np.array(indices, dtype=np.int64).reshape(-1, 3)
    mixed = np.zeros(len(h))
    some_present = np.zeros(len(h), dtype=bool)
    group = xs.space_group()
    if consistent:
        # (a measurement whose own index the space group extinguishes is written under its class's representative too, and its first
        # component is F = 0 below)
        from takanawa.reflections import representatives
        h = representatives(h, group, not (anomalous and not group.is_centric()))
    for fraction, law in zip(fractions, laws):
        # (the index of a component is the nearest integer to the product, and an index that the symmetry extinguishes, tested
        # before it is rounded, has F = 0: shelxl's rules for a matrix with numbers that are not integers; the direct sum
        # has the centring factor of an index that the lattice extinguishes, not 0)
        rounded, exact = twin_module.component_indices(h, law)
        indices = [tuple(int(v) for v in row) for row in rounded]
        present = ~twin_module.absent_real(group, exact)
        if consistent:
            factors = fourier_data.component_factors(indices, [tuple(int(v) for v in row) for row in h], xs.crystal_symmetry(), xs, abin=False,
                                                     absent=~present)
        else:
            factors, _ = fourier_data.structure_factors(indices, xs.crystal_symmetry(), xs)
        some_present |= present
        mixed += fraction * np.abs(np.asarray(factors)) ** 2 * present
    mixed *= scale / mixed.max() if absolute is None else absolute
    h, mixed = h[some_present], mixed[some_present]
    rng = random.Random(seed)
    lines = []
    for row, value in zip(h, mixed):
        sigma = .03 * abs(value) + 2
        lines.append("%4d%4d%4d%8.2f%8.2f" % (*row, value + (rng.gauss(0, sigma) if noise else 0.0), sigma))
    lines.append("   0   0   0    0.00    0.00")
    return "\n".join(lines) + "\n"


def make(symbol, seed, matrix, n=2, fractions=None, start=None, cycles=40, d_min=1.0, extra=(), cell=None, fixed=False,
         noise=True, aniso=False, modify=None, omit_atom=None, absent=False):
    """(ins, hkl, info) of a twin of the structure of `seed` in `symbol`.  `fractions`: the fractions of the components
    (default: the first 0.5, the others share the rest unequally); `start`: the starting BASF (default: the true values
    changed a little; None with `fixed` for no BASF).  `info` has the cell and the fractions."""
    cell0, group, atoms = groups_synth.make(symbol, seed, special=False)
    atoms[0] = ("S", atoms[0][1], atoms[0][2])
    cell = cell if cell is not None else cell_for(cell0, group, matrix, n)
    if cell is None:
        raise ValueError("the law and the group generate no finite group")
    count = abs(n)
    if fractions is None:
        rest = [1.0 + 0.7 * k for k in range(count - 1)]
        fractions = [0.5] + [0.5 * r / sum(rest) for r in rest]
    if start is None and not fixed:
        start = [round(f * 0.7 + 0.04, 4) for f in fractions[1:]]
    ins = ins_for(cell, group, atoms, matrix, n, None if fixed else start, cycles, extra)
    if aniso:
        ins = anisotropic(ins, seed)
    if modify is not None:
        ins = modify(ins)       # (what the model has and the data are made from: the occupancies, for instance)
    hkl = hkl_for(ins, matrix, n, fractions, seed, d_min=d_min, noise=noise, absent=absent)
    if omit_atom is not None:
        # the model lacks an atom that the data have (the difference map has a strong peak where it was)
        lines = ins.split("\n")
        names = [l.split()[0] for l in lines if len(l.split()) >= 7 and l.split()[0][0].isalpha() and l.split()[1].isdigit() and "." in l.split()[2]]
        target = names[omit_atom]
        ins = "\n".join(l for l in lines if not (l.split() and l.split()[0] == target))
    return ins, hkl, {"cell": cell, "fractions": list(fractions), "symbol": symbol}


def component_overlap(ins, hkl, matrix, n):
    """The share of the reflections whose component indices are not equivalent to the reflection's own in the Laue group
    (the reflections on which the law changes anything) and the share where some component index is a systematic absence."""
    model = build.build(ins)
    xs = model.xray_structure
    group = xs.space_group()
    laue = [np.array(op.r().num(), dtype=np.int64).reshape(3, 3).T for op in group.smx()]
    laue += [-m for m in laue]
    laws = component_laws(matrix, n)
    rows = [tuple(int(line[i:i + 4]) for i in (0, 4, 8)) for line in hkl.splitlines()[:-1]]
    different = 0
    absent = 0
    for row in rows:
        h = np.array(row)
        own = {tuple(p @ h) for p in laue}
        if any(tuple(law @ h) not in own for law in laws[1:]):
            different += 1
        if any(group.is_sys_absent(tuple(int(v) for v in law @ h)) for law in laws[1:]):
            absent += 1
    return different / len(rows), absent / len(rows), len(rows)


# ---- instructions added to an input -------------------------------------------------------------------------------------------

def atom_names(ins):
    """The names of the atoms of an input of `make`, in their order."""
    skip = ("TITL", "CELL", "ZERR", "LATT", "SYMM", "SFAC", "DISP", "UNIT", "FVAR", "TWIN", "BASF")
    return [w[0] for w in (line.split() for line in ins.split("\n"))
            if len(w) >= 7 and w[0][0].isalpha() and w[0] not in skip and w[1].isdigit() and "." in w[2]]


def distance(ins, a, b):
    """The distance between two atoms of the input (no symmetry), from its cell and coordinates."""
    cell = [float(x) for x in [l for l in ins.split("\n") if l.startswith("CELL")][0].split()[2:8]]
    sites = {w[0]: [float(x) for x in w[2:5]] for w in (l.split() for l in ins.split("\n"))
             if len(w) >= 7 and w[0] in (a, b) and w[1].isdigit()}
    return uctbx.unit_cell(cell).distance(sites[a], sites[b])


def with_lines(ins, lines):
    """`ins` with the instruction lines put before FVAR."""
    return ins.replace("FVAR 1.0", "\n".join(lines) + "\nFVAR 1.0", 1)


INSTRUCTIONS = ("plain", "dfix", "dang", "sadi", "flat", "delu", "simu", "rigu", "isor", "eadp", "sump", "damp", "occ", "part", "exti", "twst",
                "exyz", "chiv")


def with_instruction(ins, name, n, seed=1):
    """`ins` with the instruction `name` of INSTRUCTIONS added (the restraints with targets that the structure has, the
    anisotropic ones with anisotropic atoms, `occ` and `part` with a free variable of the occupancies: the data are to be made
    from the result, `make(modify=...)`)."""
    import re
    a1, a2, a3, a4, a5, a6, a7 = atom_names(ins)[:7]
    count = abs(n)
    if name == "plain":
        return ins
    if name == "dfix":
        return with_lines(ins, ["DFIX %.3f 0.02 %s %s" % (distance(ins, a1, a2), a1, a2),
                                "DFIX %.3f 0.02 %s %s" % (distance(ins, a3, a4), a3, a4)])
    if name == "dang":
        return with_lines(ins, ["DANG %.3f 0.04 %s %s" % (distance(ins, a1, a3), a1, a3)])
    if name == "flat":
        return with_lines(ins, ["FLAT 0.1 %s %s %s %s" % (a1, a2, a3, a4)])
    if name == "sadi":
        # (two distances that are as unlike as the atoms are random, so only a weak restraint: the su of the pair is what it says)
        return with_lines(ins, ["SADI 0.5 %s %s %s %s" % (a1, a2, a3, a4)])
    if name in ("delu", "simu", "rigu", "isor", "eadp"):
        ins = anisotropic(ins, seed)
        line = {"delu": "DELU %s %s %s" % (a1, a2, a3), "simu": "SIMU 0.04 %s %s %s %s" % (a1, a2, a3, a4),
                "rigu": "RIGU %s %s %s" % (a1, a2, a3), "isor": "ISOR 0.1 %s %s %s" % (a1, a2, a3),
                "eadp": "EADP %s %s" % (a3, a5)}[name]
        return with_lines(ins, [line])
    if name == "sump":
        total = sum(float(x) for x in re.search(r"BASF (.*)", ins).group(1).split()) + 0.01
        return with_lines(ins, ["SUMP %.3f 0.1 %s" % (total, " ".join("1 %d" % k for k in range(2, count + 1)))])
    if name == "damp":
        return with_lines(ins, ["DAMP 5 10"])
    if name == "exti":
        return with_lines(ins, ["EXTI 0.003"])
    if name == "twst":
        return with_lines(ins, ["TWST 1"])
    if name == "exyz":
        # a mixed site: the atom a5 (sof 0.6, FVAR 2) and a new atom N99 (the rest) on its site, the coordinates and U shared
        ins = ins.replace("FVAR 1.0", "FVAR 1.0 0.6", 1)
        match = re.search(r"^(%s) (\d+) (\S+) (\S+) (\S+) 11\.00000 (\S+)$" % a5, ins, flags=re.M)
        # (an element other than the atom's, so that the fraction of the site is determined)
        count = len(re.search(r"^SFAC (.*)$", ins, flags=re.M).group(1).split())
        other = next(str(k) for k in range(1, count + 1) if str(k) != match.group(2))
        ins = ins.replace(match.group(0), "%s %s %s %s %s 21.00000 %s\nN99 %s %s %s %s -21.00000 %s" % (
            a5, match.group(2), match.group(3), match.group(4), match.group(5), match.group(6),
            other, match.group(3), match.group(4), match.group(5), match.group(6)), 1)
        return with_lines(ins, ["EXYZ %s N99" % a5, "EADP %s N99" % a5])
    if name == "chiv":
        # a chiral centre: a new carbon atom with three neighbours 1.52 A from it in a tetrahedral arrangement, CHIV on it; the centre is put
        # at the place with the most room (no other atom within 2.35 A of it at least), so that it has the three bonds only
        cell = [float(x) for x in [l for l in ins.split("\n") if l.startswith("CELL")][0].split()[2:8]]
        unit_cell = uctbx.unit_cell(cell)
        structure = build.build(ins).xray_structure
        others = list(structure.expand_to_p1().sites_frac())
        settings = structure.special_position_settings()
        rng = random.Random(seed + 5)
        # (the place with the most room among a few thousand: the cells are small)
        candidates = [[rng.random() for _ in range(3)] for _ in range(4000)]
        # (and from its own images)
        clearance = [min([unit_cell.mod_short_distance(frac, other) for other in others]
                         + [unit_cell.mod_short_distance(frac, image) for image in list(settings.sym_equiv_sites(frac).coordinates())[1:]])
                     for frac in candidates]
        frac = candidates[max(range(len(candidates)), key=clearance.__getitem__)]
        if max(clearance) < 2.35:
            raise ValueError("no place for a chiral centre")
        sfac = re.search(r"^%s (\d+) " % a2, ins, flags=re.M).group(1)
        site = unit_cell.orthogonalize(frac)
        new = ["C90 %s %.5f %.5f %.5f 11.00000 0.03" % (sfac, *frac)]
        for k, offset in enumerate([(0.88, 0.88, 0.88), (0.88, -0.88, -0.88), (-0.88, 0.88, -0.88)], 1):
            neighbour = unit_cell.fractionalize([c + o for c, o in zip(site, offset)])
            new.append("C9%d %s %.5f %.5f %.5f 11.00000 0.03" % (k, sfac, *neighbour))
        ins = ins.replace("HKLF 4", "\n".join(new) + "\nHKLF 4", 1)
        return with_lines(ins, ["CHIV 1.0 0.1 C90"])
    if name in ("occ", "part"):
        ins = ins.replace("FVAR 1.0", "FVAR 1.0 0.6", 1)
        sof = lambda text, atom, value: re.sub(r"^(%s \d+ \S+ \S+ \S+ )11\.00000" % atom, r"\g<1>%s" % value, text, flags=re.M)
        ins = sof(sof(ins, a5, "21.00000"), a6, "-21.00000")
        if name == "part":
            ins = re.sub(r"^(%s \d+ )" % a5, r"PART 1\n\g<1>", ins, flags=re.M)
            ins = re.sub(r"^(%s \d+ )" % a6, r"PART 2\n\g<1>", ins, flags=re.M)
            ins = re.sub(r"^(%s \d+ )" % a7, r"PART 0\n\g<1>", ins, flags=re.M)
        return ins
    raise ValueError(name)


# ---- ABIN with a twin (docs/findings/twin.md, "ABIN and general twins") -------------------------------------------------------------

K = 0.99                # the scale of the data and the osf of the model (tests/shelxl/test_abin.py)


def abin_case(symbol, seed, matrix, n, fractions, keep=(0, 1, 2, 3, 4), anomalous=False, cycles=0, d_min=1.0, extra=(), noise=True,
              classes="components", lists=("LIST 4",), layout="3I4-2F10.4", both_sides=False, start=None, fixed=False, absent=False):
    """(ins, hkl text, fab text, info) of a twin whose model has the atoms `keep` and whose other atoms are in name.fab.

    The data are K^2 sum_j x_j |F_keep(L_j h) + F_omit(L_j h)|^2 over the components j (the lines of the complete structure; an index
    that the symmetry extinguishes has no intensity), with noise; name.fab has A + iB of the omitted atoms at one index of each class
    (the cctbx asymmetric unit's): `classes` "components" for the classes of every component of every reflection, "data" for the
    classes of the reflections themselves.  `anomalous`: S has f'' (hklf5_synth); `both_sides`: the atoms of both the model and
    the .fab are S, so that the conjugate of A + iB matters where B is not 0 (tests/shelxl/test_abin.py, BOTH_SIDES).  `absent`: the
    data have the measurements whose own index the space group extinguishes where another component is present (`hkl_for`)."""
    import random
    import hklf5_synth as hs
    from cctbx import miller
    cell0, group, atoms = groups_synth.make(symbol, seed, special=False)
    cell = cell_for(cell0, group, matrix, n)
    if cell is None:
        raise ValueError("the law and the group generate no finite group")
    # (the omitted atoms have no f'' unless `both_sides`: a density that SQUEEZE makes has none, and the Friedel law of the part's A + iB,
    # which is what shelxl takes for the lines of a component, is then true of the data)
    synth = hs.structure(symbol, seed=seed, d_min=d_min, cell=cell, anomalous=3.0 if both_sides else anomalous,
                         elements={0: "S", 5: "S"} if both_sides else ({0: "S", 5: "N", 6: "O"} if anomalous else None))
    laws = component_laws(matrix, n)
    sg = synth.xs.space_group()
    indices = np.array(classes_with_absent(synth.xs, d_min) if absent else synth.indices, dtype=np.int64).reshape(-1, 3)
    made = [twin_module.component_indices(indices, law) for law in laws]
    components = [rounded for rounded, _ in made]
    present = [~twin_module.absent_real(sg, exact) for _, exact in made]
    if absent:
        some = np.any(present, axis=0)
        indices = indices[some]
        components = [c[some] for c in components]
        present = [ok[some] for ok in present]
    cs = synth.xs.crystal_symmetry()
    flat = np.concatenate(components)
    friedel_apart = not sg.is_centric()
    asu = miller.set(cs, flex.miller_index([tuple(int(v) for v in h) for h in flat]), anomalous_flag=friedel_apart).map_to_asu()
    wanted = {tuple(int(v) for v in h) for h in asu.indices()} if classes == "components" else {tuple(int(v) for v in h) for h in
              miller.set(cs, flex.miller_index([tuple(int(v) for v in h) for h in indices]), anomalous_flag=friedel_apart).map_to_asu().indices()}
    fab_indices = sorted(wanted, key=lambda h: (h[2], h[1], h[0]))
    _, f_omit_fab = hs.partial_factors(synth, list(keep), fab_indices)
    mixed = np.zeros(len(indices))
    for fraction, rounded, ok in zip(fractions, components, present):
        f_keep, f_omit = hs.partial_factors(synth, list(keep), [tuple(int(v) for v in h) for h in rounded])
        mixed += fraction * np.abs(f_keep + f_omit) ** 2 * ok
    mixed *= K * K
    rng = random.Random(seed)
    lines = []
    for h, value in zip(indices, mixed):
        sigma = 0.03 * abs(float(value)) + 2.0
        lines.append(hs.hklf_line(tuple(int(v) for v in h), float(value) + (rng.gauss(0, sigma) if noise else 0.0), sigma))
    lines.append("   0   0   0    0.00    0.00")
    twin = "TWIN " + " ".join("%g" % v for v in matrix) + (" %d" % n if n != 2 else "")
    basf = [] if fixed else ["BASF " + " ".join("%.4f" % v for v in (start or [round(f * 0.7 + 0.04, 4) for f in fractions[1:]]))]
    ins = hs.subset_ins(synth, list(keep), ls=cycles, extra_lines=list(extra) + [twin] + basf, fvar="%g" % K, lists=lists)
    hkl = "\n".join(lines) + "\n"
    return ins, hkl, hs.fab_text(fab_indices, f_omit_fab, layout), {"synth": synth, "components": components, "present": present}


def without_hydrogen(res_text, hkl_text, layout="3I4-2F10.4"):
    """(the .res of a deposit without its hydrogen atoms, AFIX and HFIX; name.fab text with their A + iB at the unique indices of the data
    and of the components that a twin law makes of them): the hydrogen atoms of a COD structure as the part that SQUEEZE would have put
    in name.fab (f'' of H is 0, so the Friedel law of its A + iB is true).  The data of the deposit are the data."""
    import re
    from cctbx import miller
    from takanawa.shelx import build
    lines = res_text.split("\n")
    kept, skip = [], False
    for line in lines:
        words = line.split()
        if words and re.match(r"^(AFIX|HFIX|HTAB|CONF|MPLA|RTAB)(_\S+)?$", words[0], re.I):
            continue
        if words and re.match(r"^H(\d|[A-Z]\d|'|_)", words[0]) and len(words) >= 5 and words[1].isdigit():
            skip = line.rstrip().endswith("=")
            continue
        if skip:
            skip = line.rstrip().endswith("=")
            continue
        kept.append(line)
    model = build.build(res_text)
    xs = model.xray_structure
    flags = [s.scattering_type == "H" for s in xs.scatterers()]
    xs_h = xs.select(flex.bool(flags))
    cs = xs.crystal_symmetry()
    data = []
    for line in hkl_text.split("\n"):
        if len(line) < 12 or line[:12].split() == ["0", "0", "0"]:
            break
        data.append(tuple(int(line[i:i + 4]) for i in (0, 4, 8)))
    d_min = float(min(xs.unit_cell().d(h) for h in data)) * 0.999
    friedel_apart = not xs.space_group().is_centric()
    indices = xs.build_miller_set(anomalous_flag=friedel_apart, d_min=d_min).indices()
    ms = miller.set(cs, indices, anomalous_flag=friedel_apart)
    f = np.asarray(ms.structure_factors_from_scatterers(xs_h, algorithm="direct").f_calc().data())
    import hklf5_synth as hs
    return "\n".join(kept), hs.fab_text([tuple(int(v) for v in h) for h in indices], f, layout)


# ---- the torsion angle of CH3 and OH groups in a twin (HFIX 137, 147 without coordinates) -------------------------------------------

def hfix_twin(directory, cif, matrix, n, fractions, seed=5, d_min=0.9, cycles=0, no_dispersion=False, disp=None, absent=False, noise=True):
    """(ins, hkl) of a twin of a COD structure with hydrogen atoms (tests/data/cod, CC0): the data are the mixture of the components of the
    deposited model, hydrogen atoms at their deposited places included, at the scale of its osf (the fractions of all the components,
    the first included), and the model is the deposit without its hydrogen atoms and with one HFIX line for each of its AFIX groups (what
    `hinputs.stripped` makes), so that both programs find the torsion angle of the CH3 and OH groups from the difference map of
    the twin.  `disp` ({element: (f', f'')}, for the elements it names; the others are shelxl's own): the DISP lines of the data and the model
    (`shelxl.with_disp`, which puts them where shelxl takes them: between SFAC and UNIT); `no_dispersion`: 0 and 0 for every element."""
    import re
    import hinputs
    from takanawa.dev import cifref, shelxl
    from takanawa.shelx import insfile
    deposit = cifref.read_deposit(directory / cif)
    complete = shelxl.edited(deposit.res_text, drop={"ACTA", "LIST", "MERG", "FMAP", "PLAN", "BOND", "CONF", "HTAB", "MORE"}, ls_cycles=0)
    if no_dispersion:
        disp = {element: (0.0, 0.0) for element in insfile.read(complete).sfac}
    if disp:
        complete = shelxl.with_disp(complete, disp)
    osf = insfile.read(complete).fvar[0]
    twin = "TWIN " + " ".join("%g" % v for v in matrix) + (" %d" % n if n != 2 else "")
    basf = "BASF " + " ".join("%.4f" % f for f in fractions[1:])
    complete = complete.replace("FVAR", twin + "\n" + basf + "\nFVAR", 1)
    hkl = hkl_for(complete, matrix, n, fractions, seed, d_min=d_min, noise=noise, anomalous=True, absolute=osf ** 2, consistent=True,
                  absent=absent)
    stripped, _, _ = hinputs.stripped(cif[:-4], ls_cycles=cycles, directory=directory)
    stripped = re.sub(r"(?m)^(TWIN|BASF).*\n", "", stripped).replace("FVAR", twin + "\n" + basf + "\nFVAR", 1)
    if disp:
        stripped = shelxl.with_disp(stripped, disp)
    return stripped, hkl
