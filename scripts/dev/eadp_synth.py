"""Made-up structures for the comparisons of EADP and EXYZ with shelxl (step 21).

`structure(symbol, system, seed)` gives a cell, a space group and a few atoms (C, N, O) in
general positions with anisotropic U, all from the seed.  `ins(...)` writes them as an
.ins, with the instructions of the case added; the data come from the model that the
.ins itself describes (`hkl`), so that a case with EADP or EXYZ has data in which the
atoms really share what the instruction ties.  Nothing here reads SHELXL's output.
"""

from __future__ import annotations

import random

from cctbx import adptbx, crystal, sgtbx, uctbx, xray

DISP = {"C": (0.0033, 0.0016), "N": (0.0061, 0.0033), "O": (0.0106, 0.0060),
        "S": (0.1246, 0.1234), "H": (0.0, 0.0), "CL": (0.1484, 0.1585), "BR": (-0.2901, 2.4595)}
LATT = {"P": 1, "I": 2, "R": 3, "F": 4, "A": 5, "B": 6, "C": 7}

SYSTEMS = {
    "P 1 21/c 1": "mono", "P -1": "tri", "P b c a": "orth", "P 21 21 21": "orth",
    "C 1 2/c 1": "mono", "P 41 21 2": "tet", "P 3": "hex", "I 4/m": "tet", "P 1 21 1": "mono",
    "P n a 21": "orth",
}


def _cell(system, rng):
    def edge():
        return round(rng.uniform(7.0, 13.0), 3)
    if system == "tri":
        return (edge(), edge(), edge(), round(rng.uniform(78, 102), 2),
                round(rng.uniform(78, 102), 2), round(rng.uniform(78, 102), 2))
    if system == "mono":
        return (edge(), edge(), edge(), 90, round(rng.uniform(95, 115), 2), 90)
    if system == "orth":
        return (edge(), edge(), edge(), 90, 90, 90)
    if system == "tet":
        a = edge()
        return (a, a, edge(), 90, 90, 90)
    a = edge()
    return (a, a, edge(), 90, 90, 120)


def _u_cif(uc, rng):
    """Six U in SHELXL's order (U11 U22 U33 U23 U13 U12) of a positive definite tensor."""
    eig = [rng.uniform(0.020, 0.045) for _ in range(3)]
    # a random rotation from three angles
    import math
    a, b, c = (rng.uniform(0, 2 * math.pi) for _ in range(3))
    ca, sa, cb, sb, cc, sc = math.cos(a), math.sin(a), math.cos(b), math.sin(b), math.cos(c), math.sin(c)
    r = [[ca * cb, ca * sb * sc - sa * cc, ca * sb * cc + sa * sc],
         [sa * cb, sa * sb * sc + ca * cc, sa * sb * cc - ca * sc],
         [-sb, cb * sc, cb * cc]]
    m = [[sum(r[i][k] * eig[k] * r[j][k] for k in range(3)) for j in range(3)] for i in range(3)]
    cart = (m[0][0], m[1][1], m[2][2], m[0][1], m[0][2], m[1][2])
    u11, u22, u33, u12, u13, u23 = adptbx.u_cart_as_u_cif(uc, cart)
    return (u11, u22, u33, u23, u13, u12)


def _chain(cell, sg, rng, n, elements, min_distance):
    """n atoms in a chain of bonds of 1.40 to 1.55 A (angles near 110 degrees) with no contact
    shorter than min_distance, also to the symmetry equivalents; None if it fails."""
    import math
    uc = uctbx.unit_cell(cell)
    cs = crystal.symmetry(unit_cell=uc, space_group=sg)
    first = [rng.random() for _ in range(3)]
    sites = [first]
    for _ in range(n - 1):
        for _ in range(200):
            previous = uc.orthogonalize(sites[-1])
            if len(sites) > 1:
                before = uc.orthogonalize(sites[-2])
                axis = [a - b for a, b in zip(previous, before)]
            else:
                axis = [rng.gauss(0, 1) for _ in range(3)]
            norm = math.sqrt(sum(a * a for a in axis))
            axis = [a / norm for a in axis]
            # a direction at about 70 degrees to the last bond, in a random plane
            rnd = [rng.gauss(0, 1) for _ in range(3)]
            dot = sum(a * b for a, b in zip(rnd, axis))
            perp = [r - dot * a for r, a in zip(rnd, axis)]
            pn = math.sqrt(sum(a * a for a in perp))
            perp = [a / pn for a in perp]
            theta = math.radians(rng.uniform(62, 76))
            length = rng.uniform(1.40, 1.55)
            step = [length * (math.cos(theta) * a + math.sin(theta) * b) for a, b in zip(axis, perp)]
            new = uc.fractionalize([a + b for a, b in zip(previous, step)])
            trial = sites + [list(new)]
            xs = xray.structure(crystal.special_position_settings(cs, min_distance_sym_equiv=0.5))
            for k, xyz in enumerate(trial):
                xs.add_scatterer(xray.scatterer(label="A%d" % k, site=xyz, u=0.03, scattering_type="C"))
            if xs.special_position_indices().size():
                continue
            table = xs.pair_asu_table(distance_cutoff=min_distance).extract_pair_sym_table()
            clash = False
            for i, row in enumerate(table):
                for j, ops in row.items():
                    if abs(i - j) != 1 or len(ops) > 1 or (i == j):
                        clash = True
            if clash:
                continue
            sites = trial
            break
        else:
            return None
    return sites


def structure(symbol, seed, n=8, elements=("C", "C", "C", "N", "O"), min_distance=1.25, chain=False):
    """(cell, space group, [(element, xyz, U cif tuple)]) from the seed.  With chain=True the
    atoms form one chain of bonds (so that DELU, SIMU, RIGU and riding hydrogen atoms have
    neighbours); the elements are drawn from `elements`."""
    rng = random.Random(seed)
    system = SYSTEMS[symbol]
    cell = _cell(system, rng)
    sg = sgtbx.space_group_info(symbol).group()
    cell = tuple(round(x, 4) for x in sg.average_unit_cell(uctbx.unit_cell(cell)).parameters())
    uc = uctbx.unit_cell(cell)
    cs = crystal.symmetry(unit_cell=uc, space_group=sg)
    for _ in range(2000):
        if chain:
            sites = _chain(cell, sg, rng, n, elements, min_distance)
            if sites is None:
                continue
            atoms = [(rng.choice(elements), [round(c, 5) for c in xyz],
                      tuple(round(v, 5) for v in _u_cif(uc, rng))) for xyz in sites]
            return cell, sg, atoms
        atoms = [(rng.choice(elements), [round(rng.random(), 5) for _ in range(3)],
                  tuple(round(v, 5) for v in _u_cif(uc, rng))) for _ in range(n)]
        xs = xray.structure(crystal.special_position_settings(cs, min_distance_sym_equiv=0.5))
        for k, (e, xyz, _) in enumerate(atoms):
            xs.add_scatterer(xray.scatterer(label="A%d" % k, site=xyz, u=0.03, scattering_type=e))
        if xs.special_position_indices().size():
            continue
        table = xs.pair_asu_table(distance_cutoff=min_distance)
        if all(len(row) == 0 for row in table.table()):
            return cell, sg, atoms
    raise RuntimeError("no structure for seed %d" % seed)


def header(cell, sg, elements, ls=40, extra=(), wght="0.05 0.5", fvar="1.0", damp=None, title="made-up",
           units=None):
    latt = LATT[sg.conventional_centring_type_symbol()]
    if not sg.is_centric():
        latt = -latt
    lines = ["TITL %s" % title, "CELL 0.71073 %s" % " ".join(str(c) for c in cell),
             "ZERR 4 0.001 0.001 0.001 0 0 0", "LATT %d" % latt]
    for op in sg.smx():
        xyz = op.as_xyz().upper().replace(" ", "")
        if xyz != "X,Y,Z":
            lines.append("SYMM " + xyz)
    lines.append("SFAC " + " ".join(elements))
    for e in elements:
        f1, f2 = DISP[e.upper()]
        lines.append("DISP $%s %.4f %.4f 0" % (e, f1, f2))
    lines.append("UNIT " + " ".join(str(units[e]) if units else "8" for e in elements))
    lines.append("L.S. %d" % ls)
    if damp:
        lines.append("DAMP " + damp)
    lines += list(extra)
    lines += ["WGHT %s" % wght, "FVAR %s" % fvar]
    return lines


def atom_line(name, sfac, xyz, sof="11", u=None, iso=None):
    """An atom line: anisotropic from the tuple `u` (U11 U22 U33 U23 U13 U12; each a number or
    a string such as '21.0'), or isotropic with `iso`."""
    head = "%s %d %.5f %.5f %.5f %s" % (name, sfac, xyz[0], xyz[1], xyz[2], sof)
    if iso is not None:
        return head + " " + (iso if isinstance(iso, str) else "%.5f" % iso)

    def one(v):
        return v if isinstance(v, str) else "%.5f" % v
    return head + " " + " ".join(one(v) for v in u[:2]) + " =\n  " + " ".join(one(v) for v in u[2:])


def ins(symbol, seed, n=8, instructions=(), before_atoms=(), aniso=True, ls=40, extra=(),
        names=None, order=None, iso_value=0.03, fvar="1.0", damp=None, edit=None, elements=None,
        chain=False, pool=("C", "C", "C", "N", "O")):
    """The .ins of the made-up structure of `seed` with `instructions` (a list of lines put
    before the first atom), `before_atoms` lines before the instructions, the atoms in
    `order` (a list of indices; default: as made).  `edit(lines)` may change the lines of the
    atoms (a list of (name, line) pairs) before they are written."""
    cell, sg, atoms = structure(symbol, seed, n=n, chain=chain, elements=pool)
    present = []
    for e, _, _ in atoms:
        if e not in present:
            present.append(e)
    if elements:
        present = list(elements)
    z = len(sg.all_ops())
    counts = {e: sum(1 for a in atoms if a[0] == e) * z + (z if elements and e not in
                                                              [a[0] for a in atoms] else 0)
              for e in present}
    names = names or ["%s%d" % (e, k + 1) for k, (e, _, _) in enumerate(atoms)]
    extra = [line.format("", *names) for line in extra]
    lines = header(cell, sg, present, ls=ls, extra=extra, fvar=fvar, damp=damp, units=counts)
    pairs = []
    for k in (order if order is not None else range(len(atoms))):
        e, xyz, u = atoms[k]
        if aniso:
            pairs.append((names[k], atom_line(names[k], present.index(e) + 1, xyz, u=u)))
        else:
            pairs.append((names[k], atom_line(names[k], present.index(e) + 1, xyz,
                                              iso=sum(u[:3]) / 3 if iso_value is None else iso_value)))
    if edit is not None:
        pairs = edit(pairs)
    # {1}, {2}, ... in an instruction stand for the names of the atoms in the order they were made
    body = [line.format("", *names) for line in list(before_atoms) + list(instructions)]
    lines += body + [line for _, line in pairs] + ["HKLF 4", "END", ""]
    return "\n".join(lines), names


def hkl(ins_text, d_min=0.9, seed=1):
    """Fo^2 of the model that the .ins describes (the same for EADP and EXYZ: the atoms
    share what the instruction ties), sigma = 0.03 Fo^2 + 2 and noise of that size."""
    import io
    from cctbx.array_family import flex
    from takanawa.shelx import build
    xs = build.build(ins_text).xray_structure
    fc = xs.structure_factors(d_min=d_min, algorithm="direct").f_calc()
    i = fc.as_intensity_array()
    k = 3000.0 / flex.max(i.data())
    rng = random.Random(seed)
    data, sigmas = flex.double(), flex.double()
    for v in i.data():
        s = 0.03 * k * v + 2.0
        data.append(k * v + rng.gauss(0.0, s))
        sigmas.append(s)
    obs = i.customized_copy(data=data, sigmas=sigmas)
    f = io.StringIO()
    obs.export_as_shelx_hklf(file_object=f, normalise_if_format_overflow=True)
    return f.getvalue()
