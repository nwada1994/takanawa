"""Made-up structures with atoms on special positions, for EADP and EXYZ (issue #11).

`ins(cell_name, atoms, ...)` writes an .ins: `atoms` is a list of `Atom` (name, element,
fractional position, U), each on the special position that the position gives, with the
occupancy that SHELXL writes for that position (10 + share) and a U that its site symmetry
allows (a random positive definite tensor averaged over the site, or the one given).  The
data (`hkl`) are the structure factors of those atoms, each with its own U: the instructions
of a case (EADP, EXYZ ...) are not in them, so a tied model converges to a compromise, the
same in both programs.  Nothing here reads SHELXL's output.
"""

from __future__ import annotations

import io
import math
import random
from dataclasses import dataclass, field

from cctbx import adptbx, crystal, sgtbx, uctbx, xray
from cctbx.array_family import flex

# name: (space group, cell); the groups are centred on an inversion centre where they have one
CELLS = {
    "p-1": ("P -1", (7.3, 8.9, 10.1, 84.0, 96.0, 103.0)),
    "p21": ("P 1 21 1", (7.3, 8.9, 10.1, 90, 103.0, 90)),      # polar (for BLOC, test_bloc.py)
    "p2m": ("P 1 2/m 1", (8.1, 7.4, 9.3, 90, 102.0, 90)),
    "c2c": ("C 1 2/c 1", (12.4, 8.3, 9.7, 90, 108.0, 90)),
    "pmmm": ("P m m m", (7.1, 8.6, 9.9, 90, 90, 90)),
    "pmmm-b": ("P m m m", (9.0, 12.0, 11.0, 90, 90, 90)),
    "pnma": ("P n m a", (9.8, 8.4, 7.9, 90, 90, 90)),
    "p4mmm": ("P 4/m m m", (8.2, 8.2, 9.4, 90, 90, 90)),
    "i4m": ("I 4/m", (9.6, 9.6, 8.8, 90, 90, 90)),
    "p-3m1": ("P -3 m 1", (8.4, 8.4, 9.1, 90, 90, 120)),
    "p6mmm": ("P 6/m m m", (9.2, 9.2, 7.7, 90, 90, 120)),
    "pm-3m": ("P m -3 m", (9.5, 9.5, 9.5, 90, 90, 90)),
    "pm-3": ("P m -3", (9.5, 9.5, 9.5, 90, 90, 90)),
    "fdd2": ("F d d 2", (13.6, 15.1, 8.5, 90, 90, 90)),
}
LATT = {"P": 1, "I": 2, "R": 3, "F": 4, "A": 5, "B": 6, "C": 7}


@dataclass
class Atom:
    name: str
    element: str
    xyz: tuple
    u: object = None            # None: made from the seed; a float: isotropic; 6 values: U11 U22 U33 U23 U13 U12
    sof: object = None          # None: the share of the position; a number or a string such as "21"
    part: int = 0
    codes: dict = field(default_factory=dict)    # {"u11": "21.0", "x": "10.0", "u": "21.0"}


def symmetry(cell_name):
    symbol, cell = CELLS[cell_name]
    sg = sgtbx.space_group_info(symbol).group()
    uc = uctbx.unit_cell(cell)
    return cell, sg, uc, crystal.symmetry(unit_cell=uc, space_group=sg)


def site(cs, xyz):
    """(site symmetry, exact position, share of the general multiplicity)."""
    ss = cs.special_position_settings(min_distance_sym_equiv=0.5).site_symmetry(xyz)
    share = ss.multiplicity() / cs.space_group().order_z()
    return ss, tuple(ss.exact_site()), share


def _random_u(uc, rng):
    eig = [rng.uniform(0.022, 0.050) for _ in range(3)]
    a, b, c = (rng.uniform(0, 2 * math.pi) for _ in range(3))
    ca, sa, cb, sb, cc, sc = math.cos(a), math.sin(a), math.cos(b), math.sin(b), math.cos(c), math.sin(c)
    r = [[ca * cb, ca * sb * sc - sa * cc, ca * sb * cc + sa * sc],
         [sa * cb, sa * sb * sc + ca * cc, sa * sb * cc - ca * sc],
         [-sb, cb * sc, cb * cc]]
    m = [[sum(r[i][k] * eig[k] * r[j][k] for k in range(3)) for j in range(3)] for i in range(3)]
    return (m[0][0], m[1][1], m[2][2], m[0][1], m[0][2], m[1][2])


def u_of(uc, ss, atom, rng):
    """(U11, U22, U33, U23, U13, U12) in SHELXL's order, or a float for an isotropic atom."""
    if isinstance(atom.u, float):
        return atom.u
    if atom.u is not None:
        return tuple(atom.u)
    u_star = adptbx.u_cart_as_u_star(uc, _random_u(uc, rng))
    if not ss.is_point_group_1():
        u_star = ss.average_u_star(u_star)
    u11, u22, u33, u12, u13, u23 = adptbx.u_star_as_u_cif(uc, u_star)
    return (u11, u22, u33, u23, u13, u12)


def _resolved(cell_name, atoms, seed):
    """[(atom, exact position, share, U)] with the U made once from the seed."""
    cell, sg, uc, cs = symmetry(cell_name)
    rng = random.Random(seed)
    out = []
    for atom in atoms:
        ss, exact, share = site(cs, atom.xyz)
        out.append((atom, exact, share, u_of(uc, ss, atom, rng)))
    return cell, sg, uc, cs, out


def _number(v):
    return v if isinstance(v, str) else "%.6f" % v


def atom_line(atom, exact, share, u, sfac):
    xyz = [atom.codes.get(k, "%.6f" % v) for k, v in zip("xyz", exact)]
    sof = atom.sof
    if sof is None:
        sof = "%.5f" % (10 + share) if share < 1 else "11.00000"
    if sof == "":               # sof and U left out
        return "%-4s %d %s %s %s" % (atom.name, sfac, xyz[0], xyz[1], xyz[2])
    head = "%-4s %d %s %s %s %s" % (atom.name, sfac, xyz[0], xyz[1], xyz[2], sof)
    if isinstance(u, float):
        return head + " " + atom.codes.get("u", "%.5f" % u)
    values = [atom.codes.get(k, "%.5f" % v)
              for k, v in zip(("u11", "u22", "u33", "u23", "u13", "u12"), u)]
    return head + " " + " ".join(values[:2]) + " =\n  " + " ".join(values[2:])


def ins(cell_name, atoms, instructions=(), ls=40, seed=1, fvar="1.0", damp=None, wght="0.1",
        extra=(), title="made-up", more=None, method="L.S."):
    cell, sg, uc, cs, items = _resolved(cell_name, atoms, seed)
    elements = []
    for atom, _, _, _ in items:
        if atom.element not in elements:
            elements.append(atom.element)
    if "H" not in elements and any(line.startswith("HFIX") for line in instructions):
        elements.append("H")            # the hydrogen atoms that HFIX makes
    latt = LATT[sg.conventional_centring_type_symbol()]
    if not sg.is_centric():
        latt = -latt
    counts = {e: 0.0 for e in elements}
    for atom, _, share, _ in items:
        counts[atom.element] += share * sg.order_z()
    lines = ["TITL %s" % title, "CELL 0.71073 %s" % " ".join("%g" % c for c in cell),
             "ZERR 4 0.001 0.001 0.001 0 0 0", "LATT %d" % latt]
    for op in sg.smx():
        xyz = op.as_xyz().upper().replace(" ", "")
        if xyz != "X,Y,Z":
            lines.append("SYMM " + xyz)
    lines.append("SFAC " + " ".join(elements))
    lines += ["DISP $%s 0 0 0" % e for e in elements]
    lines.append("UNIT " + " ".join("%g" % max(1.0, round(counts[e], 2)) for e in elements))
    lines.append("%s %d" % (method, ls))
    if more is not None:
        lines.append("MORE %d" % more)
    if damp:
        lines.append("DAMP " + damp)
    lines += list(extra)
    lines += list(instructions)
    lines += ["WGHT %s" % wght, "FVAR %s" % fvar]
    part = 0
    for atom, exact, share, u in items:
        if atom.part != part:
            lines.append("PART %d" % atom.part)
            part = atom.part
        lines.append(atom_line(atom, exact, share, u, elements.index(atom.element) + 1))
    if part:
        lines.append("PART 0")
    lines += ["HKLF 4", "END", ""]
    return "\n".join(lines)


def data(cell_name, atoms, seed=1, d_min=0.75, noise=0.02, scale=3000.0, fvar_values=(1.0,), exti=0.0):
    """The HKLF 4 text of the atoms above (each with its own U; a sof given as a string such as
    "21" or "-21" takes the value of `fvar_values`).  `exti`: the extinction of SHELXL's EXTI that the
    intensities have (Mo radiation)."""
    cell, sg, uc, cs, items = _resolved(cell_name, atoms, seed)
    xs = xray.structure(crystal.special_position_settings(cs, min_distance_sym_equiv=0.5))
    for atom, exact, share, u in items:
        occupancy = 1.0
        if atom.sof is not None:
            word = str(atom.sof)
            value = float(word)
            if value > 10:
                if value < 20:
                    occupancy = (value - 10) / share
                else:
                    number = int(value // 10)
                    occupancy = (value - 10 * number) * fvar_values[number - 1] / share
            elif value < -10:
                number = int(-value // 10)
                occupancy = (-value - 10 * number) * (1 - fvar_values[number - 1]) / share
        if isinstance(u, float):
            sc = xray.scatterer(label=atom.name, site=exact, u=u, occupancy=occupancy,
                                scattering_type=atom.element)
        else:
            u11, u22, u33, u23, u13, u12 = u
            sc = xray.scatterer(label=atom.name, site=exact,
                                u=adptbx.u_cif_as_u_star(uc, (u11, u22, u33, u12, u13, u23)),
                                occupancy=occupancy, scattering_type=atom.element)
        xs.add_scatterer(sc)
    xs.scattering_type_registry(table="it1992")
    fc = xs.structure_factors(d_min=d_min, algorithm="direct").f_calc()
    i = fc.as_intensity_array()
    if exti:
        sin_theta = 0.71073 * flex.sqrt(uc.d_star_sq(i.indices())) / 2
        values = i.data()
        for j in range(values.size()):
            sin_2theta = 2 * sin_theta[j] * math.sqrt(1 - sin_theta[j] ** 2)
            values[j] /= math.sqrt(1 + 0.001 * exti * values[j] * 0.71073 ** 3 / sin_2theta)
    k = scale / flex.max(i.data())
    rng = random.Random(seed + 1000)
    values, sigmas = flex.double(), flex.double()
    for v in i.data():
        s = noise * k * v + 2.0
        values.append(k * v + rng.gauss(0.0, s))
        sigmas.append(s)
    obs = i.customized_copy(data=values, sigmas=sigmas)
    f = io.StringIO()
    obs.export_as_shelx_hklf(file_object=f, normalise_if_format_overflow=True)
    return f.getvalue()


def twinned(cell_name, atoms, seed=1, d_min=0.8, k=0.3, noise=0.02, scale=3000.0, hklf5=False):
    """The data of a twin whose second component is turned by 90 degrees about c (h k l -> k h -l):
    HKLF 4 text for TWIN and BASF, or HKLF 5 text (each measurement as the two indices, BASF)."""
    cell, sg, uc, cs, items = _resolved(cell_name, atoms, seed)
    xs = xray.structure(crystal.special_position_settings(cs, min_distance_sym_equiv=0.5))
    for atom, exact, share, u in items:
        u11, u22, u33, u23, u13, u12 = u
        xs.add_scatterer(xray.scatterer(label=atom.name, site=exact,
                                        u=adptbx.u_cif_as_u_star(uc, (u11, u22, u33, u12, u13, u23)),
                                        scattering_type=atom.element))
    xs.scattering_type_registry(table="it1992")
    fc = xs.structure_factors(d_min=d_min, algorithm="direct", anomalous_flag=False).f_calc()
    index = fc.indices()
    other = flex.miller_index([(h[1], h[0], -h[2]) for h in index])
    from cctbx import miller
    second = miller.set(crystal_symmetry=cs, indices=other, anomalous_flag=False).structure_factors_from_scatterers(
        xray_structure=xs, algorithm="direct").f_calc()
    first = fc.as_intensity_array().data()
    second = second.as_intensity_array().data()
    both = [(1 - k) * a + k * b for a, b in zip(first, second)]
    factor = scale / max(both)
    rng = random.Random(seed + 2000)
    lines = []
    for h, o, v in zip(index, other, both):
        s = noise * factor * v + 2.0
        value = factor * v + rng.gauss(0.0, s)
        if hklf5:
            lines.append("%4d%4d%4d%8.2f%8.2f%4d" % (o[0], o[1], o[2], value, s, -2))
            lines.append("%4d%4d%4d%8.2f%8.2f%4d" % (h[0], h[1], h[2], value, s, 1))
        else:
            lines.append("%4d%4d%4d%8.2f%8.2f" % (h[0], h[1], h[2], value, s))
    lines.append("%4d%4d%4d%8.2f%8.2f" % (0, 0, 0, 0, 0) + ("%4d" % 0 if hklf5 else ""))
    return "\n".join(lines) + "\n"
