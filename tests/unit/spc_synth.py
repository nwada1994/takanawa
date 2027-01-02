"""Synthetic inputs with atoms on special positions, for the `Special position constraints for`
section of name.lst (unit and SHELXL comparison tests)."""

from cctbx import crystal, miller, sgtbx

LATTICE = {"P": 1, "I": 2, "R": 3, "F": 4, "A": 5, "B": 6, "C": 7}
UANIS = "0.03 0.04 =\n 0.05 0.001 0.002 0.003\n"


def atom(name, xyz, sof="11.0", u=UANIS, sfac=1):
    return "%s %d %s %s %s" % (name, sfac, xyz, sof, u)


def _head(symbol, extra, ls, sfac, unit):
    info = sgtbx.space_group_info(symbol)
    group = info.group()
    cell = info.any_compatible_unit_cell(volume=1500)
    lattice = LATTICE[group.conventional_centring_type_symbol()]
    lines = ["TITL " + symbol, "CELL 0.71073 %.4f %.4f %.4f %.3f %.3f %.3f" % cell.parameters(),
             "ZERR 1 0.001 0.001 0.001 0 0 0", "LATT %d" % (lattice if group.is_origin_centric() else -lattice)]
    for i in range(group.n_smx()):
        operator = group(0, 0, i)
        if not operator.is_unit_mx():
            lines.append("SYMM " + operator.as_xyz().upper())
    lines += ["SFAC " + sfac, "UNIT " + unit, ls, "FMAP 2", "PLAN 1"] + list(extra)
    lines.append("FVAR 1.0 0.5 0.03 0.7")
    return "\n".join(lines) + "\n", cell, group


def case(symbol, atoms, extra=(), ls="L.S. 0", sfac="C", unit="10"):
    """(.ins, .hkl) of `symbol` with the atom lines `atoms` (a string)."""
    head, cell, group = _head(symbol, extra, ls, sfac, unit)
    symmetry = crystal.symmetry(unit_cell=cell, space_group=group)
    indices = miller.build_set(symmetry, anomalous_flag=False, d_min=1.5).indices()
    hkl = "".join("%4d%4d%4d%8.2f%8.2f\n" % (h + (100.0 + sum(abs(v) for v in h), 5.0)) for h in indices)
    return head + atoms + "HKLF 4\nEND\n", hkl + "%4d%4d%4d%8.2f%8.2f\n" % (0, 0, 0, 0, 0)


def wyckoff_atoms(symbol, isotropic=False):
    """One atom on each special position of `symbol` (the representative of cctbx's table)."""
    info = sgtbx.space_group_info(symbol)
    table = sgtbx.wyckoff_table(info.type())
    atoms, number = "", 0
    for k in range(table.size()):
        position = table.position(k)
        if position.multiplicity() == info.group().order_z():
            continue
        number += 1
        site = tuple(v % 1 for v in position.special_op() * (0.1234, 0.2345, 0.3456))
        atoms += atom("C%d" % number, "%.6f %.6f %.6f" % site, u="0.04\n" if isotropic else UANIS)
    return atoms


# positions in orientations that the representatives of the table do not have
HEXAGONAL_ORIENTATIONS = "".join(atom("C%d" % (k + 1), xyz) for k, xyz in enumerate((
    "0.2345 0.11725 0.3456", "0.2345 -0.2345 0.3456", "0.2345 0.0 0.3456", "0.2345 0.2345 0.3456",
    "0.0 0.2345 0.3456", "0.11725 -0.11725 0.5", "0.2345 0.11725 0.5")))
CUBIC_ORIENTATIONS = "".join(atom("C%d" % (k + 1), xyz) for k, xyz in enumerate((
    "0.2345 -0.2345 0.2345", "0.2345 -0.2345 0.3", "0.3 0.2345 -0.2345", "0.2345 0.2 -0.2345",
    "0.5 0.2345 -0.2345")))

# name: (space group, atoms, extra instructions, SFAC, UNIT)
CASES = {
    "fixed_x": ("P 4/m m m", atom("C1", "10.1234 0.5 0.3456"), (), "C", "10"),
    "fixed_y_sof": ("P 4/m m m", atom("C1", "0.1234 10.5 0.3456", "10.5"), (), "C", "10"),
    "sof_u": ("P 4/m m m", atom("C1", "0.1234 0.5 0.3456", "10.5", u="10.05\n"), (), "C", "10"),
    "all_retained": ("P 4/m m m", atom("C1", "10.1234 10.5 10.3456", "10.5", u="10.05\n"), (), "C", "10"),
    "parts": ("P 4/m m m", atom("C1", "0.1234 0.0 0.3456", "10.25") + "PART 1\n"
              + atom("C2", "0.1234 0.5 0.3456", "21.0") + "PART 2\n" + atom("C3", "0.3 0.5 0.5", "-21.0")
              + "PART 0\n", (), "C", "10"),
    "part_sof": ("P 4/m m m", "PART 1 21.0\n" + atom("C1", "0.1234 0.5 0.3456") + "PART 2 10.5\n"
                 + atom("C2", "0.1234 0.0 0.3456") + "PART 0\nPART 1 11.0\n"
                 + atom("C3", "0.3 0.5 0.5", "10.5") + "PART 0\n", (), "C", "10"),
    "anis": ("P 4/m m m", atom("C1", "0.1234 0.5 0.3456", u="0.05\n")
             + atom("C2", "0.1234 0.0 0.3456", u="10.05\n"), ("ANIS",), "C", "10"),
    "residue": ("P 4/m m m", "RESI 2 LIG\n" + atom("C1", "0.1234 0.5 0.3456") + "PART 1\n"
                + atom("C2", "0.1234 0.0 0.3456", "10.5") + "PART 0\nRESI 0\n", (), "C", "10"),
    "negative_part": ("P 4/m m m", "PART -1\n" + atom("C1", "0.1234 0.505 0.3456", "10.5", u="0.05\n")
                      + "PART 0\n" + atom("C2", "0.1234 0.0 0.3456"), (), "C", "10"),
    "eadp_follower": ("P 4/m m m", atom("C1", "0.3 0.2 0.25") + atom("C2", "0.1234 0.0 0.3456"),
                      ("EADP C1 C2",), "C", "10"),
    "exyz_moved_off": ("P 4/m m m", atom("C1", "0.3 0.2 0.25", "10.5")
                       + atom("N2", "0.3 0.5 0.25", "10.5", sfac=2),
                       ("EXYZ C1 N2", "EADP C1 N2"), "C N", "5 5"),
    "exyz_moved_on": ("P 4/m m m", atom("C1", "0.1234 0.5 0.3456", "10.25")
                      + atom("N2", "0.3 0.2 0.25", "10.25", sfac=2),
                      ("EXYZ C1 N2", "EADP C1 N2"), "C N", "5 5"),
}
# SHELXL does not come back from L.S. 0 with EXYZ on a special position
DAMPED = ("exyz_moved_off", "exyz_moved_on")


def named(name):
    symbol, atoms, extra, sfac, unit = CASES[name]
    ls = "L.S. 1\nDAMP 0.7 0.000000001" if name in DAMPED else "L.S. 0"
    return case(symbol, atoms, extra, ls=ls, sfac=sfac, unit=unit)


def section(lst):
    """The section of name.lst: from the first `Special position constraints` heading to the last blank
    line after the last one (without takanawa's own warnings)."""
    lines = [l for l in lst.splitlines() if not l.startswith(" ** ")]
    heads = [i for i, l in enumerate(lines) if l.startswith(" Special position constraints for ")]
    if not heads:
        return []
    start = heads[0]
    while start > 0 and not lines[start - 1].strip():
        start -= 1
    end = heads[-1]
    while end < len(lines) and lines[end].strip():
        end += 1
    while end < len(lines) and not lines[end].strip():
        end += 1
    return lines[max(start - 1, 0):end + 1]
