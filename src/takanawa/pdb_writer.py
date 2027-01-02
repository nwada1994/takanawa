"""name.pdb, which WPDB asks for, as SHELXL writes it (compared with it; docs/findings/macromolecules.md)."""
import math

from cctbx import adptbx

from . import atom_listing

# SHELXL's B is this times U(eq) in every input compared (10 values of U from 0.04 to 4.97, cells of all systems): 8 pi^2 + 5,
# not 8 pi^2 (78.957)
B_PER_U = 8 * math.pi ** 2 + 5


def _nint(value):
    return int(math.copysign(math.floor(abs(value) + .5), value))


def _b(u):
    text = "%6.2f" % (B_PER_U * u)
    return text if len(text) == 6 else "******"


def _residue(atom):
    """The 4 columns before the residue number: the letter of the PART and the class in 3, or a class of 4 letters alone."""
    cls = (atom.residue_class or "").upper()[:4]
    if len(cls) == 4:
        return cls
    part = chr(ord("A") + abs(atom.part) - 1) if atom.part else " "
    return "%s%3s" % (part, cls)


def write(refinement, number):
    """The text of name.pdb for `WPDB number`: the H atoms too when it is negative, and ANISOU when it is 2 or -2."""
    ins = refinement.model.ins
    structure = refinement.stored_structure()
    unit_cell = structure.unit_cell()
    symbol = structure.space_group_info().type().lookup_symbol()
    for origin in (" :1", " :2"):
        symbol = symbol.replace(origin, "")
    lines = ["CRYST1%9.3f%9.3f%9.3f%7.2f%7.2f%7.2f %-11s%5d"
             % (tuple(unit_cell.parameters()) + (symbol, _nint(ins.z if ins.z is not None else 1)))]
    fractionalization = unit_cell.fractionalization_matrix()
    for row in range(3):
        values = tuple(round(fractionalization[3 * row + column], 6) + 0. for column in range(3))
        lines.append("SCALE%d    %10.6f%10.6f%10.6f     %10.6f" % ((row + 1,) + values + (0.,)))
    serial = 0
    for atom, scatterer, v in zip(ins.atoms, structure.scatterers(), atom_listing.atom_values(refinement, False)):
        element = atom.element.upper()
        if element in ("H", "D") and number > 0:
            continue
        serial += 1
        name = atom.name.upper()
        name = (" %-3s" % name) if len(name) < 4 and len(element) == 1 else "%-4s" % name[:4]
        where = "%5d %s%s  %4d" % (serial, name, _residue(atom), atom.residue_number)
        x, y, z = unit_cell.orthogonalize(scatterer.site)
        u = v.ueq if v.ueq is not None else v.u[0]
        lines.append("ATOM  %s    %8.3f%8.3f%8.3f%6.3f%s          %2s" % (where, x, y, z, v.sof, _b(u), element))
        if abs(number) == 2 and scatterer.flags.use_u_aniso():
            cartesian = adptbx.u_star_as_u_cart(unit_cell, scatterer.u_star)       # U11 U22 U33 U12 U13 U23
            lines.append("ANISOU%s  %s      %2s" % (where, "".join("%7d" % _nint(1e4 * c) for c in cartesian), element))
    lines.append("END")
    return "\n".join(lines) + "\n"
