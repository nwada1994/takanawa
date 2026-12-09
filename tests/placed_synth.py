"""Noise-free data for a hydrogen placed on a mirror and then refined freely."""

import math
from fractions import Fraction

from cctbx import crystal, miller, sgtbx, xray
from cctbx.array_family import flex


def mirror_case(m=16, n=0, origin=0, cycles=3):
    origin = Fraction(origin)
    translation = 2 * origin
    symm = "X,%s-Y,Z" % translation
    group = sgtbx.space_group()
    group.expand_smx(sgtbx.rt_mx(symm))
    symmetry = crystal.symmetry((20, 20, 20, 90, 90, 90), space_group=group)
    y = float(origin)
    atoms = [("C1", "C", (.25, y, .25)), ("C2", "C", (.25, y, .31))]
    hydrogens = [("H1", "H", (.25, y, .2035))]
    if m == 9:
        atoms.append(("C3", "C", (.31, y, .35)))
        dx = .93 * math.sqrt(3) / 40
        hydrogens = [("H1A", "H", (.25 + dx, y, .22675)),
                     ("H1B", "H", (.25 - dx, y, .22675))]
    scatterers = flex.xray_scatterer([
        xray.scatterer(label=name, scattering_type=element, site=site,
                       occupancy=1, u=.036 if element == "H" else .03)
        for name, element, site in atoms + hydrogens])
    xs = xray.structure(crystal_symmetry=symmetry, scatterers=scatterers)
    xs.scattering_type_registry(table="it1992")
    for atom in xs.scatterers():
        atom.fp, atom.fdp = (.0033, .0016) if atom.scattering_type == "C" else (0, 0)
    indices = miller.build_set(symmetry, anomalous_flag=False, d_min=1.5)
    intensities = abs(indices.structure_factors_from_scatterers(
        xs, algorithm="direct").f_calc()).f_as_f_sq()
    hkl = "\n".join("%4d%4d%4d%8.2f%8.2f%4d" % (
        *index, value, max(.02 * value, .5), 1)
        for index, value in zip(indices.indices(), intensities.data()))
    hkl += "\n   0   0   0    0.00    0.00   0\n"
    lines = ["TITL placed hydrogen", "CELL 0.71073 20 20 20 90 90 90",
             "ZERR 1 .001 .001 .001 0 0 0", "LATT -1", "SYMM " + symm,
             "SFAC C H", "DISP C .0033 .0016 0", "DISP H 0 0 0",
             "UNIT %d %d" % (len(atoms), len(hydrogens)), "L.S. %d" % cycles,
             "WGHT .1", "FVAR 1.0", "HFIX %d C1" % (10 * m + n)]
    lines += ["%s 1 %.12f %.12f %.12f 10.5 .03" % (name, *site)
              for name, _, site in atoms]
    return "\n".join(lines + ["HKLF 4", "END", ""]), hkl
