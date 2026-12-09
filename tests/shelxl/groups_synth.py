"""Made-up structures in many space groups for runs against shelxl (docs/findings/qpeaks.md section 6).

Seven atoms of C, N, O, S at random positions (an eighth, S, on a special position where the group has
one), the data of the complete structure at 0.8 A with 3 % noise, and a model that lacks one atom, so that the
difference map has a strong peak where it was.  The cell is made compatible with the group (any setting).
Everything comes from the seed.
"""

import random

from cctbx import sgtbx, uctbx

import fourier_synth as synth


def make(symbol, seed, special=True):
    """(cell, space group, [(element, xyz, sof)]) of the structure of `seed` in `symbol`."""
    rng = random.Random(seed)
    sg = sgtbx.space_group_info(symbol).group()
    edges = [round(rng.uniform(5.0, 14.0), 3) for _ in range(3)]
    angles = [round(rng.uniform(80, 100), 2) for _ in range(3)]
    if sg.crystal_system() == "Monoclinic":
        angles = [90.0, 90.0, 90.0]
        angles[rng.randrange(3)] = round(rng.uniform(95, 115), 2)
    cell = tuple(round(x, 4) for x in sg.average_unit_cell(uctbx.unit_cell(tuple(edges) + tuple(angles))).parameters())
    uc = uctbx.unit_cell(cell)
    atoms = [(rng.choice(["C", "N", "O", "S"]), [rng.random() for _ in range(3)], 1.0) for _ in range(7)]
    if special:
        for _ in range(50):
            p = tuple(rng.random() for _ in range(3))
            site = sgtbx.site_symmetry(uc, sg, p, 1.5)
            if site.multiplicity() < sg.order_z():
                atoms.append(("S", list(tuple(site.exact_site())), site.multiplicity() / sg.order_z()))
                break
    return cell, sg, atoms


def case(symbol, seed, special=True):
    """(.ins, .hkl) of the model without its seventh atom, FMAP 2 and PLAN 20, L.S. 0."""
    cell, sg, atoms = make(symbol, seed, special)
    complete = synth.ins_text(cell, sg, atoms, False, ls=0)
    hkl = synth.hkl_text(complete.replace("FMAP 2\nPLAN 20\n", ""), 0.8, seed)
    return synth.ins_text(cell, sg, atoms, True, ls=0), hkl
