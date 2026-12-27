"""The cell summary that shelxl writes after the UNIT line of name.lst: the volume,
F(000), the absorption coefficient Mu, the cell weight and the density
(docs/findings/listing-basics.md, section 1).

- F(000): the electrons of the UNIT contents, without the anomalous part (fcf.f000_from_unit);
- Mu: the DISP mu (the third number of the DISP line; per atom, times 0.1 over the volume)
  for an element that has a DISP line, else the NIST mass attenuation coefficient of cctbx
  at the wavelength of the CELL line (docs/findings/listing-basics.md, section 1.2);
- Cell Wt: the UNIT contents times the atomic weights, cctbx's current values for every element
  (one table, not chosen element by element: section 1.3); Rho = 1e24 / N_A times the cell
  weight over the volume.

D and T are hydrogen for the absorption (the NIST table has no D or T; for D, shelxl takes the
hydrogen value per atom: Mu of 10000 D without DISP is 0.48, not 0.96; T is not checked with shelxl)
and have their own masses in the cell weight (ISOTOPES, section 1.3).
"""

from __future__ import annotations

from dataclasses import dataclass

from cctbx import uctbx
from cctbx.eltbx import attenuation_coefficient, tiny_pse, xray_scattering

from . import fcf

AVOGADRO = 6.02214076e23
GRAMS_PER_CELL_TO_RHO = 1e24 / AVOGADRO     # g/cm3 per (g per cell / A^3)

# D and T: the element whose absorption they take, and their atomic masses in u, from CODATA 2018
# (the masses of 2H and 3H).  cctbx's table gives D 2.0 and has no T.  The masses are not chosen to
# match shelxl's Cell Wt: for 10000 D the Cell Wt differs by about 0.02 (docs/findings/listing-basics.md,
# section 1.3, recorded only).
ISOTOPES = {"D": ("H", 2.01410177812), "T": ("H", 3.01604928)}


@dataclass(frozen=True)
class CellSummary:
    volume: float
    f000: float
    mu: float           # mm-1
    cell_wt: float
    rho: float          # g/cm3


def element(sfac_label):
    """The element symbol of an SFAC label ('CO' is 'Co'; D and T are not in cctbx)."""
    return xray_scattering.get_standard_label(sfac_label, exact=True)


def weight(symbol):
    """The atomic weight of an element symbol: cctbx's current value."""
    return tiny_pse.table(symbol).weight()


def _element_and_mass(label):
    """(the element symbol for the absorption tables, the mass in the cell weight) of an SFAC label:
    the same for an element; for D and T, hydrogen and the isotope's own mass."""
    isotope = ISOTOPES.get(label.upper())
    if isotope is not None:
        return isotope
    symbol = element(label)
    return symbol, weight(symbol)


def summary(ins):
    """The CellSummary of a read .ins (insfile.InsFile), or None where it cannot be made: no UNIT
    with one number per SFAC entry, no CELL, or an element that the tables do not have."""
    if not ins.unit or len(ins.unit) != len(ins.sfac) or not ins.cell or ins.wavelength is None:
        return None
    try:
        volume = uctbx.unit_cell(tuple(ins.cell)).volume()
        f000 = fcf.f000_from_unit(ins)
        disp = {label.upper(): mu for label, mu in ins.disp_mu.items()}
        total = 0.0
        cell_wt = 0.0
        for k, (label, n) in enumerate(zip(ins.sfac, ins.unit)):
            entry = ins.sfac_long.get(k)        # a long SFAC line gives its own weight and mu (a DISP mu goes over it)
            symbol, mass = _element_and_mass(label) if entry is None else (None, entry.weight)
            cell_wt += n * mass
            if label.upper() in disp:
                total += n * disp[label.upper()]
            elif entry is not None:
                total += n * entry.mu
            else:
                mu_rho = attenuation_coefficient.get_table(symbol).mu_rho_at_angstrom(ins.wavelength)
                total += n * mu_rho * weight(symbol) / AVOGADRO * 1e24
    except (RuntimeError, ValueError, KeyError, IndexError):
        return None
    return CellSummary(volume=volume, f000=f000, mu=total / (10.0 * volume), cell_wt=cell_wt,
                       rho=cell_wt * GRAMS_PER_CELL_TO_RHO / volume)
