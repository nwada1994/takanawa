"""Inputs with long SFAC lines, made from public structures and cctbx's tables (test_sfac_long.py, tests/shelxl).

`SFAC E a1 b1 a2 b2 a3 b3 a4 b4 c f' f" mu r wt` writes the scattering factor of an element by its coefficients.  The
coefficients here are those of International Tables (cctbx's "it1992" for X-rays, "electron" for electrons).
"""

from __future__ import annotations

import re
from pathlib import Path

from cctbx.eltbx import covalent_radii, tiny_pse, xray_scattering

from takanawa.dev import cifref

COD = Path(__file__).resolve().parents[1] / "data" / "cod"

# f', f'' of the 2022811 elements near Mo K-alpha (rounded values of no weight for the tests) and a made-up mu
DISPERSION = {"C": (0.0033, 0.0016, 11.5), "H": (0.0, 0.0, 0.66), "N": (0.0061, 0.0033, 19.6), "O": (0.0106, 0.006, 32.5),
              "CL": (0.1484, 0.1585, 1100.0), "I": (-0.4742, 1.8119, 40000.0)}


def cod(cod_id):
    """(the .res of a COD structure as SHELXL wrote it, its .hkl)."""
    deposit = cifref.read_deposit(COD / ("%s.cif" % cod_id))
    return deposit.res_text, deposit.hkl_text


def long_line(element, fp, fdp, mu, table="it1992", radius=None, weight=None, scale=1.0):
    """The long SFAC line of `element`, wrapped so that no line reaches 80 characters."""
    symbol = element.capitalize()
    if table == "electron":
        from cctbx.eltbx import e_scattering
        gaussian = e_scattering.ito_vol_c_2011_table_4_3_2_2_entry_as_gaussian(label=symbol, exact=True)
        a, b, c = list(gaussian.array_of_a()), list(gaussian.array_of_b()), gaussian.c()
    else:
        gaussian = xray_scattering.it1992(symbol).fetch()
        a, b, c = list(gaussian.array_of_a()), list(gaussian.array_of_b()), gaussian.c()
    a = [value * scale for value in a] + [0.0] * (4 - len(a))
    b = list(b) + [0.0] * (4 - len(b))
    pairs = ["%.6g %.6g" % (a[i], b[i]) for i in range(4)]
    if radius is None:
        radius = covalent_radii.table(symbol).radius()
    if weight is None:
        weight = tiny_pse.table(symbol).weight()
    return "SFAC %s %s =\n    %s =\n    %.6g %.6g %.6g %.6g %.4g %.6g" % (
        element, " ".join(pairs[:2]), " ".join(pairs[2:]), c * scale, fp, fdp, mu, radius, weight)


def rewrite(res, long_lines=None, short_disp=None):
    """The .res with its SFAC line replaced: with `long_lines` (one per element, in SFAC order), or, for the short form to
    compare with, with a DISP line per element of `short_disp` before UNIT."""
    out = []
    for line in res.splitlines():
        if line.startswith("SFAC ") and long_lines is not None:
            out.extend(long_lines)
            continue
        if line.startswith("UNIT ") and short_disp is not None:
            out.extend("DISP %s %.6g %.6g %.6g" % (element, *values) for element, values in short_disp.items())
        out.append(line)
    return "\n".join(out) + "\n"


def elements(res):
    """The element names of the SFAC line of a .res with the short form."""
    return next(line for line in res.splitlines() if line.startswith("SFAC ")).split()[1:]


def electron_extinction_input(cycles, start=1000):
    """(a .res of 2244034 without its hydrogen atoms at the wavelength of electrons with EXTI `start`, the .hkl): the
    column of EXTI is below the floor of D-50 there.  (The factors are those of X-rays: the data are X-ray data.)"""
    res, hkl = cod("2244034")
    zero = {name: (0, 0, 0.1) for name in elements(res)}
    out, skip = [], False
    for line in rewrite(res, short_disp=zero).split("\nHKLF")[0].splitlines():
        if skip or re.match(r"H\d|AFIX|HTAB|EQIV|ACTA", line):
            skip = line.endswith("=")
            continue
        out.append(line)
    text = "\n".join(out) + "\nHKLF 4\nEND\n"
    text = re.sub(r"(?m)^CELL +\S+", "CELL 0.019687", text)
    text = re.sub(r"(?m)^L\.S\..*$", "L.S. %d" % cycles, text)
    return re.sub(r"(?m)^WGHT .*$", "WGHT 0.1\nEXTI %g" % start, text), hkl


def both_forms(cod_id="2022811"):
    """(the .res of `cod_id` with DISP lines, the same with long SFAC lines of the same numbers, the .hkl)."""
    res, hkl = cod(cod_id)
    names = elements(res)
    disp = {name: DISPERSION[name.upper()] for name in names}
    # the radius of the HTAB search of the short form for Cl (geometry_listing.HTAB_RADII; cctbx has 1.02)
    lines = [long_line(name, *disp[name], radius={"CL": 0.99}.get(name.upper())) for name in names]
    return rewrite(res, short_disp=disp), rewrite(res, long_lines=lines), hkl
