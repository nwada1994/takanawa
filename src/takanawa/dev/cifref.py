"""Read a SHELXL-produced CIF: the embedded .res/.hkl and the reference values.

SHELXL (2014 and later, with ACTA) embeds the final .res and the .hkl it was
given as the text fields `_shelx_res_file` and `_shelx_hkl_file`.  The numbers
SHELXL reported for that refinement (R1, wR2, GooF, coordinates, ...) sit in
the same data block, so one CIF is a self-contained regression case.
"""

from __future__ import annotations

import re
from dataclasses import dataclass, field
from pathlib import Path

import iotbx.cif

_NUMBER_WITH_SU = re.compile(
    r"^([-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?)(?:\((\d+)\))?$")


def parse_number(text):
    """'0.1234(5)' -> (0.1234, 0.0005); '?' or '.' -> (None, None)."""
    if text is None:
        return None, None
    text = text.strip()
    if text in ("?", "."):
        return None, None
    m = _NUMBER_WITH_SU.match(text)
    if m is None:
        raise ValueError("not a CIF number: %r" % text)
    value_text, su_text = m.groups()
    value = float(value_text)
    if su_text is None:
        return value, None
    mantissa = value_text.lower().split("e")[0]
    decimals = len(mantissa.split(".")[1]) if "." in mantissa else 0
    exponent = int(value_text.lower().split("e")[1]) if "e" in value_text.lower() else 0
    return value, int(su_text) * 10.0 ** (exponent - decimals)


@dataclass
class AtomSite:
    label: str
    type_symbol: str | None
    site: tuple[float, float, float]
    site_su: tuple[float | None, float | None, float | None]
    u_iso_or_equiv: float | None
    u_su: float | None
    adp_type: str | None
    occupancy: float | None
    occupancy_su: float | None
    calc_flag: str | None
    disorder_assembly: str | None
    disorder_group: str | None

    @property
    def is_hydrogen(self):
        return (self.type_symbol or "").upper() in ("H", "D")


@dataclass
class Reference:
    """The values SHELXL reported, as written in the CIF."""
    r1_gt: float | None = None
    r1_all: float | None = None
    wr2_ref: float | None = None
    wr2_gt: float | None = None
    goof: float | None = None
    restrained_goof: float | None = None
    n_reflections: int | None = None
    n_reflections_gt: int | None = None
    n_parameters: int | None = None
    n_restraints: int | None = None
    shift_su_max: float | None = None
    flack: float | None = None
    weighting_details: str | None = None
    temperature_k: float | None = None
    wavelength: float | None = None
    space_group: str | None = None
    atoms: dict[str, AtomSite] = field(default_factory=dict)
    # f', f'' per element from _atom_type (what SHELXL used, DISP or built-in)
    dispersion: dict[str, tuple[float, float]] = field(default_factory=dict)
    # number of decimals each value was written with, e.g. {'goof': 3}
    decimals: dict[str, int] = field(default_factory=dict)


@dataclass
class Deposit:
    """One data block of a SHELXL CIF that carries an embedded .res/.hkl."""
    source: Path
    block_name: str
    ccdc_number: str | None
    res_text: str
    hkl_text: str | None
    fab_text: str | None
    reference: Reference

    @property
    def name(self):
        if self.ccdc_number:
            return "ccdc%s" % self.ccdc_number
        return self.block_name


def _value(block, key):
    v = block.get(key)
    if v is None:
        return None
    return str(v)


def _float(block, key):
    return parse_number(_value(block, key))[0]


def _int(block, key):
    v = _float(block, key)
    return None if v is None else int(round(v))


def _text_field(block, key):
    v = _value(block, key)
    if v is None or v in ("?", "."):
        return None
    # CIFs from the CCDC may have CRLF line endings, which iotbx keeps.
    v = v.replace("\r\n", "\n").replace("\r", "\n")
    # CIF 1.1 text fields start with a newline after the opening semicolon;
    # iotbx keeps it.  Strip a single leading newline only, so column-sensitive
    # HKLF lines are left untouched.
    if v.startswith("\n"):
        v = v[1:]
    return v


def _atom_sites(block):
    loop = block.get_loop("_atom_site")
    if loop is None:
        return {}
    n = loop.n_rows()
    def column(name):
        col = loop.get("_atom_site_" + name)
        return [str(x) for x in col] if col is not None else [None] * n
    labels = column("label")
    types = column("type_symbol")
    xs, ys, zs = column("fract_x"), column("fract_y"), column("fract_z")
    us = column("U_iso_or_equiv")
    adp = column("adp_type")
    occ = column("occupancy")
    calc = column("calc_flag")
    assembly = column("disorder_assembly")
    group = column("disorder_group")
    atoms = {}
    for i in range(n):
        x, sx = parse_number(xs[i])
        y, sy = parse_number(ys[i])
        z, sz = parse_number(zs[i])
        u, su = parse_number(us[i])
        o, so = parse_number(occ[i])
        atoms[labels[i]] = AtomSite(
            label=labels[i], type_symbol=types[i],
            site=(x, y, z), site_su=(sx, sy, sz),
            u_iso_or_equiv=u, u_su=su, adp_type=adp[i],
            occupancy=o, occupancy_su=so, calc_flag=calc[i],
            disorder_assembly=assembly[i], disorder_group=group[i])
    return atoms


def _dispersion(block):
    loop = block.get_loop("_atom_type")
    if loop is None:
        return {}
    symbols = loop.get("_atom_type_symbol")
    real = loop.get("_atom_type_scat_dispersion_real")
    imag = loop.get("_atom_type_scat_dispersion_imag")
    if symbols is None or real is None or imag is None:
        return {}
    result = {}
    for sym, fp, fdp in zip(symbols, real, imag):
        fp, fdp = parse_number(str(fp))[0], parse_number(str(fdp))[0]
        if fp is not None and fdp is not None:
            result[str(sym)] = (fp, fdp)
    return result


def _decimals(text):
    if text is None:
        return None
    mantissa = text.strip().split("(")[0].lower().split("e")[0]
    return len(mantissa.split(".")[1]) if "." in mantissa else 0


_STATISTICS = {
    "r1_gt": "_refine_ls_R_factor_gt",
    "r1_all": "_refine_ls_R_factor_all",
    "wr2_ref": "_refine_ls_wR_factor_ref",
    "wr2_gt": "_refine_ls_wR_factor_gt",
    "goof": "_refine_ls_goodness_of_fit_ref",
    "restrained_goof": "_refine_ls_restrained_S_all",
}


def _reference(block):
    t = _float(block, "_diffrn_ambient_temperature")
    decimals = {name: _decimals(_value(block, key))
                for name, key in _STATISTICS.items()}
    return Reference(
        r1_gt=_float(block, "_refine_ls_R_factor_gt"),
        r1_all=_float(block, "_refine_ls_R_factor_all"),
        wr2_ref=_float(block, "_refine_ls_wR_factor_ref"),
        wr2_gt=_float(block, "_refine_ls_wR_factor_gt"),
        goof=_float(block, "_refine_ls_goodness_of_fit_ref"),
        restrained_goof=_float(block, "_refine_ls_restrained_S_all"),
        n_reflections=_int(block, "_refine_ls_number_reflns"),
        n_reflections_gt=_int(block, "_reflns_number_gt"),
        n_parameters=_int(block, "_refine_ls_number_parameters"),
        n_restraints=_int(block, "_refine_ls_number_restraints"),
        shift_su_max=_float(block, "_refine_ls_shift/su_max"),
        flack=_float(block, "_refine_ls_abs_structure_Flack"),
        weighting_details=_value(block, "_refine_ls_weighting_details"),
        temperature_k=t,
        wavelength=_float(block, "_diffrn_radiation_wavelength"),
        space_group=_value(block, "_space_group_name_H-M_alt"),
        atoms=_atom_sites(block),
        dispersion=_dispersion(block),
        decimals={k: v for k, v in decimals.items() if v is not None})


def _ccdc_number(block):
    v = _value(block, "_database_code_depnum_ccdc_archive")
    if not v:
        return None
    m = re.search(r"(\d{5,})", v)
    return m.group(1) if m else None


def read_deposits(path):
    """All data blocks in `path` that embed a SHELXL .res file."""
    path = Path(path)
    model = iotbx.cif.reader(file_path=str(path), strict=False).model()
    deposits = []
    for block_name, block in model.items():
        res = _text_field(block, "_shelx_res_file")
        if res is None:
            continue
        deposits.append(Deposit(
            source=path,
            block_name=block_name,
            ccdc_number=_ccdc_number(block),
            res_text=res,
            hkl_text=_text_field(block, "_shelx_hkl_file"),
            fab_text=_text_field(block, "_shelx_fab_file"),
            reference=_reference(block)))
    return deposits


def read_deposit(path):
    deposits = read_deposits(path)
    if len(deposits) != 1:
        raise ValueError("%s: expected one data block with _shelx_res_file, found %d"
                                          % (path, len(deposits)))
    return deposits[0]
