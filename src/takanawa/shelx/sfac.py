"""What the entries of SFAC give to the rest of the program (docs/findings/sfac-long.md).

An entry with element names only is what cctbx's tables say of the element.  An entry with coefficients (the long form,
`insfile.SfacLong`) has its own scattering factor, f', f'', mu, covalent radius and atomic weight, and its number of
electrons is the factor at theta = 0, not Z.  Everything else that depends on the element (hydrogen, X-H distances, the
names of the atoms) follows the name.
"""

from __future__ import annotations

from cctbx.eltbx import xray_scattering


def element(label):
    """The element symbol of the name of a long SFAC line (`CL` is `Cl`), or None where the name is not the symbol of an
    element (an ion, `Cval`).  The elements are the chemical ones and D (which SHELXL takes as hydrogen)."""
    # (imported here: only a long SFAC line needs the module, and `import takanawa.job` is not to load it, prefetch.py)
    from cctbx.eltbx import chemical_elements
    if label.upper() != "D" and label.upper() not in chemical_elements.proper_upper_list():
        return None
    return xray_scattering.get_standard_label(label, exact=True, optional=True)


def problems(ins):
    """What takanawa does not do of the long SFAC lines of `ins`, as messages (each once)."""
    out = []
    seen = {}
    for index, label in enumerate(ins.sfac):
        entry = ins.sfac_long.get(index)
        if entry is not None:
            if element(label) is None:
                out.append("takanawa does not support SFAC with scattering factor coefficients for %s, which is not the "
                           "name of an element, yet" % label)
                continue
            if entry.radius <= 0:
                out.append("takanawa does not support SFAC with a covalent radius of 0 or less (%s) yet" % label)
            # (0 or less: with all of a, b, c at 0 the results differ from SHELXL's, and SHELXL's refinement of a line with
            # c = -a1 - ... - a4 is unstable; below 0 are neutron scattering lengths.  A sum that is 0 can be 1e-17 in floats)
            if entry.f000 < 1e-6:
                out.append("takanawa does not support SFAC with a scattering factor of 0 or less at theta = 0 (%s; neutron "
                           "scattering lengths are not supported)" % label)
        key = label.upper()
        if key in seen and (entry is not None or seen[key]):
            out.append("takanawa does not support an element twice in SFAC with scattering factor coefficients (%s) yet"
                       % label)
        seen[key] = seen.get(key, False) or entry is not None
    return list(dict.fromkeys(out))


def electrons(ins, index):
    """The number of electrons SHELXL gives an entry of SFAC (from 0): Z, or the factor at theta = 0 of a long one."""
    entry = ins.sfac_long.get(index)
    if entry is not None:
        return entry.f000
    from ..fcf import atomic_number
    return atomic_number(ins.sfac[index])


def rigu_skips_zz(a, b):
    """RIGU leaves out the zz row of a pair of atoms whose numbers of electrons differ by 8 or more; with the factor at
    theta = 0 of a long SFAC line the limit is 7.5 (seen with SHELXL, docs/findings/sfac-long.md)."""
    return abs(a - b) >= 7.5


def radius(ins, index):
    """The covalent radius of a long SFAC entry (from 0), None for an entry with names only."""
    entry = ins.sfac_long.get(index)
    return None if entry is None else entry.radius


def radii_by_type(ins):
    """{scattering type: covalent radius} of the long SFAC entries, as smtbx's connectivity table takes them."""
    if ins is None:
        return {}
    return {element(entry.label): entry.radius for entry in ins.sfac_long.values() if element(entry.label)}


def gaussians(ins):
    """{scattering type: cctbx gaussian} of the long SFAC entries."""
    return {element(e.label): xray_scattering.gaussian(e.a, e.b, e.c, True) for e in ins.sfac_long.values()
            if element(e.label)}


def dispersion(ins):
    """{scattering type: (f', f'')} of the long SFAC entries (a DISP line goes over them)."""
    return {element(e.label): (e.fp, e.fdp) for e in ins.sfac_long.values() if element(e.label)}
