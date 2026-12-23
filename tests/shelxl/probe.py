"""A small made-up structure with noisy data, for runs against shelxl.

P2(1)/c, Mo K-alpha: five anisotropic atoms, a methyl group riding on C3
(AFIX 137), and a water O disordered over two sites tied to FVAR 2.
"""

from __future__ import annotations

import random

from cctbx import uctbx
from cctbx.array_family import flex

from takanawa.shelx import build

CELL = (10.0, 11.0, 12.0, 90.0, 100.0, 90.0)


def _offset(uc, frac, cart):
    x = uc.orthogonalize(frac)
    return uc.fractionalize(tuple(a + b for a, b in zip(x, cart)))


def ins_text(ls_cycles=8):
    uc = uctbx.unit_cell(CELL)
    c2 = (0.45, 0.35, 0.60)
    c3 = _offset(uc, c2, (1.52, 0.0, 0.0))
    # H3B and H3C in the rotational order shelxl gives them: with the opposite
    # order shelxl and takanawa label the ideal positions differently
    # (spec I-21)
    hs = [_offset(uc, c3, d) for d in ((0.35, 0.9, 0.2), (0.35, -0.3, -0.9), (0.35, -0.6, 0.7))]
    o2a = (0.62, 0.40, 0.10)
    o2b = _offset(uc, o2a, (0.7, 0.0, 0.0))

    def xyz(p):
        return "%.5f %.5f %.5f" % p
    return "\n".join([
        "TITL probe in P2(1)/c",
        "CELL 0.71073 %.4f %.4f %.4f %.3f %.3f %.3f" % CELL,
        "ZERR 4 0.001 0.001 0.001 0 0.01 0",
        "LATT 1",
        "SYMM -X,0.5+Y,0.5-Z",
        "SFAC C H N O CO",
        "DISP $C 0.0033 0.0016 0",
        "DISP $H 0 0 0",
        "DISP $N 0.0061 0.0033 0",
        "DISP $O 0.0106 0.0060 0",
        "DISP $Co 0.3494 0.9721 0",
        "UNIT 12 12 4 8 4",
        "L.S. %d" % ls_cycles,
        "WGHT 0.03 0.5",
        "FVAR 1.0 0.6",
        "CO1 5 0.10000 0.20000 0.30000 11.0 0.020 0.022 0.024 0.002 0.004 0.001",
        "O1 4 0.05000 0.30000 0.40000 11.0 0.030 0.035 0.032 0.003 0.006 -0.002",
        "N1 3 0.30000 0.05000 0.25000 11.0 0.028 0.030 0.031 -0.002 0.005 0.001",
        "C1 1 0.10000 0.20000 0.12000 11.0 0.035 0.030 0.033 0.001 0.007 0.002",
        "C2 1 %s 11.0 0.032 0.034 0.030 0.002 0.006 -0.001" % xyz(c2),
        "C3 1 %s 11.0 0.040 0.045 0.042 0.003 0.008 0.002" % xyz(c3),
        "AFIX 137",
        "H3A 2 %s 11.0 -1.5" % xyz(hs[0]),
        "H3B 2 %s 11.0 -1.5" % xyz(hs[1]),
        "H3C 2 %s 11.0 -1.5" % xyz(hs[2]),
        "AFIX 0",
        "PART 1",
        "O2A 4 %s 21.0 0.05" % xyz(o2a),
        "PART 2",
        "O2B 4 %s -21.0 0.06" % xyz(o2b),
        "PART 0",
        "HKLF 4",
        "END",
        ""])


def hkl_text(ins, d_min=0.8, seed=1):
    """Fo^2 with sigma = 0.03 Fo^2 + 2 and Gaussian noise of that size."""
    xs = build.build(ins).xray_structure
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
    import io
    f = io.StringIO()
    obs.export_as_shelx_hklf(file_object=f, normalise_if_format_overflow=True)
    return f.getvalue()


def npd_ins_text(ls_cycles=10):
    """The probe with a carbon (C9) at the site of the cobalt (CO1), so the data (npd_hkl_text)
    are those of the cobalt: the anisotropic U of C9 goes non-positive definite in the first
    cycle, and the structure does not converge (docs/findings/npd.md)."""
    old = "CO1 5 0.10000 0.20000 0.30000 11.0 0.020 0.022 0.024 0.002 0.004 0.001"
    new = "C9 1 0.10000 0.20000 0.30000 11.0 0.020 0.022 0.024 0.002 0.004 0.001"
    text = ins_text(ls_cycles=ls_cycles)
    assert old in text
    return text.replace(old, new)


def npd_hkl_text():
    """The reflections of the probe as it is (with the cobalt), for npd_ins_text()."""
    return hkl_text(ins_text(ls_cycles=10))


def npd_empty_ins_text(ls_cycles=10):
    """The probe with a carbon (X1) where there is no electron density, (0.8, 0.6, 0.8): its U
    grows cycle after cycle up to the bounds shelxl keeps (docs/findings/npd.md).  The data are
    those of the probe itself (npd_hkl_text)."""
    line = "X1 1 0.80000 0.60000 0.80000 11.0 0.050 0.050 0.050 0 0 0"
    text = ins_text(ls_cycles=ls_cycles)
    assert "PART 1\n" in text
    return text.replace("PART 1\n", line + "\nPART 1\n", 1)


# atoms of npd_axis_ins_text: name, x, y, z, sof, (U11, U22, U33, U23, U13, U12).  SP1 to SP5 lie on
# the 2-fold axis (x = z = 0), where U12 = U23 = 0; GP1 and GP2 are in general positions.
_AXIS_ATOMS = [
    ("C1", 0.31, 0.17, 0.22, 11.0, (0.026, 0.022, 0.027, 0.0, 0.003, -0.003)),
    ("C2", 0.12, 0.38, 0.44, 11.0, (0.022, 0.024, 0.028, 0.003, -0.002, -0.002)),
    ("C3", 0.27, 0.09, 0.41, 11.0, (0.025, 0.025, 0.025, -0.005, -0.001, 0.0)),
    ("C4", 0.44, 0.33, 0.15, 11.0, (0.021, 0.024, 0.029, 0.002, 0.002, 0.0)),
    ("C5", 0.18, 0.46, 0.07, 11.0, (0.024, 0.022, 0.029, 0.002, -0.0005, 0.003)),
    # U beyond what is physical, and what shelxl makes of it in one cycle
    ("SP1", 0.0, 0.31, 0.0, 10.5, (0.5, 0.5, 0.5, 0.0, 1.0, 0.0)),        # principal value -0.5
    ("SP2", 0.0, 0.41, 0.0, 10.5, (0.5, 0.5, 0.5, 0.0, 3.0, 0.0)),        # U13 beyond 2.0
    ("SP3", 0.0, 0.51, 0.0, 10.5, (0.5, 0.5, 0.5, 0.0, -0.7, 0.0)),       # U13 below -0.4
    ("SP4", 0.0, 0.61, 0.0, 10.5, (-0.3, -0.3, -0.3, 0.0, 0.0, 0.0)),     # all negative
    ("SP5", 0.0, 0.71, 0.0, 10.5, (0.3, 0.2, 0.1, 0.0, 0.05, 0.0)),       # nothing to do
    ("GP1", 0.21, 0.31, 0.11, 11.0, (0.5, 0.5, 0.5, 0.0, 1.0, 0.0)),
    ("GP2", 0.22, 0.41, 0.12, 11.0, (-0.3, -0.3, -0.3, 0.0, 0.0, 0.0)),
]
AXIS_NPD_ATOMS = ("SP1", "SP2", "SP4", "GP1", "GP2")


def npd_axis_ins_text(ls_cycles=1, physical=False):
    """P2 (the 2-fold axis along b) with atoms on the axis whose U is not positive definite, or
    beyond the bounds shelxl keeps, and the same in general positions.  The shifts are switched off
    (DAMP with a limit of 1e-9 times the standard uncertainty) so that one cycle shows what shelxl
    does to the U alone.  physical=True gives the same atoms with a positive U, for the data."""
    lines = ["TITL axis", "CELL 0.71073 10.0 11.0 12.0 90.0 90.0 90.0", "ZERR 2 0.001 0.001 0.001 0 0 0",
             "LATT 1", "SYMM -X,Y,-Z", "SFAC C", "UNIT 8", "L.S. %d" % ls_cycles,
             "DAMP 0.0005 0.000000001", "WGHT 0.1", "FVAR 1.0"]
    for name, x, y, z, sof, u in _AXIS_ATOMS:
        if physical and name[:2] in ("SP", "GP"):
            u = (0.03, 0.025, 0.02, 0.0, 0.0, 0.0)
        lines.append("%s 1 %.5f %.5f %.5f %.1f %.5f %.5f =" % (name, x, y, z, sof, u[0], u[1]))
        lines.append(" %.5f %.5f %.5f %.5f" % (u[2], u[3], u[4], u[5]))
    lines += ["HKLF 4", "END", ""]
    return "\n".join(lines)


def npd_axis_hkl_text():
    from takanawa.dev.dmin import without_the_edge
    return hkl_text(npd_axis_ins_text(physical=True), d_min=without_the_edge(0.8), seed=5)


# --- an isotropic U below zero in the input, and a riding U that follows a parent with a
# negative principal value (docs/findings/npd.md).  P2 as npd_axis_ins_text (the 2-fold axis
# along b), five ordinary carbons, one atom or two more.

def _npd_head(title, ls_cycles):
    return ["TITL %s" % title, "CELL 0.71073 10.0 11.0 12.0 90.0 90.0 90.0",
            "ZERR 2 0.001 0.001 0.001 0 0 0", "LATT 1", "SYMM -X,Y,-Z", "SFAC C", "DISP $C 0 0 0",
            "UNIT 12", "L.S. %d" % ls_cycles, "DAMP 0.0005 0.000000001", "WGHT 0.1", "FVAR 1.0"]


def _npd_carbons():
    lines = []
    for name, x, y, z, sof, u in _AXIS_ATOMS[:5]:
        lines.append("%s 1 %.5f %.5f %.5f %.1f %.5f %.5f =" % (name, x, y, z, sof, u[0], u[1]))
        lines.append(" %.5f %.5f %.5f %.5f" % (u[2], u[3], u[4], u[5]))
    return lines


# the three isotropic atoms of npd_iso_ins_text: a general position, the 2-fold axis, and a U
# that is fixed (10 + p is the fixed value p)
ISO_ATOMS = (("C6", "0.33000 0.27000 0.18000 11.0", None),
             ("C7", "0.00000 0.45000 0.00000 10.5", None),
             ("C8", "0.61000 0.15000 0.33000 11.0", "fixed"))
ISO_NPD_ATOMS = ("C6", "C7", "C8")


def npd_iso_ins_text(ls_cycles=1, u=-0.45, physical=False):
    """npd_axis_ins_text's cell with three isotropic atoms of U = u (C6 in a general position, C7
    on the axis, C8 with U fixed at u), shifts switched off.  physical=True gives them U = 0.03,
    for the data."""
    lines = _npd_head("negative isotropic U", ls_cycles) + _npd_carbons()
    for name, site, kind in ISO_ATOMS:
        value = 0.03 if physical else u
        lines.append("%s 1 %s %.5f" % (name, site, value + 10.0 if kind == "fixed" else value))
    return "\n".join(lines + ["HKLF 4", "END", ""])


def npd_iso_hkl_text(d_min=0.4):
    """Data to d = 0.4 A: exp(2 pi^2 0.45 / d^2) has an exponent of 55 there, past the limit of 50 in
    smtbx's Debye-Waller factor."""
    from takanawa.dev.dmin import without_the_edge
    return hkl_text(npd_iso_ins_text(physical=True), d_min=without_the_edge(d_min), seed=3)


def npd_high_resolution_ins_text(aniso=False, ls_cycles=1, physical=False):
    """Sparse d_min=0.1 A probe: the stored -0.001 floor still needs a cut.

    Tiny shifts isolate the post-cycle bounds from the refinement trajectory.
    The wavelength also permits d=0.1 A within the physical diffraction sphere.
    """
    u = .0003 if physical else -.003
    tensor = " ".join(map(str, (u, u, u, 0, 0, 0))) if aniso else str(u)
    return "\n".join([
        "TITL high resolution negative U", "CELL 0.1 10 11 12 90 90 90",
        "ZERR 1 .001 .001 .001 0 0 0",
        "LATT -1", "SFAC C", "DISP C 0 0 0", "UNIT 2",
        "L.S. %d" % ls_cycles, "DAMP 0.0005 0.000000001", "WGHT 0.1",
        "FVAR 0.9", "C1 1 .21 .31 .11 11 " + tensor,
        "C2 1 .12 .27 .38 11 .0003", "LIST 4", "HKLF 4", "END", ""])


def npd_high_resolution_hkl_text():
    from cctbx import miller
    import io
    xs = build.build(npd_high_resolution_ins_text(physical=True)).xray_structure
    indices = [(h, k, l) for h in range(1, 5) for k in range(1, 5) for l in range(1, 5)]
    indices += [(100, 0, 0), (0, 110, 0), (0, 0, 120), (80, 66, 0)]
    ms = miller.set(xs.crystal_symmetry(), flex.miller_index(indices), True)
    obs = ms.structure_factors_from_scatterers(xs, algorithm="direct").f_calc().as_intensity_array()
    obs = obs.customized_copy(sigmas=flex.double(obs.size(), 2.))
    stream = io.StringIO()
    obs.export_as_shelx_hklf(file_object=stream, normalise_if_format_overflow=True)
    return stream.getvalue()


def npd_riding_ins_text(ls_cycles=0, parent=(0.1, 0.1, -0.15, 0.0, 0.0, 0.0), child="-1.2",
                        on_axis=False, parent_sof=None):
    """npd_axis_ins_text's cell with a parent atom P1 whose principal value is negative but whose
    Ueq is not (so shelxl does not stop), and a carbon C6 whose U is `child`: the code -1.2 (1.2
    times the Ueq of P1), or a fixed value (10 + p).  The parent is on the 2-fold axis when
    on_axis.  parent_sof (the text of the sof of P1; 10.5 on the axis, else 11.0) is for a parent
    that hardly scatters, so that the cut of its exponent does not matter.  Shifts switched off."""
    site = "0.00000 0.31000 0.00000 10.5" if on_axis else "0.21000 0.31000 0.11000 11.0"
    if parent_sof is not None:
        site = site.rsplit(" ", 1)[0] + " " + parent_sof
    lines = _npd_head("riding U", ls_cycles) + _npd_carbons()
    lines.append("P1 1 %s %.5f %.5f =" % (site, parent[0], parent[1]))
    lines.append(" %.5f %.5f %.5f %.5f" % tuple(parent[2:]))
    lines.append("C6 1 0.33000 0.27000 0.18000 11.0 %s" % child)
    return "\n".join(lines + ["HKLF 4", "END", ""])


def npd_riding_hkl_text(d_min=0.7):
    return hkl_text(npd_riding_ins_text(parent=(0.03, 0.025, 0.02, 0.0, 0.0, 0.0), child="0.03"),
                    d_min=d_min, seed=3)
