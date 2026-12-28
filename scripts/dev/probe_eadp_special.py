"""Observe SHELXL on EADP and EXYZ for atoms on special positions (issue #11).

    PYTHONPATH=src:scripts/dev env/bin/python scripts/dev/probe_eadp_special.py <group> [case ...]

Every run is one shelxl at a time (takanawa.dev.shelxl.run takes a lock file), -t1, a 2g VM.
The inputs have one cycle with the shifts scaled to nothing (DAMP), so the .res shows the
values SHELXL starts from; `*_ls` groups converge.  Inputs, outputs and a one-screen summary
go to out/eadp-special/obs/<group>/<case>/ (not in git).  Only the files SHELXL writes are
read.
"""

from __future__ import annotations

import os
import re
import sys
from pathlib import Path

for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ[key] = "1"

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts" / "dev"))

import eadp_special_synth as S      # noqa: E402
from takanawa.dev import shelxl     # noqa: E402

OUT = ROOT / "out" / "eadp-special" / "obs"
TINY = "0.7 0.000000001"
A = S.Atom

# the atoms of the cases.  Pmmm: m_x (0,y,z) U12=U13=0; m_y (x,0,z) U12=U23=0; m_z (x,y,0)
# U13=U23=0; 2x (x,0,0) U12=U13=0; mm2z (0,0,z) all three off-diagonals 0
MX = A("C1", "C", (0.0, 0.21, 0.33))
MY = A("C2", "C", (0.27, 0.0, 0.41))
GEN = A("C3", "C", (0.31, 0.19, 0.13))
MX2 = A("C4", "C", (0.0, 0.37, 0.18))
MZ = A("C5", "C", (0.16, 0.33, 0.0))
TX = A("C6", "C", (0.18, 0.0, 0.5))
MM = A("C7", "C", (0.5, 0.5, 0.29))
INV = A("C8", "C", (0.5, 0.0, 0.0))     # mmm in Pmmm
GEN2 = A("C9", "C", (0.12, 0.41, 0.36))


def case(cell, atoms, instructions, seed=1, damp=TINY, ls=1, more=3, fvar="1.0", data_atoms=None, exti=0.0, **kw):
    text = S.ins(cell, atoms, instructions=instructions, ls=ls, damp=damp, more=more, seed=seed,
                 fvar=fvar, **kw)
    hkl = S.data(cell, data_atoms or atoms, seed=seed, fvar_values=[float(v) for v in fvar.split()], exti=exti)
    return text, hkl


def cases_pmmm():
    out = {
        "none": case("pmmm", [MX, MY, GEN], []),
        "mx_my": case("pmmm", [MX, MY, GEN], ["EADP C1 C2"]),
        "mx_my_rev_cmd": case("pmmm", [MX, MY, GEN], ["EADP C2 C1"]),
        "my_mx": case("pmmm", [MY, MX, GEN], ["EADP C1 C2"]),
        "gen_mx": case("pmmm", [GEN, MX, MY], ["EADP C3 C1"]),
        "mx_gen": case("pmmm", [MX, GEN, MY], ["EADP C1 C3"]),
        "mx_mx": case("pmmm", [MX, MX2, GEN], ["EADP C1 C4"]),
        "mx_mz": case("pmmm", [MX, MZ, GEN], ["EADP C1 C5"]),
        "mz_mx": case("pmmm", [MZ, MX, GEN], ["EADP C5 C1"]),
        "mm_mx": case("pmmm", [MM, MX, GEN], ["EADP C7 C1"]),
        "mx_mm": case("pmmm", [MX, MM, GEN], ["EADP C1 C7"]),
        "gen_mm": case("pmmm", [GEN, MM, GEN2], ["EADP C3 C7"]),
        "inv_gen": case("pmmm", [INV, GEN, GEN2], ["EADP C8 C3"]),
        "gen_inv": case("pmmm", [GEN, INV, GEN2], ["EADP C3 C8"]),
        "tx_my": case("pmmm", [TX, MY, GEN], ["EADP C6 C2"]),
        "three": case("pmmm", [MX, MY, GEN], ["EADP C1 C2 C3"]),
        "three_rev": case("pmmm", [GEN, MY, MX], ["EADP C1 C2 C3"]),
        "two_groups": case("pmmm", [MX, MY, GEN, MZ, GEN2], ["EADP C1 C3", "EADP C2 C9"]),
    }
    return out


def cases_high():
    """3-, 4- and 6-fold axes, cubic sites, hexagonal mirrors."""
    X3M = A("C1", "C", (0.21, 0.21, 0.21))          # Pm-3m (x,x,x) 3m
    X4M = A("C2", "C", (0.31, 0.0, 0.0))            # Pm-3m (x,0,0) 4mm
    MXXZ = A("C3", "C", (0.33, 0.33, 0.13))         # Pm-3m (x,x,z) m
    CGEN = A("C4", "C", (0.41, 0.23, 0.11))
    T3 = A("C1", "C", (1.0 / 3, 2.0 / 3, 0.23))     # P-3m1 3m
    HM = A("C2", "C", (0.17, 0.34, 0.31))           # P-3m1 mirror (x,2x,z)
    HGEN = A("C3", "C", (0.11, 0.37, 0.14))
    O = A("C4", "C", (0.0, 0.0, 0.27))              # P-3m1 3m at the origin axis
    P6 = A("C1", "C", (0.0, 0.0, 0.21))             # P6mmm 6mm
    P3 = A("C2", "C", (1.0 / 3, 2.0 / 3, 0.17))     # P6mmm 3m
    P2M = A("C3", "C", (0.19, 0.38, 0.0))           # P6mmm (x,2x,0) mm2
    PGEN = A("C4", "C", (0.13, 0.41, 0.22))
    Q4 = A("C1", "C", (0.0, 0.0, 0.19))             # P4/mmm 4mm
    Q2 = A("C2", "C", (0.23, 0.23, 0.31))           # P4/mmm mirror (x,x,z)
    Q3 = A("C3", "C", (0.27, 0.0, 0.11))            # P4/mmm mirror (x,0,z)
    QGEN = A("C4", "C", (0.33, 0.14, 0.37))
    return {
        "c_3m_4m": case("pm-3m", [X3M, X4M, CGEN], ["EADP C1 C2"]),
        "c_4m_3m": case("pm-3m", [X4M, X3M, CGEN], ["EADP C2 C1"]),
        "c_3m_gen": case("pm-3m", [X3M, CGEN, X4M], ["EADP C1 C4"]),
        "c_gen_3m": case("pm-3m", [CGEN, X3M, X4M], ["EADP C4 C1"]),
        "c_m_gen": case("pm-3m", [MXXZ, CGEN, X4M], ["EADP C3 C4"]),
        "c_gen_m": case("pm-3m", [CGEN, MXXZ, X4M], ["EADP C4 C3"]),
        "h_3_m": case("p-3m1", [T3, HM, HGEN], ["EADP C1 C2"]),
        "h_m_3": case("p-3m1", [HM, T3, HGEN], ["EADP C2 C1"]),
        "h_3_3": case("p-3m1", [T3, O, HGEN], ["EADP C1 C4"]),
        "h_gen_3": case("p-3m1", [HGEN, T3, HM], ["EADP C3 C1"]),
        "h_6_3": case("p6mmm", [P6, P3, PGEN], ["EADP C1 C2"]),
        "h_3_6": case("p6mmm", [P3, P6, PGEN], ["EADP C2 C1"]),
        "h_mm2_gen": case("p6mmm", [P2M, PGEN, P6], ["EADP C3 C4"]),
        "h_gen_mm2": case("p6mmm", [PGEN, P2M, P6], ["EADP C4 C3"]),
        "t_4_m": case("p4mmm", [Q4, Q2, QGEN], ["EADP C1 C2"]),
        "t_m_4": case("p4mmm", [Q2, Q4, QGEN], ["EADP C2 C1"]),
        "t_m_m": case("p4mmm", [Q2, Q3, QGEN], ["EADP C2 C3"]),
        "t_gen_4": case("p4mmm", [QGEN, Q4, Q2], ["EADP C4 C1"]),
    }


def cases_iso():
    iso = lambda a, v: A(a.name, a.element, a.xyz, u=v)
    return {
        "i_mx_my": case("pmmm", [iso(MX, 0.031), iso(MY, 0.040), iso(GEN, 0.035)], ["EADP C1 C2"]),
        "i_gen_mm": case("pmmm", [iso(GEN, 0.031), iso(MM, 0.040), iso(GEN2, 0.035)], ["EADP C3 C7"]),
        "i_inv_gen": case("pmmm", [iso(INV, 0.031), iso(GEN, 0.040), iso(GEN2, 0.035)], ["EADP C8 C3"]),
    }


def cases_exyz():
    """EXYZ with and without EADP; (element N for the second atom of a site)."""
    n = lambda a, name="N9": A(name, "N", a.xyz, sof=a.sof, u=a.u)
    MX_N = A("N9", "N", MX.xyz)
    MM_N = A("N9", "N", MM.xyz)
    INV_N = A("N9", "N", INV.xyz)
    mx = A("C1", "C", MX.xyz, sof="10.25")
    mxn = A("N9", "N", MX.xyz, sof="10.25")
    return {
        "same_mx": case("pmmm", [mx, mxn, GEN], ["EXYZ C1 N9", "EADP C1 N9"]),
        "same_mx_exyz_only": case("pmmm", [mx, mxn, GEN], ["EXYZ C1 N9"]),
        "same_mm": case("pmmm", [A("C7", "C", MM.xyz, sof="10.125"), A("N9", "N", MM.xyz, sof="10.125"), GEN],
                        ["EXYZ C7 N9", "EADP C7 N9"]),
        "gen_mx": case("pmmm", [GEN, MX_N, GEN2], ["EXYZ C3 N9", "EADP C3 N9"]),
        "mx_gen": case("pmmm", [MX, A("N9", "N", GEN.xyz), GEN2], ["EXYZ C1 N9", "EADP C1 N9"]),
        "mx_my": case("pmmm", [MX, A("N9", "N", MY.xyz), GEN], ["EXYZ C1 N9", "EADP C1 N9"]),
        "gen_mx_noeadp": case("pmmm", [GEN, MX_N, GEN2], ["EXYZ C3 N9"]),
        "mx_my_noeadp": case("pmmm", [MX, A("N9", "N", MY.xyz), GEN], ["EXYZ C1 N9"]),
        "mm_mx": case("pmmm", [MM, A("N9", "N", MX.xyz), GEN], ["EXYZ C7 N9", "EADP C7 N9"]),
        "mx_mm": case("pmmm", [MX, A("N9", "N", MM.xyz), GEN], ["EXYZ C1 N9", "EADP C1 N9"]),
    }


def cases_iso_all():
    iso = lambda a, v: A(a.name, a.element, a.xyz, u=v)
    return {
        "i_mm_mx": case("pmmm", [iso(MM, 0.031), iso(MX, 0.040), iso(GEN, 0.035)], ["EADP C7 C1"]),
        "i_mx_gen": case("pmmm", [iso(MX, 0.031), iso(GEN, 0.040), iso(GEN2, 0.035)], ["EADP C1 C3"]),
        "i_three": case("pmmm", [iso(INV, 0.031), iso(GEN, 0.040), iso(MX, 0.035)], ["EADP C8 C3 C1"]),
    }


def cases_coded():
    """Coded U (fixed, free variables) on the first atom of a group with a special follower."""
    fix = lambda a, **codes: A(a.name, a.element, a.xyz, u=a.u, codes=codes)
    # every value fixed: nothing of the group's U is refined
    allu = (0.03, 0.035, 0.04, 0.004, 0.005, 0.006)         # U11 U22 U33 U23 U13 U12
    allfixed = A("C3", "C", GEN.xyz, u=allu,
                 codes={k: "%g" % (10 + v) for k, v in zip(("u11", "u22", "u33", "u23", "u13", "u12"), allu)})
    return {
        "gen_allfixed_mx": case("pmmm", [allfixed, MX, GEN2], ["EADP C3 C1"]),
        "gen_fixed_mx": case("pmmm", [fix(GEN, u11="10.03"), MX, GEN2], ["EADP C3 C1"]),
        "gen_fixed12_mx": case("pmmm", [fix(GEN, u12="10.005"), MX, GEN2], ["EADP C3 C1"]),
        "gen_fvar_mx": case("pmmm", [fix(GEN, u11="21.0"), MX, GEN2], ["EADP C3 C1"], fvar="1.0 0.035"),
        "gen_fvar12_mx": case("pmmm", [fix(GEN, u12="20.5"), MX, GEN2], ["EADP C3 C1"], fvar="1.0 0.01"),
        "gen_mx_fixed_follower": case("pmmm", [GEN, fix(MX, u11="10.03"), GEN2], ["EADP C3 C1"]),
        "gen_mx_fvar_follower": case("pmmm", [GEN, fix(MX, u11="21.0"), GEN2], ["EADP C3 C1"], fvar="1.0 0.035"),
        "mx_fvar_gen": case("pmmm", [fix(MX, u11="21.0"), GEN, GEN2], ["EADP C1 C3"], fvar="1.0 0.035"),
        "mx_fixed_gen": case("pmmm", [fix(MX, u11="10.03"), GEN, GEN2], ["EADP C1 C3"]),
        "mx_iso_fvar_gen": case("pmmm", [A("C1", "C", MX.xyz, u=0.03, codes={"u": "21.0"}),
                                         A("C3", "C", GEN.xyz, u=0.04)], ["EADP C1 C3"], fvar="1.0 0.035"),
        "gen_iso_fvar_mx": case("pmmm", [A("C3", "C", GEN.xyz, u=0.03, codes={"u": "21.0"}),
                                         A("C1", "C", MX.xyz, u=0.04)], ["EADP C3 C1"], fvar="1.0 0.035"),
    }


def cases_occ():
    """Mixed sites with a free occupancy on a special position, PART."""
    mxa = A("C1", "C", MX.xyz, sof="20.5")
    mxb = A("N9", "N", MX.xyz, sof="-20.5")
    gena = A("C3", "C", GEN.xyz, sof="21")
    mxp1 = A("C1", "C", MX.xyz, sof="20.5", part=1)
    mxp2 = A("N9", "N", (0.0, 0.215, 0.335), sof="-20.5", part=2)
    gp1 = A("C3", "C", GEN.xyz, sof="21", part=1)
    gp2 = A("C9", "C", (0.33, 0.20, 0.15), sof="-21", part=2)
    return {
        "mixed_mx": case("pmmm", [mxa, mxb, GEN], ["EXYZ C1 N9", "EADP C1 N9"], fvar="1.0 0.6"),
        "part_mx": case("pmmm", [mxp1, mxp2, GEN], ["EADP C1 N9"], fvar="1.0 0.6"),
        "part_gen_mx": case("pmmm", [gp1, A("C9", "C", (0.0, 0.35, 0.15), sof="-20.5", part=2), MZ],
                            ["EADP C3 C9"], fvar="1.0 0.6"),
        "occ_fvar": case("pmmm", [A("C1", "C", MX.xyz, sof="20.5"), A("C3", "C", GEN.xyz, sof="-21"), GEN2],
                         ["EADP C1 C3"], fvar="1.0 0.6"),
    }


def cases_sof():
    """The occupancy of an EXYZ follower written as 11 on (or off) a special position."""
    mx11 = A("C1", "C", MX.xyz, sof="11")
    n11 = A("N9", "N", MX.xyz, sof="11")
    return {
        "same_mx_11": case("pmmm", [mx11, n11, GEN], ["EXYZ C1 N9", "EADP C1 N9"]),
        "gen_mx_11": case("pmmm", [GEN, n11, GEN2], ["EXYZ C3 N9", "EADP C3 N9"]),
        "mx_gen_105": case("pmmm", [MX, A("N9", "N", GEN.xyz, sof="10.5"), GEN2], ["EXYZ C1 N9", "EADP C1 N9"]),
    }


def cases_combined():
    """EADP with restraints, HKLF 5, TWIN, CGLS; a C 2/c chain with an atom on the two-fold axis."""
    T = A("C1", "C", (0.0, 0.20, 0.25))            # two-fold
    B = A("C2", "C", (0.095, 0.27, 0.27))
    C = A("C3", "C", (0.11, 0.43, 0.30))
    D = A("C4", "C", (0.21, 0.48, 0.36))
    I = A("C5", "C", (0.25, 0.25, 0.0))             # inversion centre
    # ISOR on a special atom is verified on a mirror normal to b (x,-y,z), so these use C2 (MY)
    mx = lambda extra, **kw: case("pmmm", [GEN, MY, GEN2], ["EADP C3 C2", *extra], **kw)
    mxl = lambda extra, **kw: case("pmmm", [MY, GEN, GEN2], ["EADP C2 C3", *extra], **kw)
    chain = lambda atoms, extra, **kw: case("c2c", atoms, extra, **kw)
    return {
        "isor_my_follower": mx(["ISOR 0.01 C2"]),
        "isor_my_leader": mxl(["ISOR 0.01 C2"]),
        "isor_gen_of_special": mxl(["ISOR 0.01 C3"]),
        "isor_all": mx(["ISOR 0.01 C3 C2 C9"]),
        "c_plain_simu": chain([B, T, C, D], ["SIMU C1 C2 C3 C4"]),
        "c_eadp_simu": chain([B, T, C, D], ["EADP C2 C1", "SIMU C1 C2 C3 C4"]),
        "c_eadp_simu_lead": chain([T, B, C, D], ["EADP C1 C3", "SIMU C1 C2 C3 C4"]),
        "c_eadp_delu": chain([B, T, C, D], ["EADP C2 C1", "DELU C1 C2"]),
        "c_eadp_delu_lead": chain([T, B, C, D], ["EADP C1 C3", "DELU C1 C2"]),
        "c_eadp_rigu": chain([B, T, C, D], ["EADP C2 C1", "RIGU C1 C2 C3 C4"]),
        "c_eadp_rigu_lead": chain([T, B, C, D], ["EADP C1 C3", "RIGU C1 C2 C3 C4"]),
        "c_eadp_far_rigu": chain([T, B, C, D], ["EADP C1 C4", "RIGU C2 C3 C4"]),
        "c_eadp_simu_far": chain([T, B, C, D], ["EADP C1 C4", "SIMU C2 C3 C4"]),
        "c_eadp_dfix": chain([T, B, C, D], ["EADP C1 C4", "DFIX 1.3 0.02 C1 C2", "DFIX 1.5 0.02 C2 C3"]),
        "c_inv_follow": chain([B, I, C], ["EADP C2 C5", "ISOR 0.01 C5"]),
        "cgls": case("pmmm", [MX, MY, GEN, GEN2], ["EADP C1 C2", "ISOR 0.01 C9"], method="CGLS"),
        "cgls_gen": case("pmmm", [GEN, MX, MY], ["EADP C3 C1"], method="CGLS"),
        "exti": case("pmmm", [MX, MY, GEN], ["EADP C1 C2", "EXTI 0.001"], exti=0.05),
        # a mirror atom and a general follower with their own free occupancies, tied by SUMP (with a mixed site of EXYZ
        # the su of the two free variables differ from SHELXL's by 2 % on a general position too)
        "sump": case("pmmm", [A("C1", "C", MX.xyz, sof="20.5"), A("C3", "C", GEN.xyz, sof="31"), MY, GEN2],
                     ["EADP C1 C3", "SUMP 1.0 0.01 1.0 2 1.0 3"], fvar="1.0 0.55 0.45"),
    }


def cases_twin():
    """TWIN and HKLF 5 with an EADP group that has a special follower."""
    atoms = [GEN, MY, GEN2, MX]
    text = S.ins("pmmm", atoms, instructions=["EADP C3 C2", "TWIN 0 1 0 1 0 0 0 0 -1", "BASF 0.3"], ls=30)
    five = S.ins("pmmm", atoms, instructions=["EADP C3 C2", "BASF 0.3"], ls=30).replace("HKLF 4", "HKLF 5")
    cgls = text.replace("L.S. 30", "CGLS 30")
    return {
        "twin": (text, S.twinned("pmmm", atoms)),
        "hklf5": (five, S.twinned("pmmm", atoms, hklf5=True)),
        "twin_cgls": (cgls, S.twinned("pmmm", atoms)),
    }


def cases_npd():
    """A U with a negative principal value on the first atom of a group with a special atom."""
    neg = (-0.02, 0.03, 0.035, 0.001, 0.002, 0.003)
    gen = lambda u: A("C3", "C", GEN.xyz, u=u)
    my = lambda u: A("C2", "C", MY.xyz, u=u)
    myneg = (-0.02, 0.03, 0.035, 0.0, 0.002, 0.0)
    out = {}
    for ls, tag in ((1, "1"), (3, "3")):
        out["gen_my_" + tag] = case("pmmm", [gen(neg), MY, GEN2], ["EADP C3 C2"], ls=ls)
        out["my_gen_" + tag] = case("pmmm", [my(myneg), GEN, GEN2], ["EADP C2 C3"], ls=ls)
        out["gen_" + tag] = case("pmmm", [gen(neg), MY, GEN2], [], ls=ls)
        out["my_" + tag] = case("pmmm", [my(myneg), GEN, GEN2], [], ls=ls)
    return out


def cases_more():
    """Mixed sites on three-fold and cubic positions, three elements on one site, negative PART."""
    t = lambda name, el, sof: A(name, el, (1.0 / 3, 2.0 / 3, 0.23), sof=sof)
    c = lambda name, el, sof: A(name, el, (0.21, 0.21, 0.21), sof=sof)
    m = lambda name, el, sof: A(name, el, MY.xyz, sof=sof)
    hm = A("C2", "C", (0.17, 0.34, 0.31))
    hgen = A("C3", "C", (0.11, 0.37, 0.14))
    cgen = A("C4", "C", (0.41, 0.23, 0.11))
    neg = A("C9", "C", GEN2.xyz, sof="21", part=-1)
    return {
        "mixed_3fold": case("p-3m1", [t("C1", "C", "20.16667"), t("N9", "N", "-20.16667"), hm, hgen],
                            ["EXYZ C1 N9", "EADP C1 N9"], fvar="1.0 0.6"),
        "mixed_cubic": case("pm-3m", [c("C1", "C", "20.16667"), c("N9", "N", "-20.16667"), cgen],
                            ["EXYZ C1 N9", "EADP C1 N9"], fvar="1.0 0.6"),
        "three_elements": case("pmmm", [m("C2", "C", "20.25"), m("N9", "N", "-20.25"), m("O9", "O", "30.25"),
                                        GEN], ["EXYZ C2 N9 O9", "EADP C2 N9 O9"], fvar="1.0 0.5 0.5"),
        "mixed_other_group": case("pmmm", [m("C2", "C", "20.5"), m("N9", "N", "-20.5"), GEN, MX],
                                  ["EXYZ C2 N9", "EADP C2 N9", "EADP C3 C1"], fvar="1.0 0.6"),
        "neg_part": case("pmmm", [MY, neg, GEN], ["EADP C2 C9"], fvar="1.0 0.6"),
        "neg_part_lead": case("pmmm", [neg, MY, GEN], ["EADP C9 C2"], fvar="1.0 0.6"),
    }


def cases_apart():
    """EXYZ with the atoms of a group written at different positions, one of them special.  The data are those of
    atoms at the first one's position, with the occupancy that each sof would give there."""
    cell, sg, uc, cs = S.symmetry("pmmm")

    def share_of(cell_name, xyz):
        return S.site(S.symmetry(cell_name)[3], xyz)[2]

    def one(cell_name, atoms, rest=(), seed_instructions=("EXYZ C1 N9", "EADP C1 N9"), fvar="1.0", extra_follower=()):
        first = atoms[0]
        data = [A(first.name, first.element, first.xyz, sof=first.sof)]
        for atom in atoms[1:]:
            sof = atom.sof
            if sof in (None, "", "11"):      # the sof that the position where it is written gives
                sof = "%.5f" % (10 + share_of(cell_name, atom.xyz))
            data.append(A(atom.name, atom.element, first.xyz, sof=sof))
        return case(cell_name, list(atoms) + list(rest), list(seed_instructions), fvar=fvar,
                    data_atoms=data + list(rest))

    C = lambda xyz, sof="11": A("C1", "C", xyz, sof=sof)
    N = lambda xyz, sof="11": A("N9", "N", xyz, sof=sof)
    gen, gen2 = GEN.xyz, GEN2.xyz
    out = {
        "g_x11": one("pmmm", [C(gen), N(MX.xyz)], [GEN2]),
        "x_g11": one("pmmm", [C(MX.xyz), N(gen)], [GEN2]),
        "x_y11": one("pmmm", [C(MX.xyz), N(MY.xyz)], [GEN]),
        "x_g105": one("pmmm", [C(MX.xyz), N(gen, "10.5")], [GEN2]),
        "x_near": one("pmmm", [C(MX.xyz, "20.5"), N((0.0, 0.2102, 0.3301), "-20.5")], [GEN], fvar="1.0 0.6"),
        "x_same_far": one("pmmm", [C(MX.xyz), N((0.0, 0.25, 0.36))], [GEN]),
        "x_shift_a": one("pmmm", [C(MX.xyz), N((1.0, 0.21, 0.33))], [GEN]),
        "x_shift_b": one("pmmm", [C(MX.xyz, "20.5"), N((0.0, 1.21, 0.33), "-20.5")], [GEN], fvar="1.0 0.6"),
        "x_mm11": one("pmmm", [C(MX.xyz), N(MM.xyz)], [GEN]),
        "mm_x11": one("pmmm", [C(MM.xyz), N(MX.xyz)], [GEN]),
        "x_inv11": one("pmmm", [C(MX.xyz), N(INV.xyz)], [GEN]),
        "inv_g11": one("pmmm", [C(INV.xyz), N(gen)], [GEN2]),
        # the sof left out: the U goes with it, so the atoms of the group are isotropic
        "x_gdef": one("pmmm", [A("C1", "C", MX.xyz, sof="11", u=0.03), N(gen, "")], [GEN2]),
        "g_xdef": one("pmmm", [A("C1", "C", gen, sof="11", u=0.03), N(MX.xyz, "")], [GEN2]),
        "x_mmdef": one("pmmm", [A("C1", "C", MX.xyz, sof="11", u=0.03), N(MM.xyz, "")], [GEN]),
        # written near a mirror (0.07 A, on it for both programs) or off it (0.25 A, a general position): the
        # coordinate x is written as given
        "g_xnear": one("pmmm", [C(gen), A("N9", "N", MX.xyz, sof="11", codes={"x": "0.010000"})], [GEN2]),
        "g_xoff": one("pmmm", [C(gen), A("N9", "N", (0.035, 0.21, 0.33), sof="11", codes={"x": "0.035000"})],
                      [GEN2]),
        "x_gnear": one("pmmm", [C(MX.xyz), A("N9", "N", MX.xyz, sof="11", codes={"x": "0.010000", "y": "0.250000"})],
                       [GEN]),
        "x_gfv": one("pmmm", [C(MX.xyz, "20.5"), N(gen, "-20.5")], [GEN2], fvar="1.0 0.6"),
        "g_xfv": one("pmmm", [C(gen, "20.5"), N(MX.xyz, "-20.5")], [GEN2], fvar="1.0 0.6"),
        "g_x105": one("pmmm", [C(gen), N(MX.xyz, "10.5")], [GEN2]),
        "three_g": one("pmmm", [C(gen), N(MX.xyz), A("O9", "O", MY.xyz, sof="11")], [GEN2],
                       seed_instructions=("EXYZ C1 N9 O9", "EADP C1 N9 O9")),
        "three_x": one("pmmm", [C(MX.xyz), N(gen), A("O9", "O", MY.xyz, sof="11")], [GEN2],
                       seed_instructions=("EXYZ C1 N9 O9", "EADP C1 N9 O9")),
        "h_3_g11": one("p-3m1", [C((1.0 / 3, 2.0 / 3, 0.23)), N((0.11, 0.37, 0.14))],
                       [A("C2", "C", (0.17, 0.34, 0.31))]),
        "h_3_m11": one("p-3m1", [C((1.0 / 3, 2.0 / 3, 0.23)), N((0.17, 0.34, 0.31))],
                       [A("C3", "C", (0.11, 0.37, 0.14))]),
        "h_m_311": one("p-3m1", [C((0.17, 0.34, 0.31)), N((1.0 / 3, 2.0 / 3, 0.23))],
                       [A("C3", "C", (0.11, 0.37, 0.14))]),
        "c_3m_g11": one("pm-3m", [C((0.21, 0.21, 0.21)), N((0.41, 0.23, 0.11))], [A("C2", "C", (0.31, 0.0, 0.0))]),
    }
    return out


def cases_iso_coded():
    """An isotropic U written as a fixed value or a free variable on a special position (no site constraint on
    an isotropic U): single atoms, mixed sites, EADP groups, the parent of a riding H."""
    iso = lambda name, el, xyz, code, **kw: A(name, el, xyz, u=0.04, codes={"u": code}, **kw)
    plain = lambda name, el, xyz, u=0.035, **kw: A(name, el, xyz, u=u, **kw)
    gen = plain("C3", "C", GEN.xyz)
    out = {
        "fixed_mx": case("pmmm", [iso("C1", "C", MX.xyz, "10.05"), gen, MY], []),
        "fvar_mx": case("pmmm", [iso("C1", "C", MX.xyz, "21.0"), gen, MY], [], fvar="1.0 0.04"),
        "fvar_inv": case("pmmm", [iso("C8", "C", INV.xyz, "21.5"), gen, MY], [], fvar="1.0 0.03"),
        "fvar_minus": case("pmmm", [iso("C7", "C", MM.xyz, "-20.06"), gen, MY], [], fvar="1.0 0.4"),
        "fvar_two": case("pmmm", [iso("C1", "C", MX.xyz, "21.0"), iso("C2", "C", MY.xyz, "21.0"), gen], [],
                         fvar="1.0 0.04"),
        "fvar_three_fold": case("p-3m1", [iso("C1", "C", (1.0 / 3, 2.0 / 3, 0.23), "21.0"),
                                          A("C3", "C", (0.11, 0.37, 0.14))], [], fvar="1.0 0.035"),
        "fvar_cubic": case("pm-3m", [iso("C1", "C", (0.21, 0.21, 0.21), "21.0"), A("C4", "C", (0.41, 0.23, 0.11))],
                           [], fvar="1.0 0.035"),
        "mixed_fvar": case("pmmm", [iso("C1", "C", MX.xyz, "31.0", sof="20.5"),
                                    iso("N9", "N", MX.xyz, "31.0", sof="-20.5"), gen], ["EXYZ C1 N9", "EADP C1 N9"],
                           fvar="1.0 0.6 0.04"),
        "mixed_fixed": case("pmmm", [iso("C1", "C", MX.xyz, "10.04", sof="20.5"),
                                     iso("N9", "N", MX.xyz, "10.04", sof="-20.5"), gen], ["EXYZ C1 N9", "EADP C1 N9"],
                            fvar="1.0 0.6"),
        "eadp_lead_fvar": case("pmmm", [iso("C1", "C", MX.xyz, "21.0"), gen, MY], ["EADP C1 C3"], fvar="1.0 0.035"),
        "eadp_lead_fixed": case("pmmm", [iso("C1", "C", MX.xyz, "10.05"), plain("C2", "C", MY.xyz), gen],
                                ["EADP C1 C2"]),
        "eadp_follow_fvar": case("pmmm", [plain("C3", "C", GEN.xyz), iso("C1", "C", MX.xyz, "21.0"), MY],
                                 ["EADP C3 C1"], fvar="1.0 0.035"),
    }
    # the parent of a riding H on the mirror x = 0, with its two neighbours (an aromatic C-H in the plane)
    c1, c2, c3 = (0.0, 0.25, 0.35), (0.0, 0.350333, 0.286818), (0.0, 0.149667, 0.286818)
    h = (0.0, 0.25, 0.434545)                                           # 0.93 A from C1
    ring = lambda code, fvar, extra=(), hfix="HFIX 43 C1": case(
        "pmmm-b", [iso("C1", "C", c1, code), plain("C2", "C", c2), plain("C4", "C", c3),
                   A("C9", "C", (0.31, 0.19, 0.13), u=0.05)], [hfix, *extra], fvar=fvar,
        data_atoms=[A("C1", "C", c1, u=0.04), plain("C2", "C", c2), plain("C4", "C", c3),
                    A("H1", "H", h, u=0.05), A("C9", "C", (0.31, 0.19, 0.13), u=0.05)])
    out["riding_fixed"] = ring("10.05", "1.0")
    out["riding_fvar"] = ring("21.0", "1.0 0.04")
    out["riding_eadp"] = ring("21.0", "1.0 0.04", extra=("EADP C1 C2",))
    return out


def summarize(directory, names=()):
    lst_path, res_path = directory / "t.lst", directory / "t.res"
    lst = lst_path.read_text(encoding="latin-1") if lst_path.exists() else ""
    res = res_path.read_text(encoding="latin-1") if res_path.exists() else ""
    lines = ["== %s" % directory.name]
    parsed = shelxl.read_listing(lst)
    if parsed.errors:
        lines.append("errors: %s" % parsed.errors)
    out = (directory / "stdout.txt").read_text() if (directory / "stdout.txt").exists() else ""
    stars = [l.strip() for l in out.splitlines() if "**" in l]
    if stars:
        lines.append("stdout: %s" % stars[:4])
    count = re.findall(r"(\d+) parameters refined using\s+(\d+) restraints", res)
    lines.append("res: %s  wr2 %s r1 %s" % (count, parsed.wr2, parsed.r1_all))
    # the special-position constraints
    block, keep = [], False
    for line in lst.splitlines():
        if line.startswith(" Special position constraints"):
            keep = True
            block.append(line.strip().replace("Special position constraints for ", "sp "))
        elif keep:
            if line.strip():
                if not line.strip().startswith("Input constraints"):
                    block[-1] += " | " + line.strip()
            else:
                keep = False
    lines += ["  " + b for b in block]
    table = []
    for line in res.splitlines():
        if re.match(r"(C|N|O)\d+ ", line) or (table and table[-1].endswith("=")):
            if table and table[-1].endswith("="):
                table[-1] = table[-1][:-1] + " " + line.strip()
            else:
                table.append(line)
    lines += ["  res " + " ".join(t.split()) for t in table]
    if parsed.parameters:
        lines.append("shifts: " + "; ".join(k for k in parsed.parameters))
    return "\n".join(lines)


def run_case(group, name, ins, hkl, reuse=True):
    directory = OUT / group / name
    directory.mkdir(parents=True, exist_ok=True)
    stamp = directory / "t.ins"
    if not (reuse and stamp.exists() and stamp.read_text() == ins
            and (directory / "stdout.txt").exists() and (directory / "t.hkl").read_text() == hkl):
        stamp.write_text(ins)
        (directory / "t.hkl").write_text(hkl)
        for suffix in ("lst", "res", "fcf"):
            (directory / ("t." + suffix)).unlink(missing_ok=True)
        process = shelxl.run(directory, "t", flags=("-t1",), mem="2g", timeout=300)
        (directory / "stdout.txt").write_text(process.stdout)
    return directory


def main():
    group = sys.argv[1]
    cases = globals()["cases_" + group]()
    for name in sys.argv[2:] or list(cases):
        ins, hkl = cases[name]
        directory = run_case(group, name, ins, hkl)
        text = summarize(directory)
        (directory / "summary.txt").write_text(text + "\n")
        print(text, flush=True)


if __name__ == "__main__":
    main()
