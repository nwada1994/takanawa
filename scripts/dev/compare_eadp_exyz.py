"""takanawa against shelxl on EADP and EXYZ (step 21, spec §2).

    PYTHONPATH=src:scripts/dev:tests/shelxl env/bin/python scripts/dev/compare_eadp_exyz.py list
    PYTHONPATH=src:scripts/dev:tests/shelxl env/bin/python scripts/dev/compare_eadp_exyz.py run NAME...
    PYTHONPATH=src:scripts/dev:tests/shelxl env/bin/python scripts/dev/compare_eadp_exyz.py run all|tuning|heldout

Every case makes an .ins and its data (eadp_synth), runs shelxl (one at a time, -t1, 2 GB) and
takanawa on them and compares the converged results with takanawa.dev.compare.  Output goes
to out/eadp-exyz/compare/<name>/ (not in git); one line per case is printed, and the rows
outside the criteria.  The "tuning" cases are the ones the rules were looked for with; the
"heldout" cases use other space groups, seeds, atom orders and the COD structures, and were
not used to choose any rule.
"""

from __future__ import annotations

import os
import sys
from pathlib import Path

for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(key, "1")

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts" / "dev"))
sys.path.insert(0, str(ROOT / "tests" / "shelxl"))

import eadp_synth as S      # noqa: E402

OUT = ROOT / "out" / "eadp-exyz" / "compare"
P21C, P1, PBCA, P212121, C2C = "P 1 21/c 1", "P -1", "P b c a", "P 21 21 21", "C 1 2/c 1"
# polar space groups: the origin floats along the polar axis
P21, PNA21 = "P 1 21 1", "P n a 21"


# ---------------------------------------------------------------- editing helpers

def _find(pairs, name):
    return next(k for k, (n, _) in enumerate(pairs) if n == name)


def coded(name, **fields):
    """edit(): put codes on the U of atom `name`: u11='21.0', u22=..., or iso='21.0'."""
    index = {"u11": 0, "u22": 1, "u33": 2, "u23": 3, "u13": 4, "u12": 5}

    def edit(pairs):
        k = _find(pairs, name)
        words = pairs[k][1].replace("=\n", "").split()
        if "iso" in fields:
            words = words[:6] + [fields["iso"]]
        else:
            for key, value in fields.items():
                words[6 + index[key]] = value
        text = " ".join(words)
        if len(words) == 12:
            text = " ".join(words[:8]) + " =\n  " + " ".join(words[8:])
        pairs[k] = (name, text)
        return pairs
    return edit


def chained(*edits):
    def edit(pairs):
        for e in edits:
            pairs = e(pairs)
        return pairs
    return edit


def mixed_site(name, partner, sfac, sof="21", partner_sof="-21", partner_u=None):
    """edit(): atom `name` gets the occupancy `sof`, and a new atom `partner` of scattering
    factor `sfac` goes right after it, at its site, with `partner_sof`."""
    def edit(pairs):
        k = _find(pairs, name)
        words = pairs[k][1].replace("=\n", "").split()
        words[5] = sof
        text = " ".join(words)
        if len(words) == 12:
            text = " ".join(words[:8]) + " =\n  " + " ".join(words[8:])
        pairs[k] = (name, text)
        p = list(words)
        p[0], p[1], p[5] = partner, str(sfac), partner_sof
        if partner_u is not None:
            p[6:] = ["%.5f" % v for v in partner_u]
        ptext = " ".join(p)
        if len(p) == 12:
            ptext = " ".join(p[:8]) + " =\n  " + " ".join(p[8:])
        pairs.insert(k + 1, (partner, ptext))
        return pairs
    return edit


# ---------------------------------------------------------------- the cases

CASES = {}      # name -> (family, builder)


def case(name, family):
    def register(function):
        CASES[name] = (family, function)
        return function
    return register


def _make(symbol, seed, hkl_seed=None, hkl_d_min=0.9, **kw):
    text, names = S.ins(symbol, seed, **kw)
    return text, S.hkl(text, d_min=hkl_d_min, seed=hkl_seed or seed)


def simple(name, family, symbol, seed, instructions, **kw):
    CASES[name] = (family, lambda: _make(symbol, seed, instructions=instructions, **kw))


# {k} in an instruction is the name of the k-th atom made (eadp_synth.ins); N99 is the extra
# nitrogen atom of the mixed sites
simple("t_eadp2", "tuning", P21C, 1, ["EADP {1} {2}"])
simple("t_eadp3_rev", "tuning", P21C, 1, ["EADP {3} {2} {1}"])
simple("t_eadp_chain", "tuning", P21C, 1, ["EADP {1} {2}", "EADP {2} {3}", "EADP {5} {6}"])
simple("t_eadp_order", "tuning", P21C, 1, ["EADP {3} {1} {2} {8}"], order=[2, 0, 1, 3, 4, 5, 6, 7])
simple("t_eadp_range", "tuning", P21C, 1, ["EADP {1} > {3}"])
simple("t_eadp_iso2", "tuning", P21C, 1, ["EADP {1} {2}"], aniso=False)
simple("t_eadp_iso3_rev", "tuning", P21C, 1, ["EADP {3} {2} {1}"], aniso=False)


def _same_site(symbol, seed, instructions, partner="N99", sof=("21", "-21"), fvar="1.0 0.6",
               aniso=True, hkl_seed=None, partner_sfac=3, **kw):
    """The first atom and a new nitrogen atom `partner` on the same site: a mixed site with the
    complementary occupancies `sof` (FVAR 2), the rest of the structure as made (carbon and
    oxygen)."""
    def edit(pairs):
        base = pairs[0][1].replace("=\n", "").split()
        new = list(base)
        new[0], new[1], new[5] = partner, str(partner_sfac), sof[1]
        base[5] = sof[0]

        def join(w):
            return (" ".join(w[:8]) + " =\n  " + " ".join(w[8:])) if len(w) == 12 else " ".join(w)
        pairs[0] = (pairs[0][0], join(base))
        pairs.insert(1, (partner, join(new)))
        return pairs
    text, _ = S.ins(symbol, seed, instructions=instructions, aniso=aniso, fvar=fvar, edit=edit,
                    elements=("C", "O", "N"), pool=("C", "C", "C", "O"), **kw)
    return text, S.hkl(text, d_min=0.9, seed=hkl_seed or seed)


CASES["t_exyz_same_site"] = ("tuning", lambda: _same_site(P21C, 2, ["EXYZ {1} N99", "EADP {1} N99"]))
CASES["t_exyz_iso"] = ("tuning", lambda: _same_site(P21C, 2, ["EXYZ {1} N99", "EADP {1} N99"], aniso=False))
CASES["t_exyz_rev"] = ("tuning", lambda: _same_site(P21C, 2, ["EXYZ N99 {1}", "EADP N99 {1}"]))
CASES["t_exyz_sadi"] = ("tuning", lambda: _same_site(P21C, 2, ["EXYZ {1} N99", "EADP {1} N99", "SADI {2} {1} {2} N99"],
                                                      fvar="0.667 0.6"))
CASES["t_exyz_simu_isor"] = ("tuning", lambda: _same_site(P21C, 2, ["EXYZ {1} N99", "EADP {1} N99",
                                                                     "SIMU {1} N99 {2}", "ISOR {1}"],
                                                           fvar="0.667 0.6"))
CASES["t_exyz_equal_occ"] = ("tuning", lambda: _same_site(P21C, 2, ["EXYZ {1} N99", "EADP {1} N99"],
                                                           sof=("11", "11")))


# 20-1 and EADP: free-variable and fixed U on the first or the second atom
def _coded_case(edit, instructions, symbol=P21C, seed=1, fvar="1.0 0.032 0.045", **kw):  # kw: extra=...
    text, _ = S.ins(symbol, seed, instructions=instructions, edit=edit, fvar=fvar, **kw)
    return text, S.hkl(text, d_min=0.9, seed=seed)


def coded_at(k, **fields):
    """coded() for the k-th atom made (1-based): the name is only known when the lines are made."""
    def edit(pairs):
        return coded(pairs[k - 1][0], **fields)(pairs)
    return edit


def both(*edits):
    return chained(*edits)


CASES["t_fvar_first"] = ("tuning", lambda: _coded_case(coded_at(1, u11="21.0"), ["EADP {1} {2}"]))
CASES["t_fvar_second"] = ("tuning", lambda: _coded_case(coded_at(2, u11="21.0"), ["EADP {1} {2}"]))
CASES["t_fvar_both"] = ("tuning", lambda: _coded_case(
    both(coded_at(1, u11="21.0"), coded_at(2, u11="31.0")), ["EADP {1} {2}"]))
CASES["t_fvar_all_fields"] = ("tuning", lambda: _coded_case(
    coded_at(1, u11="21.0", u22="20.5", u33="21.0"), ["EADP {1} {2} {3}"]))
CASES["t_fixed_first"] = ("tuning", lambda: _coded_case(coded_at(1, u11="10.025"), ["EADP {1} {2}"]))
CASES["t_fixed_second"] = ("tuning", lambda: _coded_case(coded_at(2, u11="10.025"), ["EADP {1} {2}"]))
CASES["t_fvar_iso_first"] = ("tuning", lambda: _coded_case(coded_at(1, iso="21.0"), ["EADP {1} {2}"], aniso=False))
CASES["t_fvar_iso_second"] = ("tuning", lambda: _coded_case(coded_at(2, iso="21.0"), ["EADP {1} {2}"], aniso=False))
CASES["t_fvar_neg_first"] = ("tuning", lambda: _coded_case(
    coded_at(1, u11="-21.0"), ["EADP {1} {2}"], fvar="1.0 0.97 0.045"))


# restraints, on the chain structure
def _chain_case(instructions, seed=3, symbol=P21C, n=8, **kw):
    text, _ = S.ins(symbol, seed, n=n, chain=True, instructions=instructions, **kw)
    return text, S.hkl(text, d_min=0.9, seed=seed)


CASES["t_restr_dfix"] = ("tuning", lambda: _chain_case(["EADP {2} {4}", "DFIX 1.5 .02 {1} {2}", "DFIX 1.4 .02 {3} {4}"]))
CASES["t_restr_delu"] = ("tuning", lambda: _chain_case(["EADP {2} {4}", "DELU {2} > {7}"]))
CASES["t_restr_simu_isor"] = ("tuning", lambda: _chain_case(["EADP {2} {4}", "SIMU {2} > {7}", "ISOR .01 {5}"]))
CASES["t_restr_rigu"] = ("tuning", lambda: _chain_case(["EADP {2} {4}", "RIGU {2} > {7}"]))
CASES["t_restr_sadi"] = ("tuning", lambda: _chain_case(["EADP {2} {4}", "SADI {2} {4} {3} {4}"]))
CASES["t_restr_all"] = ("tuning", lambda: _chain_case(
    ["EADP {2} {4}", "EADP {5} {6}", "DFIX 1.5 .02 {1} {2}", "SADI {2} {4} {3} {4}", "DELU {2} > {7}",
     "SIMU {2} > {7}", "RIGU {2} > {7}", "ISOR {5}"]))
CASES["t_restr_in_group"] = ("tuning", lambda: _chain_case(
    ["EADP {2} {3}", "DELU {2} > {5}", "SIMU {2} > {5}", "RIGU {2} > {5}", "ISOR {3}"]))
CASES["t_restr_iso"] = ("tuning", lambda: _chain_case(
    ["EADP {2} {4}", "DFIX 1.5 .02 {1} {2}", "DFIX 1.4 .02 {3} {4}"], aniso=False))


# riding hydrogen atoms (HFIX) on a chain; the parents share U
def _h_case(instructions, seed=3, hfix="HFIX 23 {2} {3} {4}", n=6, symbol=P21C, **kw):
    """A chain with hydrogen atoms made by HFIX (SFAC C N O H); the data come from the
    constrained model with them."""
    text, _ = S.ins(symbol, seed, n=n, chain=True, instructions=list(hfix.split("\n")) + list(instructions),
                    elements=("C", "N", "O", "H"), pool=("C", "C", "C", "N", "O"), **kw)
    return text, S.hkl(text, d_min=0.9, seed=seed)


CASES["t_riding_eadp"] = ("tuning", lambda: _h_case(["EADP {2} {4}"]))
CASES["t_riding_eadp_parent_first"] = ("tuning", lambda: _h_case(["EADP {4} {2} {3}"]))
CASES["t_riding_h"] = ("tuning", lambda: _h_case(["EADP {2} {4}"], hfix="HFIX 43 {2} {3}\nHFIX 137 {1}"))


# disorder over two sites: PART 1 and PART 2 with the complementary occupancies by FVAR 2
def _disorder(symbol, seed, instructions, atom=2, shift=(0.5, 0.35, -0.3), fvar="1.0 0.6", n=8,
              occupancies=("21", "-21"), same_name=False, **kw):  # kw: extra=... too
    """Atom `atom` (1-based) becomes PART 1 (sof `occupancies`[0]) and a copy of it PART 2 (the
    other sof) moved by `shift` (Angstrom), the rest of the chain as made; the names get A and B
    after them, or stay the same with `same_name`."""
    cell, sg, atoms = S.structure(symbol, seed, n=n, chain=True)
    from cctbx import uctbx

    def edit(pairs):
        k = atom - 1
        name, text = pairs[k]
        words = text.replace("=\n", "").split()
        uc = uctbx.unit_cell(cell)
        moved = uc.fractionalize(tuple(a + b for a, b in zip(uc.orthogonalize([float(w) for w in words[2:5]]), shift)))
        a, b = list(words), list(words)
        a[0], a[5] = (name if same_name else name + "A"), occupancies[0]
        b[0], b[2:5], b[5] = (name if same_name else name + "B"), ["%.5f" % v for v in moved], occupancies[1]

        def join(w):
            return (" ".join(w[:8]) + " =\n  " + " ".join(w[8:])) if len(w) == 12 else " ".join(w)
        pairs[k:k + 1] = [(a[0], "PART 1\n" + join(a)), (b[0], "PART 2\n" + join(b) + "\nPART 0")]
        return pairs
    text, _ = S.ins(symbol, seed, n=n, chain=True, instructions=instructions, fvar=fvar, edit=edit, **kw)
    return text, S.hkl(text, d_min=0.9, seed=seed)


CASES["t_disorder_eadp"] = ("tuning", lambda: _disorder(P21C, 3, ["EADP {2}A {2}B"]))
CASES["t_disorder_eadp_name"] = ("tuning", lambda: _disorder(P21C, 3, ["EADP {2}"], same_name=True))
CASES["t_disorder_sump"] = ("tuning", lambda: _disorder(P21C, 3, ["EADP {2}A {2}B", "SUMP 1 .01 1 2 1 3"],
                                                         fvar="1.0 0.6 0.4", occupancies=("21", "31")))
CASES["t_disorder_restr"] = ("tuning", lambda: _disorder(P21C, 3, ["EADP {2}A {2}B", "SADI {1} {2}A {1} {2}B"]))

# U that goes non-positive definite or past the bounds (npd.md).  The long runs of tests/shelxl/probe.py's
# npd_ins_text (a carbon where the cobalt is) do not converge and differ from shelxl without any EADP
# (116 rows outside after 10 cycles), so only the one-cycle runs with the shifts switched off are used
def _axis_case(instructions, cycles=1):
    """probe.npd_axis_ins_text: P2 with atoms whose U is not positive definite, in general
    positions (GP1, GP2: both beyond the bounds) and on the axis; the shifts are switched off,
    so that one cycle shows what is done to the U alone."""
    import probe
    ins = probe.npd_axis_ins_text(ls_cycles=cycles).replace("UNIT 8", "DISP $C 0 0 0\nUNIT 8")
    ins = ins.replace("WGHT 0.1", "\n".join(instructions) + "\nWGHT 0.1")
    return ins, probe.npd_axis_hkl_text()


CASES["t_npd_gp_control"] = ("tuning", lambda: _axis_case([]))
CASES["t_npd_gp_eadp"] = ("tuning", lambda: _axis_case(["EADP GP1 GP2"]))
CASES["t_npd_gp_eadp_rev"] = ("tuning", lambda: _axis_case(["EADP GP2 GP1"]))
CASES["t_npd_gp_xnpd"] = ("tuning", lambda: _axis_case(["EADP GP1 GP2", "XNPD .01"]))
CASES["t_npd_gp_ls3"] = ("tuning", lambda: _axis_case(["EADP GP1 GP2"], cycles=3))

# (Two atoms where there is no electron density, sharing their U, do not make a case: their refinement
# differs between the programs without any EADP too -- the controls had 111 and 36 rows outside.)

# L.S. 0 and a few cycles
CASES["t_eadp2_ls0"] = ("tuning", lambda: _make(P21C, 1, instructions=["EADP {1} {2}"], ls=0, fvar="0.93"))
CASES["t_eadp_exyz_ls1"] = ("tuning", lambda: _same_site(P21C, 2, ["EXYZ {1} N99", "EADP {1} N99"], ls=1,
                                                         fvar="0.667 0.6"))
# the same from an osf far from the data's (0.93 for 0.667): the su after the one cycle differ by up to
# 15 %, as they do for every input whose osf is far off after a single cycle, and agree at convergence
CASES["t_eadp_exyz_ls1_far_osf"] = ("tuning", lambda: _same_site(P21C, 2, ["EXYZ {1} N99", "EADP {1} N99"],
                                                                 ls=1, fvar="0.93 0.6"))
CASES["t_exyz_mixed_ls3"] = ("tuning", lambda: _same_site(P21C, 2, ["EXYZ {1} N99", "EADP {1} N99"], ls=3,
                                                          fvar="0.667 0.6"))
CASES["t_exyz_mixed_ls5"] = ("tuning", lambda: _same_site(P21C, 2, ["EXYZ {1} N99", "EADP {1} N99"], ls=5,
                                                          fvar="0.667 0.6"))
CASES["t_plain_ls1_far_osf"] = ("tuning", lambda: _make(P21C, 1, instructions=[], ls=1, fvar="0.6"))
CASES["t_exyz_equal_occ_ls3"] = ("tuning", lambda: _same_site(P21C, 2, ["EXYZ {1} N99", "EADP {1} N99"],
                                                              sof=("11", "11"), ls=3, fvar="0.93"))
CASES["t_eadp2_ls3"] = ("tuning", lambda: _make(P21C, 1, instructions=["EADP {1} {2}"], ls=3))


# held out: other space groups, seeds, orders; not used to choose any rule
simple("h_eadp_pbca", "heldout", PBCA, 31, ["EADP {1} {2} {3}"], n=9)
simple("h_eadp_p1", "heldout", P1, 5, ["EADP {2} {3}", "EADP {4} {5}"], n=7)
simple("h_eadp_c2c", "heldout", C2C, 77, ["EADP {4} {1}"], n=8, order=[3, 1, 2, 0, 4, 5, 6, 7])
simple("h_eadp_p212121", "heldout", P212121, 12, ["EADP {1} > {4}"], n=8)
simple("h_eadp_iso_p1", "heldout", P1, 19, ["EADP {1} {3} {5}"], n=7, aniso=False)
simple("h_eadp_iso_pbca", "heldout", PBCA, 23, ["EADP {3} {2}", "EADP {2} {1}"], n=9, aniso=False)
CASES["h_exyz_pbca"] = ("heldout", lambda: _same_site(PBCA, 41, ["EXYZ {1} N99", "EADP {1} N99"], n=9, hkl_seed=7))
CASES["h_exyz_p1"] = ("heldout", lambda: _same_site(P1, 6, ["EXYZ N99 {1}", "EADP N99 {1}"], n=7))
CASES["h_exyz_c2c_iso"] = ("heldout", lambda: _same_site(C2C, 88, ["EXYZ {1} N99", "EADP {1} N99"], n=8, aniso=False))
CASES["h_fvar_pbca"] = ("heldout", lambda: _coded_case(coded_at(1, u22="21.0"), ["EADP {1} {2} {3}"],
                                                       symbol=PBCA, seed=32, n=9))
CASES["h_fixed_p1"] = ("heldout", lambda: _coded_case(coded_at(2, u11="10.031", u33="10.029"),
                                                      ["EADP {2} {3}"], symbol=P1, seed=8, n=7))
CASES["h_restr_p212121"] = ("heldout", lambda: _chain_case(["EADP {3} {5}", "DELU {2} > {7}", "SIMU {2} > {7}"],
                                                           seed=14, symbol=P212121))
CASES["h_riding_pbca"] = ("heldout", lambda: _h_case(["EADP {3} {5}"], hfix="HFIX 23 {3} {4}",
                                                     seed=15, symbol=PBCA, n=7))
CASES["h_disorder_pbca"] = ("heldout", lambda: _disorder(PBCA, 15, ["EADP {3}A {3}B", "SADI {2} {3}A {2} {3}B"],
                                                         atom=3, shift=(-0.4, 0.45, 0.35), fvar="1.0 0.65", n=7))
CASES["h_disorder_p1_iso"] = ("heldout", lambda: _disorder(P1, 21, ["EADP {3}A {3}B"], atom=3,
                                                           shift=(0.3, -0.5, 0.4), fvar="1.0 0.55", n=7, aniso=False))

# the COD structures of tests/data/cod (stage3/ holds the two with EADP): ACTA is dropped from all,
# TWIN and BASF too where there are any (the data are then refined without the twin law by both
# programs; that is no longer the published model), and EADP lines for the first two refined
# parents of riding groups are added where the structure has none
def _without_afix(text, numbers):
    """The text without the AFIX groups `numbers` (mn) and their atoms: the lines from AFIX mn
    to the next AFIX 0."""
    out, skipping = [], False
    for line in text.split("\n"):
        words = line.split()
        if not skipping and len(words) == 2 and words[0].upper() == "AFIX" and words[1] in numbers:
            skipping = True
        elif skipping:
            if words[:1] and words[0].upper() == "AFIX":
                skipping = False
        else:
            out.append(line)
    return "\n".join(out)


def _cod(path, cycles=10, drop=("ACTA",), eadp_parents=0, without_afix=()):
    from takanawa.dev import cifref, shelxl
    from takanawa.shelx import insfile
    d = cifref.read_deposit(ROOT / "tests" / "data" / "cod" / path)
    add = []
    if eadp_parents:
        from takanawa.shelx import build
        parsed = insfile.read(d.res_text)
        special = build.build(d.res_text).xray_structure.site_symmetry_table()
        parents = []
        for g in parsed.afix_groups:
            a = parsed.atoms[g.pivot] if g.pivot is not None else None
            if a is not None and not a.is_isotropic and a.riding_u_factor is None and a not in parents \
                    and a.element.upper() not in ("H", "D") and a.part == 0 and a.residue_number == 0 \
                    and not special.is_special_position(a.index):
                parents.append(a)
        add = ["EADP " + " ".join(a.name for a in parents[:eadp_parents])]
    res_text = _without_afix(d.res_text, set(without_afix)) if without_afix else d.res_text
    ins = shelxl.edited(res_text, drop=set(drop), ls_cycles=cycles, add=add)
    # the .hkl block of some CIFs runs on into the next CIF items (2020000): keep the reflection lines
    import re
    line = re.compile(r"^\s*-?\d+\s+-?\d+\s+-?\d+\s+-?[\d.]+\s+-?[\d.]+(\s+\d+)?\s*$")
    hkl = "\n".join(l for l in d.hkl_text.splitlines() if line.match(l)) + "\n"
    return ins, hkl


# 2020000: takanawa stops on its riding groups ("BAD CONNECTIVITY OR GEOMETRY FOR AFIX: C112 BONDS TO C212
# ...": the atoms of PART -1 and PART -2 bond to each other) also without EADP and also on main, so
# the riding groups and their H atoms are left out as well
CASES["h_cod_2020000"] = ("heldout", lambda: _cod("stage3/2020000.cif", cycles=15,
                                                  without_afix=("13", "23", "33", "43")))
# one cycle from the deposited model, with and without its EADP lines: the refinement of this
# structure in takanawa does not converge (the PART -2 atoms oscillate; the control without EADP
# does not converge either), so the converged comparison below is not possible
CASES["h_cod_2020000_ls1"] = ("heldout", lambda: _cod("stage3/2020000.cif", cycles=1,
                                                      without_afix=("13", "23", "33", "43")))
CASES["h_cod_2020000_ls1_noeadp"] = ("heldout", lambda: _cod("stage3/2020000.cif", cycles=1, drop=("ACTA", "EADP"),
                                                             without_afix=("13", "23", "33", "43")))
# PART -1 and PART -2 read as PART 1 and PART 2 (the two disordered halves stay what they are, but no
# longer count as related by a symmetry element): is the lack of convergence the negative PART's?
def _positive_parts(text):
    import re
    return re.sub(r"(?m)^PART\s+-(\d)", r"PART \1", text)


def _cod_positive():
    ins, hkl = _cod("stage3/2020000.cif", cycles=20, without_afix=("13", "23", "33", "43"))
    return _positive_parts(ins), hkl


CASES["h_cod_2020000_positive_parts"] = ("heldout", _cod_positive)
CASES["h_cod_2020000_ls2"] = ("heldout", lambda: _cod("stage3/2020000.cif", cycles=2,
                                                      without_afix=("13", "23", "33", "43")))
# 2023004: takanawa stops on its O-H groups (AFIX 147: "O1 NOT BONDED TO SUITABLE ATOM FOR AFIX") also
# without EADP and also on main, so those two groups and their H atoms are left out as well
CASES["h_cod_2023004"] = ("heldout", lambda: _cod("stage3/2023004.cif", cycles=10, drop=("ACTA", "TWIN", "BASF"),
                                                  without_afix=("147",)))
# the model without its twin law does not converge in 10 cycles (R1 0.15, max shift/su 1 and 6): more cycles
CASES["h_cod_2023004_ls1"] = ("heldout", lambda: _cod("stage3/2023004.cif", cycles=1,
                                                      drop=("ACTA", "TWIN", "BASF"), without_afix=("147",)))
CASES["h_cod_2023004_ls2"] = ("heldout", lambda: _cod("stage3/2023004.cif", cycles=2,
                                                      drop=("ACTA", "TWIN", "BASF"), without_afix=("147",)))
CASES["h_cod_2023004_ls1_noeadp"] = ("heldout", lambda: _cod("stage3/2023004.cif", cycles=1,
                                                             drop=("ACTA", "TWIN", "BASF", "EADP"),
                                                             without_afix=("147",)))
CASES["h_cod_2023004_ls60"] = ("heldout", lambda: _cod("stage3/2023004.cif", cycles=60,
                                                       drop=("ACTA", "TWIN", "BASF"), without_afix=("147",)))
CASES["h_cod_1566848_eadp"] = ("heldout", lambda: _cod("1566848.cif", eadp_parents=3))
CASES["h_cod_2023204_eadp"] = ("heldout", lambda: _cod("2023204.cif", eadp_parents=3))
CASES["h_cod_2243923_eadp"] = ("heldout", lambda: _cod("2243923.cif", eadp_parents=2))


# polar space groups (step 21 review; docs/findings/eadp-exyz.md, the polar section).  The mixed
# sites of EXYZ and EADP differed from shelxl along the polar axis, and so did the controls with
# nothing shared.  Whether the open origin of I-9 is the cause is not checked, and EXYZ alone is not
# shown to differ.  EXYZ in these groups is refused by build now (_polar_origin_with_shared_sites):
# these cases report that refusal, and the numbers of the findings were taken before it
CASES["p_exyz_p21"] = ("polar", lambda: _same_site(P21, 2, ["EXYZ {1} N99", "EADP {1} N99"]))
CASES["p_exyz_pna21"] = ("polar", lambda: _same_site(PNA21, 2, ["EXYZ {1} N99", "EADP {1} N99"]))
CASES["p_exyz_p21_s3"] = ("polar", lambda: _same_site(P21, 3, ["EXYZ {1} N99", "EADP {1} N99"]))
CASES["p_exyz_pna21_s3"] = ("polar", lambda: _same_site(PNA21, 3, ["EXYZ {1} N99", "EADP {1} N99"]))
# EADP alone in the same groups (not refused by build)
CASES["p_eadp_p21"] = ("polar", lambda: _make(P21, 2, instructions=["EADP {1} {2}"]))
CASES["p_eadp_pna21"] = ("polar", lambda: _make(PNA21, 2, instructions=["EADP {1} {2}"]))
# the same structures with nothing shared: the control for the two above
CASES["p_plain_p21"] = ("polar", lambda: _make(P21, 2, instructions=[]))
CASES["p_plain_pna21"] = ("polar", lambda: _make(PNA21, 2, instructions=[]))


# ---------------------------------------------------------------- running


def run(name, root=OUT):
    """The takanawa.dev.compare.Comparison of the case `name`; the files stay in root/name."""
    from takanawa.dev import compare
    family, builder = CASES[name]
    ins, hkl = builder()
    return compare.compare(ins, hkl, Path(root) / name, mem="2g")


def summary(name, result):
    from takanawa.dev import compare
    n_compared = sum(r.ok is not None for r in result.rows)
    return "%-28s %3d compared, %d outside%s" % (
        name, n_compared, len(result.failures),
        "" if not result.failures else ": " + "; ".join(
            "%s (%s vs %s)" % (r.item, r.shelxl, r.takanawa) for r in result.failures[:6])
        + ("" if not result.notes or all(n.startswith("DISP") for n in result.notes)
           else " [%s]" % "; ".join(n[:90] for n in result.notes if not n.startswith("DISP"))))


def main(argv):
    from takanawa.dev import compare
    command = argv[0] if argv else "list"
    if command == "list":
        for name, (family, _) in CASES.items():
            print(family, name)
        return 0
    names = argv[1:]
    if names in (["all"], ["tuning"], ["heldout"]):
        names = [n for n, (f, _) in CASES.items() if names == ["all"] or f == names[0]]
    failed = 0
    for name in names:
        try:
            result = run(name)
        except Exception as e:      # noqa: BLE001 - reported, the others go on
            print("%-28s FAILED to run: %s: %s" % (name, type(e).__name__, str(e)[:300]), flush=True)
            failed += 1
            continue
        print(summary(name, result), flush=True)
        (OUT / name).mkdir(parents=True, exist_ok=True)
        (OUT / name / "comparison.md").write_text(compare.format_comparison(result, all_rows=False))
        failed += bool(result.failures)
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
