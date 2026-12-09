"""HFIX on the COD structures of tests/data/cod without their hydrogen atoms (CC0, not used
to work the rules out: the groups come from the AFIX groups of the deposited .res files).
shelxl and takanawa make the same hydrogen atoms: names, order, sof, U, AFIX lines and
positions to 1e-5 in fractional coordinates; those of the CH3 and OH groups with a torsion angle
(AFIX 137, 147) to 0.1 A and those of AFIX 83 not compared (docs/findings/hfix.md).
Two differences stand, each up to its own limit (D47, KNOWN_SEARCH and KNOWN_CONVERGED below):
the CH3 on C7 of COD 2022795 at L.S. 0, and the CH3 groups of COD 2022811 after convergence
(docs/findings/hfix-merge.md).
"""

import math
import warnings
from itertools import permutations

import pytest
from cctbx import uctbx

from takanawa.dev import cifref, compare, shelxl
from takanawa.shelx import build, hfix, insfile, lexer

import hinputs
from test_hfix import groups, hydrogen_atoms, same_atoms, same_groups, stars
from test_stop_read import run_both

pytestmark = [
    pytest.mark.shelxl,
    pytest.mark.skipif(shelxl.find() is None, reason="shelxl not installed"),
]

ALL = sorted(p.stem for p in hinputs.COD.glob("*.cif"))
SEARCHED = 0.10         # A, the torsion angle found from the difference density (D-45)


def check(tmp_path, cod, directory=None, known=None, edit=None):
    ins, hkl, made = hinputs.stripped(cod, directory=directory)
    if edit is not None:
        ins = edit(ins)
    r = run_both(tmp_path, ins, hkl)
    assert stars(r, "takanawa") == stars(r, "shelxl")
    assert r["shelxl"]["res"], "shelxl stopped: %s" % r["shelxl"]["stars"]
    # L.S. 0: the places of the CH3 and OH groups with a torsion angle are those of the search
    # (0.1 A, spec §2 and D-45), the OH of AFIX 83 are not compared (D-46); `known` {H name: limit
    # in A} are the differences that D47 lets stand, each with its own upper bound
    same_groups(r["shelxl"]["res"], r["takanawa"]["res"], searched=SEARCHED,
                cell=hinputs.cell_of(ins), allowed=known)
    # and the list of all the atoms (names, elements, residues, PART), which the groups do not cover
    same_atoms(r["shelxl"]["res"], r["takanawa"]["res"])
    assert len(groups(r["shelxl"]["res"])) == len([g for g in made if g[0] // 10 not in (0, 5, 6, 7, 10, 11)])
    return r, ins


@pytest.mark.parametrize("cod", ALL)
def test_hydrogen_atoms_of_a_cod_structure(tmp_path, cod):
    check(tmp_path, cod)


# ---------------------------------------------------------------- a known difference (D47)

# A second set of COD structures, nothing fitted to them (tests/data/cod/extra, CC0; of the
# set, only 2022795 is kept here).  2022795 is the one the search does not reach: at L.S. 0 the
# hydrogen atoms of the CH3 on C7 are 0.3724 A from shelxl's (the torsion angle of its search
# is not reproduced: docs/findings/hfix-c7-search.md, hfix-initial-map.md).  D47 (2026-10-24,
# the owner) lets this stand as a known difference, up to the observed 0.3724 A and 0.002 A
# for the rounding of the printed coordinates (0.375 A), not as a pass: spec §2 keeps its 0.1 A.
# A larger difference, or any other group beyond 0.1 A, fails; when the difference falls
# below 0.1 A the test warns that the entry is to be taken out.
EXTRA = hinputs.COD / "extra"
KNOWN_SEARCH = {
    "2022795": {"H7A": 0.375, "H7B": 0.375, "H7C": 0.375},
}


def without_restraints(ins):
    return shelxl.edited(ins, drop={"DFIX"})        # the one restraint of 2022795, at L.S. 0


@pytest.mark.parametrize("cod", sorted(KNOWN_SEARCH))
def test_hydrogen_atoms_of_a_cod_structure_with_a_known_search_difference(tmp_path, cod):
    known = KNOWN_SEARCH[cod]

    def edit(ins):
        deposit = cifref.read_deposit(EXTRA / (cod + ".cif"))
        return shelxl.with_disp(without_restraints(ins), deposit.reference.dispersion)

    r, ins = check(tmp_path, cod, directory=EXTRA, known=known, edit=edit)
    a, b = (hydrogen_atoms(r[p]["res"]) for p in ("shelxl", "takanawa"))
    unit_cell = uctbx.unit_cell(hinputs.cell_of(ins))
    for name in known:
        d = unit_cell.distance(a[name][0][:3], b[name][0][:3])
        if d < SEARCHED:
            warnings.warn("%s %s: no longer differs (%.4f A): take it out of KNOWN_SEARCH"
                          % (cod, name, d))


# ---------------------------------------------------------------- after refinement

# D47 (2026-10-24, the owner): the one position after convergence that takanawa does not
# reproduce.  COD 2022811 (C2/m) has its three CH3 groups on the mirror; takanawa's torsion
# angle stays at the symmetric start that the search and the numerical stabilisation (D-50) leave
# it at, shelxl's leaves it (docs/findings/hfix-projection-resume.md, hfix-merge.md).  {H name:
# the largest by-name distance in A that is let stand}: the observed distance and 0.002 A for the
# rounding of the printed coordinates, rounded up to 0.001 A.  Not a pass (spec §2 keeps
# 0.001 A); a name beyond its limit, or any other hydrogen atom beyond 0.001 A, fails, and a name
# that no longer differs gives a warning to take it out.
KNOWN_CONVERGED = {
    "2022811": {"H2A": 1.510, "H2B": 1.510, "H2C": 1.510,      # observed 1.5078, 1.5075, 1.5070
                "H3A": 1.749, "H3B": 1.749, "H3C": 1.749,      # 1.7464, 1.7469, 1.7466
                "H4A": 0.379, "H4B": 0.378, "H4C": 0.379},     # 0.3762, 0.3751, 0.3767
}

CYCLES = 15             # enough for every structure to converge (L.S. 10 and 20 give the same)
CONVERGED = 0.001       # A: the riding hydrogen atoms of a refined structure (spec §2)


def hydrogen_sites(res, cell):
    unit_cell = uctbx.unit_cell(cell)
    out = {}
    for name, (values, afix) in hydrogen_atoms(res).items():
        out[name] = (unit_cell.orthogonalize(values[:3]), afix)
    return out


def torsion_groups(res):
    """[(AFIX mn, the parent's fractional site, {H name: fractional site})] of the AFIX 13 and 14
    groups of a .res; the parent is the last atom that is not hydrogen before the AFIX line."""
    sfac, parent, out, current = None, None, [], None
    for r in lexer.lex(res):
        if r.kind == lexer.INSTRUCTION and r.keyword == "END":
            break
        if r.kind == lexer.INSTRUCTION and r.keyword == "SFAC":
            sfac = [w.upper() for w in r.words]
        elif r.kind == lexer.INSTRUCTION and r.keyword == "AFIX":
            mn = int(float(r.words[0])) if r.words else 0
            current = (mn, parent, {}) if mn // 10 in (13, 14) else None
            if current:
                out.append(current)
        elif r.kind == lexer.ATOM:
            site = [float(w) for w in r.words[1:4]]
            if sfac[int(r.words[0]) - 1] != "H":
                parent = site
            elif current is not None:
                current[2][r.keyword] = site
    return out


def distance(unit_cell, a, b):
    """The distance (A) between two fractional sites, up to a lattice translation."""
    delta = [x - y for x, y in zip(a, b)]
    return math.dist((0, 0, 0), unit_cell.orthogonalize([d - round(d) for d in delta]))


def same_up_to_symmetry(a, b, space_group, unit_cell, tolerance=CONVERGED):
    """The approved exception for a complete CH3 group on a mirror: one mirror operation
    fixes the parent and matches the whole set of hydrogen positions.  Identity operations,
    translations, rotations and inversions cannot excuse hydrogen atoms with other names."""
    if (a[0] != b[0] or a[0] // 10 != 13 or len(a[2]) != 3 or len(b[2]) != 3
            or set(a[2]) != set(b[2]) or distance(unit_cell, a[1], b[1]) >= tolerance):
        return False
    for op in space_group.all_ops():
        if op.r().type() != -2:
            continue            # crystallographic rotation type -2 is a mirror
        if any(distance(unit_cell, tuple(op * tuple(parent)), parent) >= tolerance
               for parent in (a[1], b[1])):
            continue            # not a symmetry operator of the parent's site
        moved = [tuple(op * tuple(site)) for site in b[2].values()]
        if any(all(distance(unit_cell, site, m) < tolerance
                   for site, m in zip(a[2].values(), ordered))
               for ordered in permutations(moved)):
            return True
    return False


@pytest.mark.slow
@pytest.mark.parametrize("cod", ALL)
def test_hydrogen_atoms_of_a_cod_structure_after_refinement(tmp_path, cod):
    # HFIX on the structure without its hydrogen atoms, 15 cycles: the CH3 and OH groups of AFIX
    # 137 and 147 refine their torsion angle and end where shelxl's are to 0.001 A.  Both get
    # the DISP that shelxl uses (spec §2): without it the heavy atoms differ by 0.001 A and
    # the torsion angles follow
    ins, hkl, made = hinputs.stripped(cod, ls_cycles=CYCLES)
    ins = shelxl.with_disp(ins, compare.learn_disp(ins, hkl, tmp_path / "disp", "x", mem="2g"))
    (tmp_path / "run").mkdir()
    r = run_both(tmp_path / "run", ins, hkl)
    assert stars(r, "takanawa") == stars(r, "shelxl")
    expected_groups = [g for g in made if g[0] // 10 in hfix.H_PER_GROUP]
    # Count the written heavy atoms and HFIX groups independently of the reader's expansion.
    expected_atoms = sum(r.kind == lexer.ATOM for r in lexer.lex(ins)) + sum(
        hfix.H_PER_GROUP[mn // 10] for mn, _ in expected_groups)
    expected_elements = [a.element.upper() for a in insfile.read(ins).atoms]
    for program in ("shelxl", "takanawa"):
        assert r[program]["res"], (program, r[program]["stars"])
        atoms = insfile.read(r[program]["res"]).atoms
        assert len(atoms) == expected_atoms
        assert [a.element.upper() for a in atoms] == expected_elements
        assert len(groups(r[program]["res"])) == len(expected_groups)
    cell = hinputs.cell_of(ins)
    a, b = (hydrogen_sites(r[p]["res"], cell) for p in ("shelxl", "takanawa"))
    assert sorted(a) == sorted(b)
    in_group = {name for _, _, group in torsion_groups(r["shelxl"]["res"]) for name in group}
    far = {}
    for name in a:
        d = sum((x - y) ** 2 for x, y in zip(a[name][0], b[name][0])) ** 0.5
        if d >= CONVERGED and name not in in_group:
            far[name] = (a[name][1], d)
    # Compare by name; only a complete CH3 group on a mirror has the approved exception.
    unit_cell = uctbx.unit_cell(cell)
    space_group = build.crystal_symmetry(insfile.read(ins)).space_group()
    ta, tb = (torsion_groups(r[p]["res"]) for p in ("shelxl", "takanawa"))
    assert len(ta) == len(tb) == sum(mn // 10 in (13, 14) for mn, _ in made)
    for ga, gb in zip(ta, tb):
        assert ga[0] == gb[0] and set(ga[2]) == set(gb[2])
        by_name = max(distance(unit_cell, ga[2][n], gb[2][n]) for n in ga[2])
        if by_name >= CONVERGED and not same_up_to_symmetry(ga, gb, space_group, unit_cell):
            far.update({n: (ga[0], distance(unit_cell, ga[2][n], gb[2][n])) for n in ga[2]})
    # D47: the names in KNOWN_CONVERGED may differ up to their own limit, no further
    known = KNOWN_CONVERGED.get(cod, {})
    unexpected = {n: (mn, round(d, 4), known.get(n)) for n, (mn, d) in far.items()
                  if n not in known or d >= known[n]}
    assert not unexpected, "hydrogen atoms beyond 0.001 A (AFIX, A, limit):\n" + "\n".join(
        "%-5s %s %.6f %s" % (n, *v[:1], far[n][1], v[2]) for n, v in sorted(unexpected.items()))
    for name in known:
        if name not in far:
            warnings.warn("%s %s: no longer differs: take it out of KNOWN_CONVERGED" % (cod, name))
