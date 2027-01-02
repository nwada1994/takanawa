"""The refinement model handed to takanawa.refine, and the pieces of model
building shared by the builders."""

from __future__ import annotations

import itertools
from dataclasses import dataclass, field

import smtbx.refinement.constraints as smtbx_constraints
import smtbx.refinement.constraints.geometrical.hydrogens as smtbx_hydrogens
import smtbx.utils
from smtbx.refinement.constraints.rigid import rigid_riding_expandable_group

from . import bonds, dispersion_table, sfac
from .constraints import (
    bonded_atoms, rigid_pivoted_rotatable_group_with_symmetry, rigid_riding_group_without_axis,
    rigid_rotatable_expandable_group_listed)

# Atoms closer than this to one of their own symmetry equivalents are put on
# the special position.  iotbx's default of 0.5 A snapped a riding H 0.18 A from
# a 2-fold axis onto it, which SHELXL (SPEC default 0.2) did not
# (docs/findings/special-positions.md).
MIN_DISTANCE_SYM_EQUIV = 0.2


@dataclass
class FreeVariableLink:
    """occupancy(scatterer) = a * (fv + b), with fv = FVAR number `number`."""
    number: int
    scatterer: int
    a: float
    b: float

    def value_from(self, occupancy):
        return occupancy / self.a - self.b


@dataclass
class AfixGroup:
    mn: int
    line: int               # 1-based line number of the AFIX instruction
    kind: str               # 'riding_h', 'riding', 'rigid', 'rotating', 'fixed',
                            # 'idealise_only'
    pivot: int | None       # atom the group rides on / rotates about
    atoms: list[int] = field(default_factory=list)
    sizeable: bool = False
    # n = 0, 1, 2 and the hydrogen atoms have no coordinates: they are put where the group
    # with n = 3 has them, and then are not constrained (hydrogens.py, docs/findings/hfix.md §4)
    placed: bool = False

    @property
    def m(self):
        return self.mn // 10

    @property
    def n(self):
        return self.mn % 10


@dataclass
class ShelxModel:
    res_text: str
    xray_structure: object
    constraints: list
    restraints_manager: object
    weighting: dict                 # WGHT a..f
    temperature: float              # Celsius
    wavelength: float
    conformer_indices: object
    sym_excl_indices: object
    free_variables: list[float]     # FVAR values as read; [0] is the scale
    free_variable_links: dict[int, FreeVariableLink]
    reflection_settings: dict       # MERG, OMIT, SHEL, HKLF as read
    disp: dict[str, tuple[float, float]]
    afix_groups: list[AfixGroup]
    cif_labels: list[str]           # label as SHELXL writes it in a CIF
    notes: list[str] = field(default_factory=list)
    ins: object = None              # takanawa.shelx.insfile.InsFile, if built from it
    # where the f', f'' of each type without DISP came from: "caller", "iucr" or "sasaki" (apply_dispersion)
    disp_sources: dict[str, str] = field(default_factory=dict)
    # what the takanawa command must refuse (spec §5) but only the built
    # model shows; development tools may go on with it
    unsupported: list[str] = field(default_factory=list)
    # hydrogen atom (index) -> the conformer that its group takes in the connectivity table, where smtbx would count other bonds than
    # SHELXL does for the PART of the atom (hydrogens.check_riding_groups; bonds.indices_for_riding)
    riding_conformers: dict = field(default_factory=dict)
    # the groups with a torsion angle whose parent has bonds that they do not count (torsion_axis.TurningGroup): where one of these bonds
    # is the nearest of the parent, SHELXL takes the derivative of the angle from a turn about it
    turning: tuple = ()
    # the first atom of each AFIX 7 or 8 whose parent is bonded to nothing: its torsion angle is a parameter that SHELXL counts and that
    # nothing moves (`add_group_constraints`)
    idle_torsions: list = field(default_factory=list)
    # a line for each torsion angle whose axis takanawa takes by its own rule, the bonds of the parent being equally long
    axis_warnings: tuple = ()
    # the hydrogen atoms that takanawa placed (written 0 0 0, in a PART of 0 or above): the model has them on general positions, their
    # place in the CIF is judged where they are (cif_writer.atoms)
    placed_hydrogens: frozenset = frozenset()

    distance_restraints: tuple = ()
    sadi_restraints: tuple = ()
    chiv_restraints: tuple = ()
    flat_restraints: tuple = ()
    sump_restraints: tuple = ()
    delu_restraints: tuple = ()
    similar_adp_restraints: tuple = ()

    def connectivity_table(self):
        """The bonds smtbx finds, without those SHELXL does not count on the parents of
        hydrogen groups (bonds.py)."""
        conformers, exclusions = bonds.indices_for_riding(self)
        table = smtbx.utils.connectivity_table(
            self.xray_structure,
            conformer_indices=conformers,
            sym_excl_indices=exclusions,
            radii=sfac.radii_by_type(self.ins))
        if self.ins is not None:
            bonds.add_bound(table, [a.part for a in self.ins.atoms], bonds.bind_pairs(self.ins))
            bonds.exclude_negative_symmetry(table, [a.part for a in self.ins.atoms])
        bonds.prune(self.afix_groups, table, None if self.ins is None else [a.part for a in self.ins.atoms],
                    () if self.ins is None else bonds.bind_pairs(self.ins))
        return table

    def bond_table(self):
        """Source-aware heavy-atom graph for native restraint generation.

        Riding geometry keeps connectivity_table until its separate parity
        checks justify a change. Do not reuse a graph after moving the atoms.
        """
        from . import connectivity
        if self.ins is None:
            raise ValueError('Native connectivity requires the source atom records')
        return connectivity.build(self.ins, self.xray_structure)


# A: with CONN, BIND or FREE, the atom that an AFIX 7 or 8 (m = 0) turns about must be this much nearer than every other bonded one
ROTATING_AXIS_MARGIN = 0.01
# A: two bonds that differ by less are equally long for the axis of an AFIX 7 or 8, where the choice is that of the rounding (a bond
# that another group pruned is given back where it is no further than that than the bonds left: `_bonds_to_turn_about`)
AXIS_TIE = 0.001
# AFIX m for which smtbx has a riding-hydrogen geometry
RIDING_H_AFIX_M = {1, 2, 3, 4, 8, 9, 13, 14, 15, 16}
RIDING_H_CONSTRAINTS = {
    1: "tertiary_xh_site",
    2: "secondary_xh2_sites",
    3: "staggered_terminal_tetrahedral_xh3_sites",
    4: "secondary_planar_xh_site",
    8: "terminal_tetrahedral_xh_site",
    9: "terminal_planar_xh2_sites",
    13: "terminal_tetrahedral_xh3_sites",
    14: "terminal_tetrahedral_xh_site",
    15: "polyhedral_bh_site",
    16: "terminal_linear_ch_site",
}
# AFIX m that only idealise geometry before the first cycle; for a refined
# .res the coordinates already have that geometry
FITTED_GROUP_M = {5, 6, 7, 10, 11}


def afix_kind(mn):
    """How an AFIX mn group is refined (docs/findings/afix.md)."""
    m, n = divmod(mn, 10)
    if m == 12:
        raise NotImplementedError("AFIX %d (disordered methyl, m=12)" % mn)
    if n == 0:
        return "idealise_only"     # geometry set before the first cycle only
    if n in (1, 2):
        return "fixed"
    if m in RIDING_H_AFIX_M and n in (3, 4, 7, 8):
        return "riding_h"
    if n in (6, 9) and (m == 0 or m in FITTED_GROUP_M or m > 16):
        return "rigid"
    if m == 0 and n in (3, 4):
        return "riding"
    if m == 0 and n in (7, 8):
        return "rotating"
    raise NotImplementedError("AFIX %d" % mn)


def disp_fallback(element, wavelength):
    """(f', f'', source) of an element without DISP (spec §6.3).  Within 0.01 A of Cu, Mo or Ag K-alpha, as far as
    policy gives no warning for the wavelength, the values of International Tables Vol. C, Table 4.2.6.8, source
    "iucr" (dispersion_table); else, and for an element that the table does not have, those of Sasaki's table at
    the wavelength, source "sasaki".  Sasaki's table ends at about 0.1 and 2.9 A: beyond it (electrons), the values of
    Mo K-alpha, as SHELXL takes them there, source "mo"."""
    name = element.rstrip("0123456789+-")     # (the tables have elements; an ion of a short SFAC line, O2-, has its element's)
    for radiation, standard in dispersion_table.WAVELENGTHS.items():
        if not abs(wavelength - standard) > 0.01:
            values = dispersion_table.TABLES[radiation].get(name)
            if values is not None:
                return values[0], values[1], "iucr"
    from cctbx.eltbx import sasaki
    try:
        fp_fdp = sasaki.table(element).at_angstrom(wavelength)
    except (RuntimeError, ValueError):     # e.g. no entry for H
        return 0.0, 0.0, "sasaki"
    if not (fp_fdp.is_valid_fp() and fp_fdp.is_valid_fdp()):      # cctbx gives -9999 outside the table
        return (*dispersion_table.TABLES["Mo"].get(name, (0.0, 0.0)), "mo")
    return fp_fdp.fp(), fp_fdp.fdp(), "sasaki"


# what the note of an element without DISP calls the source of its f' and f''
DISPERSION_SOURCE_NAMES = {"iucr": "International Tables Vol C 4.2.6.8", "sasaki": "Sasaki",
                           "mo": "Mo K-alpha (no table at this wavelength)"}


def apply_dispersion(xray_structure, disp, disp_defaults, wavelength, notes, sources=None):
    """f', f'' from DISP; else from disp_defaults; else from disp_fallback.  `sources`, a dict, gets for each type
    of the structure that is not in `disp` where its values came from: "caller", "iucr" or "sasaki"."""
    disp = dict(disp)
    for sc in xray_structure.scatterers():
        values = disp.get(sc.scattering_type)
        if values is None:
            values = disp_defaults.get(sc.scattering_type) if disp_defaults else None
            if values is not None:
                source = "caller"
                notes.append("no DISP for %s; using f'=%.4f f''=%.4f given by "
                             "the caller" % (sc.scattering_type, *values))
            else:
                *values, source = disp_fallback(sc.scattering_type, wavelength)
                values = tuple(values)
                notes.append("no DISP for %s; using %s f'=%.4f f''=%.4f"
                             % (sc.scattering_type, DISPERSION_SOURCE_NAMES[source], *values))
            if sources is not None:
                sources[sc.scattering_type] = source
        disp[sc.scattering_type] = values
        sc.fp, sc.fdp = values
        sc.flags.set_use_fp_fdp(True)
    return disp


def _bonds_to_turn_about(model, g, candidates, axes):
    """The atoms that an AFIX 7 or 8 (the group `g`, m = 0) can turn about, [(atom, operation)], from the bonds of smtbx's row of the
    parent (`candidates`) and those of SHELXL that are not F (`axes`, of `HeavyAtoms.neighbours`: nearest first).  SHELXL never turns
    about a hydrogen atom: of hydrogen and fluorine atoms only, it does not turn the group.  And smtbx's row has lost the bonds that the
    group of the other atom does not count (`bonds.prune`): one that is no atom of the group is given back, where it is not further (by
    AXIS_TIE) than every bond of the row that is not to F.  Where the only bonds outside the group are to H atoms and SHELXL turns about
    an atom of the group (CHCl3 written as such a group), takanawa keeps the bonds to the H atoms."""
    xs = model.xray_structure
    scatterers, uc = xs.scatterers(), xs.unit_cell()

    def site(j, op):
        return op * scatterers[j].site

    others = [(j, op) for j, op in candidates if scatterers[j].scattering_type not in ('H', 'D')]
    if not axes:
        return [] if len(others) < len(candidates) else others
    if len(others) > 1:
        return others
    nearest = min((uc.distance(scatterers[g.pivot].site, site(j, op)) for j, op in others
                   if scatterers[j].element_symbol() != 'F'), default=None)
    given = list(others)
    for distance, _, j, op in axes:
        if (j not in g.atoms and (nearest is None or distance < nearest + AXIS_TIE)
                and not any(k == j and uc.distance(site(j, op), site(j, other)) < 0.01 for k, other in others)):
            given.append((j, op))
    return given or candidates


def add_group_constraints(model, groups, heavy=None):
    """Constraints for AFIX groups other than riding hydrogens.  `heavy`: the model's hydrogens.HeavyAtoms, whose bonds are those that
    CONN, BIND and FREE edit, or None."""
    scatterers = model.xray_structure.scatterers()
    connectivity = None
    for g in groups:
        if g.kind in ("riding_h", "idealise_only"):
            continue
        if g.kind == "fixed":
            for i in g.atoms:
                f = scatterers[i].flags
                f.set_grad_occupancy(False)
                f.set_grad_u_iso(False)
                f.set_grad_u_aniso(False)
                if g.n == 1:
                    f.set_grad_site(False)
        elif g.kind == "rigid":
            if len(g.atoms) < 2:
                raise ValueError("AFIX %d at line %d: rigid group needs at least "
                                 "two atoms" % (g.mn, g.line))
            g.pivot = g.atoms[0]
            model.constraints.append(rigid_rotatable_expandable_group_listed(
                center=g.pivot, ind_sequence=tuple(g.atoms[1:]),
                sizeable=g.sizeable, rotatable=True))
        elif g.kind == "riding":
            model.constraints.append(rigid_riding_expandable_group(
                center=g.pivot, ind_sequence=tuple(g.atoms), sizeable=g.sizeable))
        elif g.kind == "rotating":
            # SHELXL turns the group about the bond from the parent to the nearest atom bonded to it that is not F, the atoms of the group
            # among them, and does not turn it where there is none; takanawa turns about no atom of the group, and says so where the two
            # may differ (docs/findings/cif-inputs.md, 2.7)
            # `HeavyAtoms` has no H atom: a group whose parent is one takes the bond of smtbx's row
            around = heavy if heavy is not None and g.pivot in heavy.new else None
            axes = [] if around is None else [t for t in around.neighbours(g.pivot) if scatterers[t[2]].element_symbol() != 'F']
            if around is not None and g.pivot in around.edited:
                # (the table that CONN, BIND and FREE edit).  Atoms of the group among the bonded ones: the one other atom, if there is
                # just one
                outside = [t for t in axes if t[2] not in g.atoms]
                why = None
                if len(outside) == 1 and len(axes) > 1:
                    candidates = [(t[2], t[3]) for t in outside]
                elif axes and axes[0][2] in g.atoms:
                    why = 'the nearest atom bonded to it that is not F is %s of the group' % scatterers[axes[0][2]].label
                elif len(axes) > 1 and axes[1][0] - axes[0][0] < ROTATING_AXIS_MARGIN:
                    why = 'the two nearest atoms bonded to it that are not F, %s and %s, are within %g A of the same distance' % (
                        scatterers[axes[0][2]].label, scatterers[axes[1][2]].label, ROTATING_AXIS_MARGIN)
                else:
                    candidates = [(t[2], t[3]) for t in axes[:1]]
                if why:
                    model.unsupported.append('takanawa has not verified AFIX %d on %s (line %d) with CONN, BIND or FREE where %s'
                                             % (g.mn, scatterers[g.pivot].label, g.line, why))
                    continue
            else:
                if connectivity is None:
                    connectivity = model.connectivity_table()
                candidates = bonded_atoms(connectivity, g.pivot, set(g.atoms))
                if around is not None:
                    candidates = _bonds_to_turn_about(model, g, candidates, axes)
            if not candidates and around is not None and not axes:
                warning = around.idle_axis_warning(model, g)
                if warning:
                    model.axis_warnings += (warning,)
                model.constraints.append(rigid_riding_group_without_axis(
                    center=g.pivot, ind_sequence=tuple(g.atoms), sizeable=g.sizeable))
                model.idle_torsions.append(g.atoms[0])
                continue
            if len(candidates) != 1:
                raise ValueError(
                    "AFIX %d at line %d: %s must be bonded to exactly one other "
                    "atom, found %s" % (
                        g.mn, g.line, scatterers[g.pivot].label,
                        [(scatterers[j].label, str(op)) for j, op in candidates]))
            (j, op), = candidates
            warning = None if around is None else around.rotating_axis_warning(model, g, j, op, axes)
            if warning:
                model.axis_warnings += (warning,)
            model.constraints.append(rigid_pivoted_rotatable_group_with_symmetry(
                pivot=g.pivot, pivot_neighbour=j, pivot_neighbour_op=op,
                ind_sequence=tuple(g.atoms), sizeable=g.sizeable, rotatable=True))


def align_riding_hydrogen_order(model):
    """Give each riding hydrogen the ideal position nearest to its input one.

    smtbx fills the positions of a CH2/CH3 group in an order of its own, so
    H1A of the .res may be put where SHELXL has H1B (same set of positions,
    labels swapped; docs/findings/riding-hydrogens.md).  The ideal positions
    are computed once and the hydrogens of each group reordered so that the
    sum of distances to the input positions is smallest.  Returns the number
    of groups reordered.
    """
    xs = model.xray_structure
    groups = [c for c in model.constraints
              if isinstance(c, smtbx_hydrogens.hydrogens)
              and len(c.constrained_site_indices) > 1]
    if not groups:
        return 0
    trial = xs.deep_copy_scatterers()
    conformers, exclusions = bonds.indices_for_riding(model)
    connectivity = smtbx.utils.connectivity_table(
        trial, conformer_indices=conformers, sym_excl_indices=exclusions, radii=sfac.radii_by_type(model.ins))
    if model.ins is not None:
        bonds.add_bound(connectivity, [a.part for a in model.ins.atoms], bonds.bind_pairs(model.ins))
        bonds.exclude_negative_symmetry(connectivity, [a.part for a in model.ins.atoms])
    reparametrisation = smtbx_constraints.reparametrisation(
        trial, model.constraints, connectivity, temperature=model.temperature)
    reparametrisation.linearise()
    reparametrisation.store()
    uc = xs.unit_cell()
    reordered = 0
    for c in groups:
        indices = list(c.constrained_site_indices)
        given = [xs.scatterers()[i].site for i in indices]
        if all(site == (0, 0, 0) for site in given):
            continue
        ideal = [trial.scatterers()[i].site for i in indices]
        n = len(indices)
        best = min(itertools.permutations(range(n)), key=lambda perm: sum(
            uc.distance(ideal[k], given[perm[k]]) for k in range(n)))
        if list(best) != list(range(n)):
            c.constrained_site_indices = tuple(indices[best[k]] for k in range(n))
            reordered += 1
    return reordered
