"""Build the smtbx refinement model from an .ins/.res file read by takanawa.

takanawa.shelx.insfile resolves what the file says; this module turns it into
an xray.structure, smtbx constraints, weights and reflection settings.

Supported restraint rows are compiled by takanawa; see docs/spec.md section 6.7.
"""

from __future__ import annotations

import warnings
from itertools import combinations
from time import perf_counter

import iotbx.builders
import numpy as np
import scitbx.math
from cctbx import adptbx, crystal, sgtbx, uctbx, xray
from cctbx.array_family import flex
from cctbx.eltbx import xray_scattering
from smtbx.refinement.constraints import ConflictingConstraintWarning, reparametrisation
from smtbx.refinement.constraints.adp import shared_u, u_iso_proportional_to_pivot_u_eq
from smtbx.refinement.constraints.geometrical.hydrogens import hydrogens as hydrogen_constraint
from smtbx.refinement.constraints.occupancy import occupancy_pair_affine_constraint
from smtbx.refinement.constraints.rigid import rigid_rotatable_expandable_group
from smtbx.refinement.constraints.site import shared_site

from . import afix_shapes, bonds, connectivity, hfix, hydrogens, insfile, lexer, restraints, sfac
from .constraints import riding_hydrogen_type
from .model import (
    MIN_DISTANCE_SYM_EQUIV, RIDING_H_CONSTRAINTS, AfixGroup, FreeVariableLink,
    ShelxModel, add_group_constraints, afix_kind, apply_dispersion)

# Instructions read but not applied yet
NOT_APPLIED = {
    "BLOC", "NCSY", "BUMP", "MOVE", "SPEC",
    "FRAG", "NEUT", "STIR", "ANSC", "ANSR",
    "WIGL", "PRIG", "LAUE",
}
IDENTITY = (1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0)


def crystal_symmetry(ins):
    group = sgtbx.space_group()
    if ins.latt > 0:
        group.expand_inv(sgtbx.tr_vec((0, 0, 0)))
    group.expand_conventional_centring_type("*PIRFABC"[abs(ins.latt)])
    for symm in ins.symm:
        # shelxl reads a SYMM line that ends with a comma (some programs write them so)
        group.expand_smx(sgtbx.rt_mx("".join(symm.split()).rstrip(",")))
    return crystal.symmetry(unit_cell=uctbx.unit_cell(ins.cell),
                            space_group=group)


def _round_fraction(x):
    """As iotbx does for occupancies: nearest simple fraction, 5 decimals."""
    r = scitbx.math.continued_fraction.from_real(x, eps=1e-5).as_rational()
    return round(r.numerator() / r.denominator(), 5)


def _scatterer(ins, atom, xs, notes):
    fvar = ins.fvar
    site = [c.value(fvar) for c in atom.site]
    occupancy = atom.sof.value(fvar)
    label = atom.name
    scattering_type = xray_scattering.get_standard_label(atom.element, exact=True)
    if atom.is_isotropic:
        factor = atom.riding_u_factor
        if factor is not None:
            ref = xs.scatterers()[atom.u_reference]
            u = factor * ref.u_iso_or_equiv(xs.unit_cell())
        else:
            u = atom.u[0].value(fvar)
    else:
        u11, u22, u33, u23, u13, u12 = (c.value(fvar) for c in atom.u)
        u = adptbx.u_cif_as_u_star(xs.unit_cell(), (u11, u22, u33, u12, u13, u23))
    sc = xray.scatterer(label=label, site=site, occupancy=occupancy, u=u,
                        scattering_type=scattering_type)
    f = sc.flags
    site_kinds = [c.kind for c in atom.site]
    if any(k == "free" for k in site_kinds):
        f.set_grad_site(True)
    if any(k in ("fv", "fv_minus_1") for k in site_kinds):
        notes.append("%s: coordinates tied to free variables are refined freely"
                     % atom.label)
    if atom.sof.kind in ("free", "fv", "fv_minus_1"):
        f.set_grad_occupancy(True)
    u_kinds = [c.kind for c in atom.u]
    if f.use_u_iso():
        if u_kinds[0] not in ("fixed", "zero"):
            f.set_grad_u_iso(True)
    elif any(k not in ("fixed", "zero") for k in u_kinds):
        f.set_grad_u_aniso(True)
    return sc


def _free_variable_constraints(ins, xs):
    """One reference atom per free variable; every other atom using the same
    free variable is tied to it directly (docs/findings/occupancy-chain.md)."""
    by_fv = {}
    for atom in ins.atoms:
        sof = atom.sof
        if sof.kind not in ("fv", "fv_minus_1"):
            continue
        weight = xs.scatterers()[atom.index].weight_without_occupancy()
        a = _round_fraction(sof.p / weight)
        b = 0 if sof.kind == "fv" else -1
        by_fv.setdefault(sof.free_variable, []).append((a, b, atom.index))
    links, constraints = {}, []
    for number, entries in by_fv.items():
        a0, b0, i0 = next((e for e in entries if e[1] == 0), entries[0])
        links[number] = FreeVariableLink(number, i0, a0, b0)
        for a1, b1, i1 in entries:
            if i1 != i0:
                constraints.append(occupancy_pair_affine_constraint(
                    scatterer_indices=(i0, i1),
                    linear_form=((1 / a0, -1 / a1), b0 - b1)))
    return links, constraints


def _shared_constraints(ins):
    """smtbx sharing of EXYZ sites and EADP displacement parameters (ins.shared_sites and
    ins.shared_u; shared.py).  The first atom of a group is the reference.  A U is shared also
    where nothing of it is refined: without the constraint, smtbx would average the U of an atom on a
    special position over its site, and the atom would no longer have the U of the first one."""
    out = [shared_site(ind_sequence=tuple(group)) for group in ins.shared_sites]
    out.extend(shared_u(ind_sequence=tuple(group)) for group in ins.shared_u)
    return out


def _polar_origin_with_shared_sites(ins, model):
    """EXYZ in a space group whose origin floats along a polar axis.  On the mixed sites tried, the
    coordinates and su along the polar axis do not agree with SHELXL's, and the controls without EXYZ
    differ in the same way (I-9); the cause is not checked (docs/findings/eadp-exyz.md).  Refused,
    not verified."""
    if not ins.shared_sites:
        return []
    group = model.xray_structure.space_group()
    if not sgtbx.structure_seminvariants(group).select(discrete=False).vectors_and_moduli():
        return []
    return ["takanawa does not support EXYZ in a polar space group: the form is not verified (the "
            "origin floats along the polar axis, and on the mixed sites tried the values along that "
            "axis differ from shelxl's)"]


def _fixed_atoms_not_verified(ins, model, groups):
    """Fixed atoms whose form is not verified, with L.S. or CGLS cycles (step L-6o, docs/findings/
    listing-diagnostics.md, section 14.5).  (1) An atom whose three coordinates are fixed by the sign (10 + x) and
    whose site an AFIX constraint moves (a riding H, a rotating group, a placed H, a rigid group after its pivot):
    takanawa's refinement stops with a KeyError in the parameter names, in any space group, so it is refused here
    as an error named after the form.  (2) In a polar space group, fixed atoms of occupancy 0 alone: they scatter
    nothing and hold no origin of the polar axes (listing_values.fixes_origin), so the origin is not verified."""
    if not (ins.ls_cycles or 0) > 0:
        return []
    moved = set()
    for g in groups:
        if g.kind in ("riding_h", "riding", "rotating") or g.placed:
            moved.update(g.atoms)
        elif g.kind == "rigid":
            moved.update(g.atoms[1:])       # the first atom of a rigid group is its pivot
    fixed = [a for a in ins.atoms if insfile.all_coordinates_fixed(a)]
    out = []
    moved_fixed = [a for a in fixed if a.index in moved]
    if moved_fixed:
        out.append("takanawa does not support a fully fixed atom that an AFIX constraint moves (%s) with L.S. or CGLS: "
                   "the form is not verified" % ", ".join(a.label for a in moved_fixed))
    group = model.xray_structure.space_group()
    polar = bool(sgtbx.structure_seminvariants(group).select(discrete=False).vectors_and_moduli())
    if polar and fixed and all(insfile.zero_occupancy_fixed(a, ins.fvar) for a in fixed):
        out.append("takanawa does not support fully fixed atoms of occupancy 0 (%s) as the only fixed atoms in a polar "
                   "space group with L.S. or CGLS: they hold no origin and the form is not verified"
                   % ", ".join(a.label for a in fixed))
    return out


def _conflicting_constraints(model):
    """smtbx keeps the first of two constraints that set the same parameter and drops the other one
    with a ConflictingConstraintWarning (a UserWarning; the run goes on).  The shared sites and U are
    registered first (above), so a constraint of another kind on one of their parameters would be
    dropped with only that warning: here it is a refusal, named in model.unsupported (step 21,
    docs/findings/eadp-exyz.md).  smtbx counts the second and later atoms of a shared group only, so
    the first atom is not checked here; policy refuses the first atom's other constraints that it
    knows of instead: an AFIX group atom (EADP and EXYZ), a riding U and a negative free variable in
    a U (EADP) (policy._check_shared)."""
    # on a copy: building the reparametrisation sets the flags of the scatterers, which the checks of
    # refine read as the model's
    trial = model.xray_structure.deep_copy_scatterers()
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always", ConflictingConstraintWarning)
        reparametrisation(trial, model.constraints, model.connectivity_table(),
                          temperature=model.temperature)
    return ["takanawa does not support a %s that sets parameters another constraint already sets"
            % w.message.constraint_type.__name__
            for w in caught if issubclass(w.category, ConflictingConstraintWarning)]


def _written_shares(ins, cs):
    """{atom: share of the general multiplicity of the site where it is written} for the atoms of the EXYZ
    groups after the first, and `written_at` of them.  SHELXL works out the sof 11 of an atom from where it
    is written (10.5 on a mirror, 11 on a general position), although the atom is moved to the first atom's
    place and takes its coordinates and, by EADP, its U (docs/findings/eadp-special.md).  A sof left out is
    the same 11.  A negative PART atom has no special position."""
    settings = crystal.special_position_settings(crystal_symmetry=cs,
                                                 min_distance_sym_equiv=MIN_DISTANCE_SYM_EQUIV)
    order_z = cs.space_group().order_z()
    shares = {}
    for group in ins.shared_sites:
        for i in group[1:]:
            atom = ins.atoms[i]
            if atom.part >= 0:
                atom.written_at = ins.shared_sites_written[i]
                if atom.sof_from == "default":
                    atom.sof_from = "atom"      # written out in the .res as the 11 it stands for
                shares[i] = settings.site_symmetry(atom.written_at).multiplicity() / order_z
    return shares


def _distances_within_shared_sites(ins, model):
    """A distance between two atoms of one EXYZ group is 0 and has no direction: the restraint
    (DFIX, DANG, SADI, SAME) has no derivative, and SHELXL's answer is not verified."""
    group_of = {i: k for k, g in enumerate(ins.shared_sites) for i in g}
    if not group_of:
        return []
    pairs = [(d.atoms, d.record) for d in model.distance_restraints]
    pairs += [(pair, g.record) for g in model.sadi_restraints for pair in g.pairs]
    messages = []
    for (a, b), record in pairs:
        if a.index in group_of and group_of[a.index] == group_of.get(b.index) \
                and a.operation == b.operation:
            messages.append('takanawa does not support a distance restraint between atoms that '
                            'share their coordinates by EXYZ (%s and %s, line %d)'
                            % (ins.atoms[a.index].label, ins.atoms[b.index].label,
                               getattr(record, 'first_line', 0)))
    return sorted(set(messages))


def _on_one_site(xs, a, b):
    """Whether two references (index and symmetry operation) of a restraint are at one point, their distance
    at most connectivity.SAME_SITE.  The images are those restraints.distance_and_gradient evaluates."""
    sites = xs.scatterers()
    orth = np.array(xs.unit_cell().orthogonalization_matrix()).reshape(3, 3)
    point_a = np.array(sgtbx.rt_mx(a.operation) * sites[a.index].site)
    point_b = np.array(sgtbx.rt_mx(b.operation) * sites[b.index].site)
    return float(np.linalg.norm(orth @ (point_a - point_b))) <= connectivity.SAME_SITE


def _restraints_on_one_site(ins, xs, model):
    """DELU, RIGU, DFIX, DANG, SADI and SAME with two atoms on one site.  Their distance has no direction: the
    rows stop with a ValueError ('pair has zero separation', 'coincident selected atom images'), or a named
    DELU or RIGU pair is left out without a word.  They are refused by name, as the EXYZ distances are
    (_distances_within_shared_sites); what shelxl does with them is not checked.  A DELU or RIGU that names
    two such atoms is refused, and so is a compiled pair of them (an unnamed DELU or RIGU, or a pair that
    goes through a third atom).  A one-distance SADI group makes no rows and is not refused."""
    group_of = {i: k for k, g in enumerate(ins.shared_sites) for i in g}
    messages = set()

    def refuse(keyword, a, b, record):
        a, b = sorted((a, b), key=lambda ref: ref.index)
        messages.add('takanawa does not support %s with %s and %s on one site (line %d)'
                     % (keyword, ins.atoms[a.index].label, ins.atoms[b.index].label,
                        getattr(record, 'first_line', 0)))

    def shared(a, b):
        return a.index in group_of and group_of[a.index] == group_of.get(b.index) and a.operation == b.operation

    resolver = restraints.Resolver(ins)
    for instruction in restraints.read_instructions(ins):
        if instruction.keyword not in ('DELU', 'RIGU') or not instruction.tokens:
            continue
        for resolved in resolver.resolve(instruction):
            # the atoms that DELU and RIGU use (compile_delu, compile_rigu)
            refs = [r for r in resolved.atoms if not insfile._is_hydrogen(ins.atoms[r.index])
                    and not ins.atoms[r.index].is_isotropic]
            for a, b in combinations(refs, 2):
                if (a.index, a.operation) != (b.index, b.operation) and _on_one_site(xs, a, b):
                    refuse(instruction.keyword, a, b, instruction.record)
    for item in model.delu_restraints + model.rigu_restraints:
        a, b = item.atoms
        if _on_one_site(xs, a, b):
            refuse(item.record.keyword, a, b, item.record)
    for item in model.distance_restraints:
        a, b = item.atoms
        if not shared(a, b) and _on_one_site(xs, a, b):
            refuse(item.kind, a, b, item.record)
    for group in model.sadi_restraints:
        if len(group.pairs) < 2:
            continue
        keyword = getattr(group.record, 'keyword', 'SADI')      # SADI, or SAME (its 1,2 and 1,3 pairs)
        for a, b in group.pairs:
            if not shared(a, b) and _on_one_site(xs, a, b):
                refuse(keyword, a, b, group.record)
    return sorted(messages)


def _controls_reach_riding(ins, xs, groups):
    """Labels of the atoms whose neighbours CONN, BIND and FREE change and that a riding or idealised group uses.

    A group uses the neighbours of its parent, and for AFIX m = 3, 8 and 9 (the staggered CH3, OH and =CH2, which are placed
    against the other bonds of the neighbour X) those of X too.  A `BIND m n` of two PART numbers is no change to a riding group:
    the groups count the bonds that it makes themselves (bonds.add_bound, bonds.allowed_parts).  It is one for the axis of an AFIX
    with m = 0 (n = 7, 8), for which it was not compared."""
    edited = connectivity.build(ins, xs)
    plain = connectivity.Connectivity(ins, xs, controls=())
    linked = connectivity.Connectivity(ins, xs, controls=tuple(
        c for c in edited.controls if c.record.keyword == 'BIND' and not c.groups))

    def neighbours(graph, i):
        return {(n.index, n.operation) for n in graph.neighbours(i)}

    moved = set()
    for g in groups:
        if g.pivot is None or not (g.kind in ('riding_h', 'rotating') or g.placed):
            continue
        base = plain if g.kind == 'rotating' else linked
        used = {g.pivot}
        if g.m in (3, 8, 9) or g.m == 0:
            for graph in (edited, base):
                used |= {n.index for n in graph.neighbours(g.pivot)}
        moved |= {i for i in used if neighbours(edited, i) != neighbours(base, i)}
    return sorted(ins.atoms[i].label for i in moved)


def _afix_groups(ins, notes):
    groups = []
    riding = set()
    for g in ins.afix_groups:
        kind = afix_kind(g.mn)
        pivot = g.pivot
        if kind in ("riding", "riding_h"):
            # "rides on the previous non-riding atom", which may belong to a
            # rigid group (manual, AFIX n=3)
            while pivot is not None and pivot in riding:
                pivot -= 1
        elif kind in ("rigid", "fixed", "idealise_only"):
            pivot = None
        if kind == "idealise_only":
            notes.append("AFIX %d at line %d: geometry is not re-idealised; the "
                         "atoms refine freely" % (g.mn, g.record.first_line))
        if not g.atoms:
            raise insfile.InsError(g.record, "AFIX %d is followed by no atoms" % g.mn)
        placed = (kind in ("fixed", "idealise_only") and g.m in hfix.PLACED_M
                  and len(g.atoms) == hfix.H_PER_GROUP[g.m]
                  and hfix.has_no_coordinates([ins.atoms[i] for i in g.atoms]))
        if placed:
            pivot = g.pivot             # the atom before the group, as for n = 3
            while pivot is not None and pivot in riding:
                pivot -= 1
        groups.append(AfixGroup(g.mn, g.record.first_line, kind, pivot,
                                list(g.atoms), sizeable=g.n in (4, 8, 9), placed=placed))
        if kind in ("riding_h", "riding", "rotating"):
            riding.update(g.atoms)
    return groups


def _riding_hydrogen(group, ins_group, parts=None, pairs=(), atoms=()):
    name = RIDING_H_CONSTRAINTS[group.m]
    if group.m == 3 and group.n in (7, 8) and not hfix.has_no_coordinates([atoms[i] for i in group.atoms]):
        # a CH3 of n = 7 or 8 that has coordinates keeps its torsion angle and refines it: SHELXL puts AFIX 37 and 38 where AFIX 137 and 138
        # are (docs/findings/cif-inputs.md, 2.1.4); the staggered one is for the group that takanawa puts (no coordinates) and for n = 3, 4
        name = RIDING_H_CONSTRAINTS[13]
    constraint_type = riding_hydrogen_type(name)
    # smtbx says that polyhedral_bh_site (AFIX m = 15) has five constrained sites; it places the
    # one hydrogen atom of the group (hfix.H_PER_GROUP), and a group with that one atom is
    # constrained like the others
    if len(group.atoms) != hfix.H_PER_GROUP[group.m]:
        return None         # hydrogens.check_riding_groups says so, in SHELXL's words
    c = constraint_type(rotating=group.n in (7, 8), stretching=group.n in (4, 8),
                        bond_length=ins_group.d, pivot=group.pivot)
    c.constrained_site_indices = tuple(group.atoms)
    if parts is not None and hasattr(c, "substituent_parts"):
        # a group in PART n is oriented by a substituent of X of PART 0, PART n or a PART that BIND links to it (hydrogens.HeavyAtoms)
        c.substituent_parts = bonds.substituent_parts(bonds.group_part(parts, group.atoms), pairs)
        c.part_of_atom = parts
        # the rule that orients a CH3 depends on whether its hydrogen atoms have coordinates (orientation.py)
        c.no_coordinates = hfix.has_no_coordinates([atoms[i] for i in group.atoms])
        c.afix_n = group.n
    return c


def _empty_restraints(ins, xs, notes):
    """Retain an empty smtbx manager and the connectivity-control notes."""
    controls = connectivity.read_controls(ins)
    if controls:
        notes.extend(connectivity.Connectivity(ins, xs, controls=controls).notes)
    return iotbx.builders.restrained_crystal_structure_builder().restraints_manager


def build(res_text, disp_defaults=None):
    """disp_defaults: f', f'' per element for elements without DISP (e.g. the
    values SHELXL used, read from a CIF); else model.disp_fallback's."""
    ins = insfile.read(res_text)
    if ins.riding_error is not None:
        raise ins.riding_error
    notes = []
    for r in ins.records:
        if r.kind == lexer.INSTRUCTION and r.keyword in NOT_APPLIED:
            notes.append("%s is not applied (first at line %d)"
                         % (r.keyword, r.first_line))
        elif r.kind == lexer.INCLUDE:
            notes.append("include file at line %d is not read" % r.first_line)
    refused = sfac.problems(ins)
    if refused:
        raise NotImplementedError("; ".join(refused))
    for r in ins.by_keyword("OMIT"):
        if r.words and not all(insfile.is_number(w) for w in r.words):
            notes.append("OMIT of atoms at line %d is not applied" % r.first_line)
    for r in ins.after_hklf:
        if r.kind != lexer.COMMENT:
            notes.append("line %d after HKLF is ignored: %s" % (r.first_line, r.text.strip()))
    if ins.fragments:
        notes.append("FRAG/FEND fragments are read but not fitted")

    cs = crystal_symmetry(ins)
    xs = xray.structure(special_position_settings=crystal.special_position_settings(
        crystal_symmetry=cs, min_distance_sym_equiv=MIN_DISTANCE_SYM_EQUIV))
    constraints, placed_constraints = [], []
    groups = _afix_groups(ins, notes)
    atom_parts, part_pairs = [a.part for a in ins.atoms], bonds.bind_pairs(ins)
    group_of_atom = {i: k for k, g in enumerate(groups) for i in g.atoms}
    conformer_indices, sym_excl_indices = [], []
    near_settings = crystal.special_position_settings(
        crystal_symmetry=cs, min_distance_sym_equiv=0.4)
    aniso_near_settings = crystal.special_position_settings(
        crystal_symmetry=cs, min_distance_sym_equiv=0.5)
    negative_near = {}
    fitted_sites = {}
    fitted_shape_seconds = None
    unsupported = []
    for g in ins.afix_groups:
        # SHELXL stops on a shape group whose atoms overlap a symmetry image of another atom of
        # the group (silent-input-audit-3.md, E31); checked on the input sites, before the fit
        if (g.m in afix_shapes.SHELXL_FITTED_M and g.n in (6, 9)
                and all(any(c.written != 0 for c in ins.atoms[i].site)
                        for i in g.atoms)):
            pair = afix_shapes.overlapping_pair(ins, g, cs)
            if pair is not None:
                near, image_of = (insfile.display_name(ins.atoms[i]) for i in pair)
                unsupported.append(
                    "takanawa does not support AFIX %d with %s within %g A of a symmetry image of "
                    "%s (line %d): what shelxl does with such a group is not verified (it stopped on one ring that lay on a centre "
                    "with GROUP ... CANNOT BE FITTED, and fitted another that was tilted a little)"
                    % (g.mn, near, afix_shapes.MIN_IMAGE_DISTANCE, image_of, g.record.first_line))
    for g in ins.afix_groups:
        if (g.m in (5, 6) and g.n in (6, 9) and len(g.atoms) == g.m
                and all(any(c.written != 0 for c in ins.atoms[i].site)
                        for i in g.atoms)):
            started = perf_counter()
            fitted_sites.update(afix_shapes.fit_circular_group(ins, g, xs.unit_cell()))
            fitted_shape_seconds = (fitted_shape_seconds or 0.0) + perf_counter() - started
    written_shares = _written_shares(ins, cs)
    for atom in ins.atoms:
        sc = _scatterer(ins, atom, xs, notes)
        if atom.index in fitted_sites:
            sc.site = fitted_sites[atom.index]
        k = group_of_atom.get(atom.index)
        dummy_h = (atom.element.upper() in ("H", "D") and k is not None
                   and (groups[k].kind == "riding_h" or groups[k].placed)
                   and all(c.written == 0 for c in atom.site))
        special = xs.site_symmetry(site=sc.site) if atom.part < 0 else None
        if atom.part < 0 and not dummy_h:
            near = near_settings.site_symmetry(site=sc.site)
            if not near.is_point_group_1():
                negative_near[atom.index] = near
        exact_negative_special = (special is not None and not special.is_point_group_1()
                                  and xs.unit_cell().distance(sc.site, special.exact_site()) < 1e-7)
        if dummy_h or (atom.part < 0 and not exact_negative_special):
            # Keep dummy hydrogens and negative PART atoms on general positions.
            general = sgtbx.site_symmetry_ops(xs.space_group().order_z(),
                                             sgtbx.rt_mx(), (sgtbx.rt_mx(),))
            xs.add_scatterer(sc, site_symmetry_ops=general)
        else:
            xs.add_scatterer(sc)
        sc = xs.scatterers()[-1]
        if atom.sof_from == "default":
            # sof left out: 1 on a general position, the right fraction on a
            # special one (manual, atom instructions)
            sc.occupancy = 1.0
        else:
            weight = sc.weight_without_occupancy()
            if atom.sof.kind == "fixed" and atom.sof.p == 1.0:
                # SHELXL resolves fixed 11 to the site's share, including PART
                # and AFIX overrides; for an atom that EXYZ moved, the share of
                # where it was written.  Keep the raw input record unchanged.
                share = written_shares.get(atom.index, weight)
                if share < 1.0:
                    atom.sof_read = atom.sof
                    atom.sof = insfile.Coded(10.0 + share)
                    sc.occupancy = share
            sc.occupancy = _round_fraction(sc.occupancy / weight)
        conformer_indices.append(atom.part if atom.part > 0 else 0)
        sym_excl_indices.append(-atom.part if atom.part < 0 else 0)
        if atom.riding_u_factor is not None and sc.flags.use_u_iso():
            constraints.append(u_iso_proportional_to_pivot_u_eq(
                u_eq_scatterer_idx=atom.u_reference,
                u_iso_scatterer_idx=atom.index,
                multiplier=atom.riding_u_factor))
        if (k is not None and (groups[k].kind == "riding_h" or groups[k].placed)
                and atom.index == groups[k].atoms[-1]):
            c = _riding_hydrogen(groups[k], ins.afix_groups[k], atom_parts, part_pairs, ins.atoms)
            if c is not None:
                constraints.append(c)
                if groups[k].placed:
                    placed_constraints.append(c)    # only to put the hydrogen atoms
        if atom.afix_group is not None and atom.u_from == "afix" and not atom.is_isotropic:
            notes.append("%s: U on AFIX not applied to an anisotropic atom"
                         % atom.label)
    if connectivity.read_controls(ins) and any(
            g.kind in ('riding_h', 'rotating') or g.placed for g in groups):
        # shelxl places a riding hydrogen atom with the connectivity table that CONN, BIND and FREE edit (FREE of a bond of
        # the parent stops it with BAD HFIX/AFIX, BIND adds a bond that it ignores and says so); takanawa places it with
        # the table of smtbx.  The edits that leave the neighbours of every parent and of their neighbours as they are
        # do not reach the hydrogen atoms: those are accepted, the others are not verified
        moved = _controls_reach_riding(ins, xs, groups)
        if moved:
            unsupported.append('CONN/BIND/FREE with riding or idealised AFIX/HFIX groups or AFIX 7/8 rotation axes '
                               'is not supported yet when it changes the bonds of %s (a parent or a neighbour of a parent)'
                               % ', '.join(moved))
    # The atoms of an EADP group have the U of the first one, whatever their own sites allow (as in SHELXL,
    # docs/findings/eadp-special.md); add_scatterer has averaged the U of an atom on a special position
    # over its site symmetry
    u_followers = {}        # atom index -> the index of the first atom of its EADP group
    for group in ins.shared_u:
        first = xs.scatterers()[group[0]]
        for i in group[1:]:
            u_followers[i] = group[0]
            sc = xs.scatterers()[i]
            if sc.flags.use_u_aniso():
                sc.u_star = first.u_star
            else:
                sc.u_iso = first.u_iso
    site_symmetry = xs.site_symmetry_table()
    tied_u = {i for group in ins.shared_u for i in group}
    tied_site = {i for group in ins.shared_sites for i in group}
    for atom in ins.atoms:
        kinds = [c.kind for c in atom.site]
        partial_site = (any(k == 'free' for k in kinds)
                        and any(k in ('fixed', 'zero') for k in kinds))
        if partial_site and site_symmetry.is_special_position(atom.index):
            combinations = [r.keyword for r in ins.records
                            if r.kind == lexer.INSTRUCTION and r.keyword in
                            ('DFIX', 'DANG', 'SADI', 'SAME', 'CHIV', 'FLAT',
                             'DELU', 'RIGU', 'SIMU', 'ISOR', 'SUMP', 'EADP', 'EXYZ')]
            if (combinations or ins.afix_groups or any(a.part for a in ins.atoms)
                    or atom.sof.kind != 'fixed'):
                fields = ','.join(axis for axis, code in zip('xyz', atom.site)
                                  if code.kind in ('fixed', 'zero'))
                unsupported.append('partly fixed coordinates %s of %s with special position '
                                   'and other constraints are not verified' % (fields, atom.label))
            identity = (1., 0., 0., 0., 1., 0., 0., 0., 1.)
            twofold = (-1., 0., 0., 0., 1., 0., 0., 0., -1.)
            mirror = (1., 0., 0., 0., -1., 0., 0., 0., 1.)
            inversion = (-1., 0., 0., 0., -1., 0., 0., 0., -1.)
            fourfold = (0., -1., 0., 1., 0., 0., 0., 0., 1.)
            fourfold2 = (-1., 0., 0., 0., -1., 0., 0., 0., 1.)
            fourfold3 = (0., 1., 0., -1., 0., 0., 0., 0., 1.)
            allowed = ({identity, twofold}, {identity, mirror}, {identity, inversion},
                       {identity, fourfold, fourfold2, fourfold3})
            rotations = {tuple(op.r().as_double()) for op in
                         site_symmetry.get(atom.index).matrices()}
            if rotations not in allowed:
                fields = ','.join(axis for axis, code in zip('xyz', atom.site)
                                  if code.kind in ('fixed', 'zero'))
                unsupported.append('site symmetry with fixed coordinates %s of %s is not '
                                   'verified' % (fields, atom.label))
            for axis, code, actual in zip('xyz', atom.site, xs.scatterers()[atom.index].site):
                if (code.kind in ('fixed', 'zero')
                        and abs(actual - code.value(ins.fvar)) > insfile.FIXED_COORDINATE_TOLERANCE):
                    unsupported.append('fixed coordinate %s of %s conflicts with site symmetry '
                                       '(input %.9g, projected %.9g)' %
                                       (axis, atom.label, code.value(ins.fvar), actual))
        if partial_site and sgtbx.structure_seminvariants(xs.space_group()).select(
                discrete=False).vectors_and_moduli():
            fields = ','.join(axis for axis, code in zip('xyz', atom.site)
                              if code.kind in ('fixed', 'zero'))
            unsupported.append('partly fixed coordinates %s of %s in a polar space group '
                               'are not verified' % (fields, atom.label))
        if partial_site and atom.part < 0 and atom.index in negative_near:
            # step 22b keeps such an atom on a general position, step 22c's linear transform
            # of the site was compared only for general positions and exact special ones: the
            # two together are not verified (D-13)
            fields = ','.join(axis for axis, code in zip('xyz', atom.site)
                              if code.kind in ('fixed', 'zero'))
            unsupported.append('partly fixed coordinates %s of the negative PART atom %s near a '
                               'special position are not verified' % (fields, atom.label))
        # Near-special anisotropic comparisons are not yet reliable (step 22b).
        if (atom.part < 0 and atom.is_or_becomes_anisotropic
                and not aniso_near_settings.site_symmetry(
                    site=xs.scatterers()[atom.index].site).is_point_group_1()
                and not site_symmetry.is_special_position(atom.index)):
            unsupported.append('takanawa does not support an anisotropic negative PART '
                               'atom near a special position yet (%s)' % atom.label)
        if atom.index in fitted_sites and site_symmetry.is_special_position(atom.index):
            unsupported.append('takanawa does not support a fitted AFIX atom on a special '
                               'position yet (%s)' % atom.label)
        # smtbx puts an atom near a symmetry element on it; SHELXL does not
        # for negative PART (manual, PART)
        if atom.part < 0 and site_symmetry.is_special_position(atom.index):
            unsupported.append("takanawa does not support a negative PART atom exactly on a "
                               "special position (%s)" % atom.label)
        # An atom that takes its U from the first atom of an EADP group has the codes of that one (shared.py):
        # they are the first atom's matter, which its own site has.  No site puts a constraint on an isotropic U
        if (site_symmetry.is_special_position(atom.index) and atom.index not in u_followers
                and atom.is_or_becomes_anisotropic
                and any(c.kind in ('fv', 'fv_minus_1', 'fixed', 'zero') for c in atom.u)):
            unsupported.append('takanawa does not support coded anisotropic U on special positions yet '
                               '(%s)' % atom.label)
    if ins.sfac_long:
        xs.scattering_type_registry(table="it1992", custom_dict=sfac.gaussians(ins))
        # with every type written by the SFAC lines, no table would be recorded, and the registry would be made again
        xs.set_scattering_table("it1992")
    else:
        xs.scattering_type_registry(table="it1992")
    links, occupancy_constraints = _free_variable_constraints(ins, xs)
    constraints.extend(occupancy_constraints)
    # the shared sites and U go first: smtbx wants them registered before the constraints that
    # use the atoms' parameters (riding hydrogens on a pivot whose site is shared)
    constraints[:0] = _shared_constraints(ins)
    disp = sfac.dispersion(ins)
    disp.update({xray_scattering.get_standard_label(label, exact=True): values
                 for label, values in ins.disp.items()})
    disp_sources = {}
    disp = apply_dispersion(xs, disp, disp_defaults, ins.wavelength, notes, disp_sources)

    a, b, c, d, e, f = ins.wght
    hklf_matrix = ins.hklf_matrix
    model = ShelxModel(
        res_text=res_text,
        xray_structure=xs,
        constraints=constraints,
        restraints_manager=_empty_restraints(ins, xs, notes),
        weighting=dict(a=a, b=b, c=c, d=d, e=e, f=f),
        temperature=ins.temperature,
        wavelength=ins.wavelength,
        conformer_indices=flex.size_t(conformer_indices),
        sym_excl_indices=flex.size_t(sym_excl_indices),
        free_variables=list(ins.fvar),
        free_variable_links=links,
        reflection_settings=dict(
            merg=ins.merg, omit_s=ins.omit_s, omit_two_theta=ins.omit_two_theta,
            omit_hkl=list(ins.omit_hkl), shel=ins.shel,
            hklf_format=ins.hklf_format, hklf_scale=ins.hklf_scale,
            hklf_sigma_scale=ins.hklf_sigma_scale,
            hklf_matrix=None if hklf_matrix in (None, IDENTITY) else hklf_matrix),
        disp=disp,
        disp_sources=disp_sources,
        afix_groups=groups,
        cif_labels=[atom.label for atom in ins.atoms],
        notes=notes,
        ins=ins,
        unsupported=unsupported)
    model.fitted_shape_seconds = fitted_shape_seconds
    from ..restraints import compile_distances, compile_sadi, compile_chiv, compile_flat, compile_sump, compile_delu, compile_rigu, compile_similar_adp
    model.distance_restraints = compile_distances(ins)
    model.restraint_used = used = {}      # what each line of SAME, DELU, RIGU, SIMU and ISOR selects (restraint_warnings)
    model.restraint_isotropic = isotropic = set()      # the lines of DELU, RIGU and ISOR without any for isotropic atoms
    model.sadi_restraints = compile_sadi(ins, xs, used)
    model.chiv_restraints = compile_chiv(ins, xs, notes)
    model.flat_restraints = compile_flat(ins, xs)
    model.sump_restraints = compile_sump(ins)
    model.delu_restraints = compile_delu(ins, xs, used, isotropic)
    model.rigu_restraints = compile_rigu(ins, xs, used, isotropic)
    model.similar_adp_restraints = compile_similar_adp(ins, xs, used, isotropic)
    model.unsupported.extend(_distances_within_shared_sites(ins, model))
    model.unsupported.extend(_restraints_on_one_site(ins, xs, model))
    model.unsupported.extend(_polar_origin_with_shared_sites(ins, model))
    model.unsupported.extend(_fixed_atoms_not_verified(ins, model, groups))
    heavy = hydrogens.check_riding_groups(model)
    first_added_group = len(model.constraints)
    add_group_constraints(model, groups)
    # A riding site's pivot or bonded neighbours can themselves be rigid sites.
    # Register those rigid groups before the hydrogen constraint, including when
    # an expandable fitted group has been written back as AFIX 9.
    before = model.constraints[:first_added_group]
    added = model.constraints[first_added_group:]
    hydrogen_groups = {tuple(g.atoms): g for g in groups}
    references = {}
    for constraint in before:
        if not isinstance(constraint, hydrogen_constraint):
            continue
        h_group = hydrogen_groups.get(tuple(constraint.constrained_site_indices))
        neighbours = (heavy.neighbours(constraint.pivot, h_group.m, heavy.group_part(h_group.atoms))
                      if heavy is not None and h_group is not None else [])
        sites = {constraint.pivot, *(t[2] for t in neighbours)}
        if h_group is not None and h_group.m in (3, 9):
            for neighbour in neighbours:
                sites.update(t[2] for t in heavy.substituents(
                    neighbour[2], neighbour[3], constraint.pivot, heavy.group_part(h_group.atoms)))
        references[id(constraint)] = sites
    for group in groups:
        if group.kind != 'rigid' or not group.atoms:
            continue
        members = set(group.atoms)
        dependent = []
        for i, constraint in enumerate(before):
            if not isinstance(constraint, hydrogen_constraint):
                continue
            if members.intersection(references[id(constraint)]):
                dependent.append(i)
        rigid = next((c for c in added if isinstance(c, rigid_rotatable_expandable_group)
                      and c.pivot == group.atoms[0]
                      and tuple(c.indices) == tuple(group.atoms[1:])), None)
        if dependent and rigid is not None:
            before.insert(min(dependent), rigid)
            added.remove(rigid)
    model.constraints[:] = before + added
    for atom in ins.atoms:
        codes = atom.u
        coded = any(c.kind in ('fv', 'fv_minus_1') for c in codes) or (
            not atom.is_isotropic and any(c.kind in ('fixed', 'zero') for c in codes)
            and any(c.kind not in ('fixed', 'zero') for c in codes))
        flags = xs.scatterers()[atom.index].flags
        if coded and not (flags.grad_u_iso() or flags.grad_u_aniso()):
            model.unsupported.append('coded U with an unrefined AFIX atom is not verified '
                                     '(%s)' % atom.label)
    u_variables = {code.free_variable for atom in ins.atoms for code in atom.u
                   if code.kind in ('fv', 'fv_minus_1')}
    for atom in ins.atoms:
        if (atom.sof.kind in ('fv', 'fv_minus_1') and
                atom.sof.free_variable in u_variables and
                not xs.scatterers()[atom.index].flags.grad_occupancy()):
            model.unsupported.append('FVAR %d is used by U and the unrefined occupancy of %s; '
                                     'not verified' % (atom.sof.free_variable, atom.label))
    hydrogens.idealise_riding_hydrogens(model, heavy)
    # Generated riding sites acquire their positions only after idealisation.
    for atom in ins.atoms:
        if atom.part < 0 and atom.index not in negative_near:
            near = near_settings.site_symmetry(site=xs.scatterers()[atom.index].site)
            if not near.is_point_group_1():
                negative_near[atom.index] = near
    for index, near in negative_near.items():
        atom = ins.atoms[index]
        symmetry = str(near.point_group_type())
        if len(negative_near) > 1:
            model.unsupported.append('takanawa does not support multiple negative PART atoms '
                                     'near symmetry (%s, %s)' % (atom.label, symmetry))
        if symmetry not in ('2', 'm', '-1'):
            model.unsupported.append('takanawa does not support negative PART atom %s near '
                'symmetry %s (%s)' % (atom.label, symmetry,
                                     ', '.join(str(op) for op in near.matrices())))
        for group in groups:
            if index in group.atoms or (group.pivot == index and
                    (group.kind in ('riding', 'riding_h', 'rotating') or group.placed)):
                if group.mn != 23 or symmetry != '2':
                    model.unsupported.append('takanawa does not support AFIX %d with negative '
                        'PART atom %s near symmetry %s' % (group.mn, atom.label, symmetry))
        if index in tied_u or index in tied_site:
            model.unsupported.append('takanawa does not support EADP/EXYZ with negative '
                                     'PART atom %s near symmetry %s' % (atom.label, symmetry))
        if any(code.kind in ('fv', 'fv_minus_1') for code in atom.site + atom.u):
            model.unsupported.append('takanawa does not support coded coordinates or U with '
                'negative PART atom %s near symmetry %s' % (atom.label, symmetry))
        if atom.sof.kind in ('free', 'fv', 'fv_minus_1'):
            model.unsupported.append('takanawa does not support refined occupancy with negative '
                                     'PART atom %s near symmetry %s' % (atom.label, symmetry))
        elif not 0.0 < atom.sof.value(ins.fvar) <= 1.0:
            # a fixed occupancy 0 < sof <= 1 was compared with SHELXL: 0.1 to 1 for an isotropic atom
            # near a twofold axis, a mirror and an inversion centre, with an AFIX 23 group (the atom
            # or its hydrogen atom near the axis) and with a DFIX (step R-1, findings/negative-part.md)
            model.unsupported.append('takanawa does not support the fixed occupancy %g (outside '
                                     '0 < sof <= 1) of negative PART atom %s near symmetry %s'
                                     % (atom.sof.value(ins.fvar), atom.label, symmetry))
        for other in ins.atoms:
            if other.riding_u_factor is not None and index in (other.index, other.u_reference):
                group = (ins.afix_groups[other.afix_group]
                         if other.afix_group is not None else None)
                if group is None or group.mn != 23 or symmetry != '2':
                    model.unsupported.append('takanawa does not support riding U with negative '
                        'PART atom %s near symmetry %s' % (atom.label, symmetry))
        for attr in ('distance_restraints', 'sadi_restraints', 'chiv_restraints',
                     'flat_restraints', 'delu_restraints', 'rigu_restraints',
                     'similar_adp_restraints'):
            for item in getattr(model, attr):
                refs = list(getattr(item, 'atoms', ()))
                refs.extend(ref for pair in getattr(item, 'pairs', ()) for ref in pair)
                if any(getattr(ref, 'index', ref) == index for ref in refs):
                    if (attr == 'distance_restraints' and item.kind == 'DFIX'
                            and item.target.variable is None
                            and not item.lower_bound
                            and all(ref.symmetry is None for ref in refs)):
                        continue
                    model.unsupported.append('takanawa does not support %s with negative PART '
                        'atom %s near symmetry %s' % (attr, atom.label, symmetry))
    # the groups with n = 0, 1, 2 keep the places given to their hydrogen atoms and are refined
    # as such (free, or fixed)
    model.constraints = [c for c in model.constraints
                         if not any(c is p for p in placed_constraints)]
    model.unsupported.extend(_conflicting_constraints(model))
    model.notes = sorted(set(notes))
    return model
