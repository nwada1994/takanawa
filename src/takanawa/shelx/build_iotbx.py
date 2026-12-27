"""The first model builder: iotbx.shelx plus repairs.

Kept as a reference while takanawa.shelx.build (our own reader) takes over, and
as the source of restraints until those are implemented in takanawa.  It goes
through iotbx.shelx (lexer, parsers and builder) and then repairs what iotbx
gets wrong or leaves out; each repair is described in docs/findings/:

- occupancies tied to a free variable: iotbx chains the atoms pairwise and the
  chain breaks from the second pair on (occupancy-chain.md); here every atom is
  tied directly to one reference atom per free variable
- DISP: iotbx ignores it; f' and f'' are set from the DISP lines
- AFIX groups that iotbx skips (m = 0, and fitted rigid groups such as AFIX 66):
  n = 3/4 riding, n = 6/9 rigid group, n = 7/8 rotating group, n = 1/2 fixed
  (afix.md)
"""

from __future__ import annotations

import io

import iotbx.builders
import iotbx.shelx
from cctbx.eltbx import xray_scattering
from iotbx.shelx import tokens
from smtbx.refinement.constraints.occupancy import occupancy_pair_affine_constraint

from .constraints import riding_hydrogen_type
from .model import (
    MIN_DISTANCE_SYM_EQUIV, AfixGroup, FreeVariableLink, ShelxModel,
    add_group_constraints, afix_kind, align_riding_hydrogen_order,
    apply_dispersion)


# Instructions that change the model or the refinement but that iotbx.shelx
# reads past without acting on them
_IGNORED_BY_IOTBX = {
    "SAME", "EADP", "EXYZ", "SUMP", "CHIV", "DEFS", "CONN", "BIND", "FREE",
    "EXTI", "ABIN", "SWAT", "SHEL", "BLOC", "DAMP", "NCSY", "BUMP", "MOVE",
    "SPEC", "ANIS", "HFIX", "FRAG", "NEUT", "STIR",
}

class _Builder(iotbx.builders.mixin_builder_class(
        "takanawa_iotbx_builder",
        iotbx.builders.weighted_constrained_restrained_crystal_structure_builder,
        iotbx.builders.reflection_data_source_builder,
        iotbx.builders.twinning_builder)):

    def make_geometrical_constraint_type(self, constraint_name):
        return riding_hydrogen_type(constraint_name)


def _commands(res_text):
    """iotbx's lexer, with RESI arguments put in the order iotbx expects.

    SHELXL accepts `RESI class number` and `RESI number class`; iotbx's atom
    parser takes the first argument as the number.
    """
    for command, line in iotbx.shelx.command_stream(file=io.StringIO(res_text)):
        if command[0] == "RESI":
            args = command[-1]
            number = next((a for a in args if isinstance(a, float)), 0.0)
            name = next((a for a in args if isinstance(a, str)), None)
            command = ("RESI", (int(number), name.upper() if name else None))
        yield command, line


def _parse(res_text, strictly_shelxl=True):
    builder = _Builder(min_distance_sym_equiv=MIN_DISTANCE_SYM_EQUIV)
    stream = _commands(res_text)
    symmetry = iotbx.shelx.crystal_symmetry_parser(stream, builder)
    afix = iotbx.shelx.afix_parser(symmetry.filtered_commands(), builder)
    atoms = iotbx.shelx.atom_parser(afix.filtered_commands(), builder,
                                    strictly_shelxl=strictly_shelxl)
    restraints = iotbx.shelx.restraint_parser(atoms.filtered_commands(), builder)
    instructions = iotbx.shelx.instruction_parser(
        restraints.filtered_commands(), builder)
    wavelength = iotbx.shelx.wavelength_parser(
        instructions.filtered_commands(), builder)
    wavelength.parse()
    return builder, atoms, instructions


def _element_of(token):
    if isinstance(token, tokens.element_token):
        name = token.element
    elif isinstance(token, tokens.atomname_token):
        name = token.name
    else:
        name = str(token)
    return xray_scattering.get_standard_label(name.lstrip("$"), exact=True)


def _scan(res_text):
    """DISP values and the AFIX groups that iotbx does not handle."""
    disp = {}
    groups = []
    unsupported = []
    seen_ignored = set()
    n_atoms = 0
    group = None          # group currently collecting atoms
    riding_atoms = set()  # atoms whose coordinates ride on another atom
    for command, line in _commands(res_text):
        cmd, args = command[0], command[-1]
        if cmd in _IGNORED_BY_IOTBX and cmd not in seen_ignored:
            seen_ignored.add(cmd)
            unsupported.append("%s is not applied (first at line %d)"
                               % (cmd, line + 1))
        if cmd == "DISP":
            disp[_element_of(args[0])] = (float(args[1]), float(args[2]))
        elif cmd == "AFIX":
            mn = int(args[0])
            m, n = divmod(mn, 10)
            if n == 5 and group is not None and group.kind == "rigid" and m == 0:
                continue  # explicit continuation of the current rigid group
            group = None
            if mn == 0:
                continue
            kind = afix_kind(mn)
            if len(args) > 2 and kind != "riding_h":
                unsupported.append(
                    "line %d: sof/U on AFIX %d are not applied" % (line + 1, mn))
            pivot = n_atoms - 1
            if kind == "riding":
                while pivot in riding_atoms:
                    pivot -= 1
            elif kind in ("rigid", "fixed"):
                pivot = None
            group = AfixGroup(mn, line + 1, kind, pivot=pivot, sizeable=n in (4, 8, 9))
            groups.append(group)
        elif cmd == "__ATOM__":
            if group is not None:
                group.atoms.append(n_atoms)
                if group.kind in ("riding_h", "riding", "rotating"):
                    riding_atoms.add(n_atoms)
                elif group.kind == "rigid" and len(group.atoms) > 1:
                    riding_atoms.add(n_atoms)
            n_atoms += 1
    return disp, groups, unsupported


def _free_variable_links(atom_parser):
    links = {}
    constraints = []
    for fv_index, entries in atom_parser.occupancies_depending_on_free_variable.items():
        # occupancy = a*(fv + b), b = 0 for "+fv" and -1 for "1-fv" codes
        ref = next((e for e in entries if e[1] == 0), entries[0])
        a0, b0, i0 = ref
        links[fv_index + 1] = FreeVariableLink(fv_index + 1, i0, a0, b0)
        for a1, b1, i1 in entries:
            if i1 == i0:
                continue
            constraints.append(occupancy_pair_affine_constraint(
                scatterer_indices=(i0, i1),
                linear_form=((1 / a0, -1 / a1), b0 - b1)))
    return links, constraints


def _cif_labels(builder):
    """Atoms in residue n > 0 appear in SHELXL CIFs as LABEL_n."""
    scatterers = builder.structure.scatterers()
    labels = [sc.label for sc in scatterers]
    for (residue, _), i in builder.index_of_scatterer_named.items():
        if residue:
            labels[i] = "%s_%d" % (scatterers[i].label, residue)
    return labels


def build(res_text, disp_defaults=None, strictly_shelxl=True):
    """disp_defaults: f', f'' per element for elements without DISP (e.g. the
    values SHELXL used, read from a CIF); else model.disp_fallback's."""
    builder, atom_parser, instruction_parser = _parse(res_text, strictly_shelxl)
    xs = builder.structure
    xs.scattering_type_registry(table="it1992")
    scatterers = xs.scatterers()
    notes = []

    # free variables on occupancies
    links, occupancy_constraints = _free_variable_links(atom_parser)
    constraints = [c for c in builder.constraints
                   if not isinstance(c, occupancy_pair_affine_constraint)]
    constraints.extend(occupancy_constraints)

    disp, groups, unsupported = _scan(res_text)
    notes.extend(unsupported)
    disp_sources = {}
    disp = apply_dispersion(xs, disp, disp_defaults,
                            builder.wavelength_in_angstrom, notes, disp_sources)

    model = ShelxModel(
        res_text=res_text,
        xray_structure=xs,
        constraints=constraints,
        restraints_manager=builder.restraints_manager,
        weighting=instruction_parser.instructions.get("wght", {"a": 0.1, "b": 0}),
        temperature=(builder.temperature_in_celsius
                     if builder.temperature_in_celsius is not None else 20.0),
        wavelength=builder.wavelength_in_angstrom,
        conformer_indices=builder.conformer_indices,
        sym_excl_indices=builder.sym_excl_indices,
        free_variables=list(atom_parser.free_variable or ()),
        free_variable_links=links,
        reflection_settings=_reflection_settings(instruction_parser.instructions),
        disp=disp,
        disp_sources=disp_sources,
        afix_groups=groups,
        cif_labels=_cif_labels(builder),
        notes=sorted(set(notes)))
    add_group_constraints(model, groups)
    align_riding_hydrogen_order(model)
    return model


def _reflection_settings(instructions):
    omit = instructions.get("omit", {})
    hklf = instructions.get("hklf", {})
    matrix = hklf.get("matrix")
    return dict(
        merg=int(instructions.get("merg", 2)),
        omit_s=omit.get("s", -2.0),
        omit_two_theta=omit.get("two_theta", 180.0),
        omit_hkl=[tuple(int(i) for i in h) for h in instructions.get("omit_hkl", [])],
        shel=None,
        hklf_format=hklf.get("n"),
        hklf_scale=hklf.get("s", 1.0),
        hklf_sigma_scale=1.0,
        hklf_matrix=None if matrix is None or matrix.is_unit_mx()
        else tuple(matrix.as_double()))
