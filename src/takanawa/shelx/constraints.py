"""smtbx constraints adapted to SHELXL's definitions."""

from __future__ import annotations

import functools
import weakref

import smtbx.refinement.constraints as smtbx_constraints
import smtbx.refinement.constraints.geometrical.all as smtbx_geometrical
import smtbx.refinement.constraints.geometrical.hydrogens as smtbx_hydrogens
from smtbx.refinement.constraints.rigid import (
    rigid_pivoted_rotatable_group, rigid_riding_expandable_group, rigid_rotatable_expandable_group)

from . import orientation
from .pairs import operations


# the independent scalars that the groups below added in their last `add_to`, by constraint (kept out of the
# constraint's attributes, which describe the model)
# a weak key: an entry goes when its constraint is released (a run that still holds its model keeps its entries)
_LISTED = weakref.WeakKeyDictionary()     # constraint -> the parameters


def _keep_listed(constraint, parameters):
    _LISTED[constraint] = parameters


def listed_parameters(constraint):
    """{name in SHELXL's table of the parameters: the independent scalar} of a group that turns or sizes itself
    (rigid_rotatable_expandable_group_listed: size, rotX, rotY, rotZ; rigid_pivoted_rotatable_group_with_symmetry:
    tors, dist; rigid_riding_group_without_axis: dist), or None."""
    try:
        return _LISTED.get(constraint)
    except TypeError:       # a constraint that is not hashable or not weakly referenceable has no entry
        return None


def bonded_atoms(connectivity, pivot, excluded):
    """(j, op) for every atom op*x_j bonded to the pivot, as smtbx's riding
    hydrogens see them."""
    table = connectivity.pair_asu_table.extract_pair_sym_table(
        skip_j_seq_less_than_i_seq=False, all_interactions_from_inside_asu=True)
    return [(j, op) for j, ops in table[pivot].items() if j not in excluded
            for op in operations(ops)]


class PlainConnectivity:
    """A connectivity table whose pair table is made once, as Python lists of operations.

    smtbx makes the pair table again for every reparametrisation (one per cycle), and each of its loops over the
    operations of a pair ends with a C++ exception that takes 0.1 ms; the connectivity does not change over the
    cycles."""

    def __init__(self, table):
        self._table = table
        self._kept = {}

    def __getattr__(self, name):
        return getattr(self.__dict__["_table"], name)

    @property
    def pair_asu_table(self):
        return self

    def extract_pair_sym_table(self, **options):
        key = tuple(sorted(options.items()))
        if key not in self._kept:
            table = self._table.pair_asu_table.extract_pair_sym_table(**options)
            self._kept[key] = [{j: list(operations(ops)) for j, ops in pairs.items()} for pairs in table]
        return self._kept[key]


class rigid_rotatable_expandable_group_listed(rigid_rotatable_expandable_group):
    """AFIX n=6/9 with m=0 or a fitted m: smtbx's rigid group (the first atom is the centre, the other atoms ride
    on it, rotate by three small angles and expand by the size), which keeps the independent scalars it adds
    (`listed_parameters`: size, rotX, rotY, rotZ), so that the listing can name them
    (docs/findings/listing-atoms.md, section 2.4)."""

    def add_to(self, reparametrisation):
        _ = smtbx_constraints
        scatterers = reparametrisation.structure.scatterers()
        pivot_sp = reparametrisation.add_new_site_parameter(self.pivot)
        size = reparametrisation.add(_.independent_scalar_parameter, value=1, variable=self.sizeable)
        alpha = reparametrisation.add(_.independent_scalar_parameter, value=0, variable=self.rotatable)
        beta = reparametrisation.add(_.independent_scalar_parameter, value=0, variable=self.rotatable)
        gamma = reparametrisation.add(_.independent_scalar_parameter, value=0, variable=self.rotatable)
        group = tuple(scatterers[i] for i in self.indices)
        param = reparametrisation.add(
            _.rigid_rotatable_expandable_group, pivot=pivot_sp, size=size, alpha=alpha, beta=beta, gamma=gamma,
            scatterers=group)
        for i, j in enumerate(self.indices):
            reparametrisation.add_new_site_proxy_parameter(param, i, j)
            reparametrisation.asu_scatterer_parameters[j].site = param
        _keep_listed(self, {"size": size, "rotX": alpha, "rotY": beta, "rotZ": gamma})


class rigid_riding_group_without_axis(rigid_riding_expandable_group):
    """AFIX n=7/8 with m=0 on a parent that is bonded to nothing: SHELXL does not turn the group, which rides on its parent
    (and, with n = 8, changes its distance from it, SHELXL's `dist`).  SHELXL still counts the torsion angle, and lists it with
    the value 0 and the esd 9.99999 (docs/findings/cif-inputs.md, 2.7: `ShelxModel.idle_torsions`)."""

    def add_to(self, reparametrisation):
        _ = smtbx_constraints
        scatterers = reparametrisation.structure.scatterers()
        pivot_sp = reparametrisation.add_new_site_parameter(self.pivot)
        size = reparametrisation.add(_.independent_scalar_parameter, value=1, variable=self.sizeable)
        group = tuple(scatterers[i] for i in self.indices)
        param = reparametrisation.add(_.rigid_riding_expandable_group, pivot=pivot_sp, size=size, scatterers=group)
        for i, j in enumerate(self.indices):
            reparametrisation.add_new_site_proxy_parameter(param, i, j)
            reparametrisation.asu_scatterer_parameters[j].site = param
        _keep_listed(self, {"dist": size})


class rigid_pivoted_rotatable_group_with_symmetry(rigid_pivoted_rotatable_group):
    """AFIX n=7/8 with m=0: ride on X, rotate about the Y-X bond.

    Same as smtbx's rigid_pivoted_rotatable_group except that Y may be a
    symmetry equivalent of an atom in the asymmetric unit.
    """

    def __init__(self, pivot, pivot_neighbour, pivot_neighbour_op,
                 ind_sequence, sizeable, rotatable):
        super().__init__(pivot, pivot_neighbour, ind_sequence, sizeable, rotatable)
        self.pivot_neighbour_op = pivot_neighbour_op

    def add_to(self, reparametrisation):
        _ = smtbx_constraints
        scatterers = reparametrisation.structure.scatterers()
        pivot_sp = reparametrisation.add_new_site_parameter(self.pivot)
        pivot_n_sp = reparametrisation.add_new_site_parameter(
            self.pivot_neighbour, self.pivot_neighbour_op)
        azimuth = reparametrisation.add(_.independent_scalar_parameter,
                                        value=0, variable=self.rotatable)
        size = reparametrisation.add(_.independent_scalar_parameter,
                                     value=1, variable=self.sizeable)
        group = tuple(scatterers[i] for i in self.indices)
        param = reparametrisation.add(
            _.rigid_pivoted_rotatable_group,
            pivot=pivot_sp, pivot_neighbour=pivot_n_sp,
            azimuth=azimuth, size=size, scatterers=group)
        for i, j in enumerate(self.indices):
            reparametrisation.add_new_site_proxy_parameter(param, i, j)
            reparametrisation.asu_scatterer_parameters[j].site = param
        _keep_listed(self, {"tors": azimuth, "dist": size})


class _nearest_substituent_of_x:
    """The substituent Z of the atom X bonded to the pivot that a group is oriented by: the nearest, of the atoms of the PARTs that
    SHELXL takes it from for a group in PART n (`substituent_parts`, set by build with `part_of_atom`; None: of every PART;
    docs/findings/cif-inputs.md, 2.1.4)."""

    afix_m = None                   # the AFIX m of the group: 3 (CH3) or 9 (=CH2)
    afix_n = 3                      # its n (a CH3 of n = 7 or 8 starts on the substituent of `orientation.TURNING`)
    no_coordinates = False          # the hydrogen atoms of the group have the coordinates 0 0 0 as written (build sets it)
    substituent_parts = None        # the PARTs (signed numbers) the substituent is taken from; None: every
    part_of_atom = None             # the PART of each atom (signed, as read)
    start_distances = None          # {(atom, operation): its distance from X when first seen, that is at the start}

    def nearest_substituent(self, reparametrisation, pivot_neighbour_sites, label):
        """(k, op) of the substituent, or an InvalidConstraint for `label` (the pivot) if X has none."""
        xs = reparametrisation.structure
        uc = xs.unit_cell()
        scatterers = xs.scatterers()
        table = reparametrisation.pair_sym_table
        x_site = pivot_neighbour_sites[0]
        # X is the neighbour of the pivot that smtbx took (`hydrogens.add_to`: the atoms of conformer 0 and of the conformer of the group): two
        # atoms of different PARTs on one site (EXYZ) are two neighbours in the table and the group counts one of them
        conformers = reparametrisation.connectivity_table.conformer_indices
        mine = 0 if conformers is None else conformers[self.constrained_site_indices[0]]
        found = [
            (j, op) for j, ops in table[self.pivot].items() for op in ops
            if j not in self.constrained_site_indices
            and (conformers is None or conformers[j] == 0 or mine == 0 or conformers[j] == mine)
            and uc.distance(op * scatterers[j].site, x_site) < 1e-6]
        if len(found) != 1:
            raise smtbx_constraints.InvalidConstraint(smtbx_constraints.bad_connectivity_msg % (self.__class__.__name__, label))
        (j, op_j), = found
        parent = uc.orthogonalize(scatterers[self.pivot].site)
        x_cartesian = uc.orthogonalize(x_site)
        candidates = []
        for k, ops in table[j].items():
            if scatterers[k].scattering_type in ("H", "D"):
                continue
            if self.substituent_parts is not None and self.part_of_atom[k] not in self.substituent_parts:
                continue
            for op_k in ops:
                op = op_j.multiply(op_k)
                if k == self.pivot and op.is_unit_mx():
                    continue
                site = op * scatterers[k].site
                # SHELXL orders the bonds of X once, from the coordinates it starts with: the substituent stays the
                # same when another one comes nearer during the refinement (docs/findings/macromolecules.md)
                if self.start_distances is None:
                    self.start_distances = {}
                distance = self.start_distances.setdefault((k, str(op)), uc.distance(site, x_site))
                candidates.append((k, op, (distance, uc.orthogonalize(site), scatterers[k].scattering_type.upper() == "C")))
        chosen = orientation.orient(orientation.rule_for(self.afix_m, self.no_coordinates, self.afix_n), parent, x_cartesian, [c[2] for c in candidates])
        # the stops are those of `hydrogens.check_riding_groups`, which reads them from the input as SHELXL does; the geometry moves during
        # the refinement, and a group that went on where it started must go on when the substituent comes in line (docs/findings/cif-inputs.md,
        # 2.1.4).  A plane (=CH2, a CH3 with coordinates) has no reference where every substituent lies in line (`orient` gives an empty
        # order with a stop, which only the reading uses): the nearest substituent then, as before this was written.  An error is for X with
        # no substituent at all
        order = chosen.order or orientation.nearest_first([c[2][0] for c in candidates])
        if not order:
            raise smtbx_constraints.InvalidConstraint(
                smtbx_constraints.bad_connectivity_msg % (self.__class__.__name__, label))
        k, op, _ = candidates[order[0]]
        return k, op


class terminal_planar_xh2_sites_nearest_substituent(
        _nearest_substituent_of_x, smtbx_hydrogens.terminal_planar_xh2_sites):
    """AFIX 93: =CH2 hydrogens in the plane of the *nearest* substituent Z of
    the atom X bonded to C (SHELXL manual, AFIX m=9).

    smtbx takes the first substituent it comes across, and ignores the
    symmetry operator of X when Z is reached through it
    (docs/findings/riding-hydrogens.md).
    """

    need_pivot_neighbour_substituents = False
    afix_m = 9

    def add_hydrogen_to(self, reparametrisation, bond_length,
                        pivot_site, pivot_neighbour_sites,
                        pivot_site_param, pivot_neighbour_site_params,
                        hydrogens, **kwds):
        if len(pivot_neighbour_site_params) != 1:
            raise smtbx_constraints.InvalidConstraint(
                smtbx_constraints.bad_connectivity_msg % (
                    self.__class__.__name__, pivot_site_param.scatterers[0].label))
        k, op = self.nearest_substituent(reparametrisation, pivot_neighbour_sites,
                                         pivot_site_param.scatterers[0].label)
        substituent = reparametrisation.add_new_site_parameter(k, op)
        return reparametrisation.add(
            smtbx_constraints.terminal_planar_xh2_sites,
            pivot=pivot_site_param,
            pivot_neighbour=pivot_neighbour_site_params[0],
            pivot_neighbour_substituent=substituent,
            length=bond_length,
            hydrogen_0=hydrogens[0],
            hydrogen_1=hydrogens[1])


class staggered_terminal_tetrahedral_xh3_sites(
        _nearest_substituent_of_x, smtbx_hydrogens.staggered_terminal_tetrahedral_xh3_sites):
    """AFIX m=3.  smtbx staggers the CH3 on the nearest substituent of X of any PART, and takes the site of a substituent without the
    operation of X where X is a symmetry equivalent of an atom (`ops_k[0]` only: docs/findings/riding-hydrogens.md, the same for =CH2).
    SHELXL takes the substituent of PART 0 and of the PART of the group (and of those a BIND links to it), whichever is the nearer, for a
    group in PART n, and the nearest of every PART for a group in PART 0 (docs/findings/cif-inputs.md, 2.1.4); this class takes it with
    the operation of X for both (a group of an X with no substituent is stopped before: `hydrogens.check_riding_groups`).  (The class has
    the name of smtbx's: it is the name that smtbx looks the parameter up by.)"""

    afix_m = 3

    def add_hydrogen_to(self, reparametrisation, bond_length, pivot_site, pivot_neighbour_sites, pivot_site_param,
                        pivot_neighbour_site_params, pivot_neighbour_substituent_site_params, hydrogens, **kwds):
        if len(pivot_neighbour_site_params) == 1:
            k, op = self.nearest_substituent(reparametrisation, pivot_neighbour_sites, pivot_site_param.scatterers[0].label)
            pivot_neighbour_substituent_site_params = (reparametrisation.add_new_site_parameter(k, op),)
        return super().add_hydrogen_to(
            reparametrisation=reparametrisation, bond_length=bond_length, pivot_site=pivot_site,
            pivot_neighbour_sites=pivot_neighbour_sites, pivot_site_param=pivot_site_param,
            pivot_neighbour_site_params=pivot_neighbour_site_params,
            pivot_neighbour_substituent_site_params=pivot_neighbour_substituent_site_params, hydrogens=hydrogens, **kwds)


class tertiary_xh_site(smtbx_hydrogens.tertiary_xh_site):
    """AFIX m=1.  SHELXL 2025/1 puts a tertiary N-H at 0.98 A, like a C-H (smtbx 0.91):
    2243994 (published) and HFIX on four N atoms (docs/findings/hfix.md §5)."""

    room_temperature_bond_length = dict(
        smtbx_hydrogens.tertiary_xh_site.room_temperature_bond_length, N=0.98)


class secondary_xh2_sites(smtbx_hydrogens.secondary_xh2_sites):
    """AFIX m=2.  SHELXL 2025/1 puts an N-H2 at 0.89 A (smtbx 0.90): 2244034 (published)
    and HFIX (docs/findings/hfix.md §5)."""

    room_temperature_bond_length = dict(
        smtbx_hydrogens.secondary_xh2_sites.room_temperature_bond_length, N=0.89)


class _sulfur_without_temperature:
    """AFIX m=8: SHELXL 2025/1 puts an S-H at 1.20 A at any temperature, while the O-H
    grows with the cooling like the others (0.82, 0.83 below -20, 0.84 below -70;
    docs/findings/hfix.md §5)."""

    def ideal_bond_length(self, pivot, temperature):
        if pivot.scattering_type == "S":
            return self.room_temperature_bond_length["S"]
        return super().ideal_bond_length(pivot, temperature)


class _keeps_the_azimuth:
    """A group with a torsion angle (AFIX m = 8, 13, 14 and m = 3, 8 with n = 7, 8): the independent parameter of the angle, which smtbx
    keeps to itself, is given to a reparametrisation that collects them (`azimuths`, by the set of the hydrogen atoms:
    `torsion_axis.Reparametrisation`)."""

    def add_hydrogen_to(self, reparametrisation, **kwds):
        parameter = super().add_hydrogen_to(reparametrisation=reparametrisation, **kwds)
        azimuths = reparametrisation.__dict__.get("azimuths")
        if azimuths is not None:
            azimuths[frozenset(self.constrained_site_indices)] = parameter.argument(2)
        return parameter


class terminal_tetrahedral_xh_site(_keeps_the_azimuth, _sulfur_without_temperature,
                                   smtbx_hydrogens.terminal_tetrahedral_xh_site):
    pass


class terminal_tetrahedral_xh3_sites(_keeps_the_azimuth, smtbx_hydrogens.terminal_tetrahedral_xh3_sites):
    pass


class staggered_terminal_tetrahedral_xh_site(
        _sulfur_without_temperature, smtbx_hydrogens.staggered_terminal_tetrahedral_xh_site):
    pass


_REPLACEMENTS = {
    "terminal_planar_xh2_sites": terminal_planar_xh2_sites_nearest_substituent,
    "tertiary_xh_site": tertiary_xh_site,
    "secondary_xh2_sites": secondary_xh2_sites,
    "terminal_tetrahedral_xh_site": terminal_tetrahedral_xh_site,
    "terminal_tetrahedral_xh3_sites": terminal_tetrahedral_xh3_sites,
    "staggered_terminal_tetrahedral_xh_site": staggered_terminal_tetrahedral_xh_site,
    "staggered_terminal_tetrahedral_xh3_sites": staggered_terminal_tetrahedral_xh3_sites,
}


class _counting_only:
    """A riding group that is given the bonds that SHELXL takes (`counting_only`), where smtbx's table and conformers give others.
    SHELXL's table has a row for each atom and smtbx's is symmetric: the pruning of the bonds that the parent of one group does not
    count (`bonds.prune`) also takes them from the row of the atom at the other end.  So a group gets

    - `counted_bonds`, [(atom, operation)]: the only bonds of its parent (None: smtbx's row);
    - `needed_bonds`: the bonds of its parent that the group counts.  smtbx's row is left alone unless it has another number of them
      (the group of the other atom pruned one), and then holds these.  (Two bonds that are equally long, of which a group counts one,
      may be taken in either way by the two calculations of their lengths: smtbx's choice stays);
    - `other_rows`, {atom: [(atom, operation)]}: the rows of X, from whose bonds a CH3 is staggered and a =CH2 is planar."""

    counted_bonds = None
    needed_bonds = None
    other_rows = None

    def add_to(self, reparametrisation):
        if self.counted_bonds is None and self.needed_bonds is None and self.other_rows is None:
            return super().add_to(reparametrisation)
        table = reparametrisation.pair_sym_table
        conformers = reparametrisation.connectivity_table.conformer_indices
        own = set(self.constrained_site_indices)
        mine = 0 if conformers is None else conformers[self.constrained_site_indices[0]]

        def seen(j):        # the atoms of a row that smtbx takes for bonded ones (`hydrogens.add_to`)
            return j not in own and (conformers is None or conformers[j] == 0 or mine == 0 or conformers[j] == mine)

        reparametrisation.pair_sym_table = _EditedRows(table, self.pivot, self.counted_bonds, self.needed_bonds, self.other_rows,
                                                        reparametrisation.structure, seen)
        try:
            return super().add_to(reparametrisation)
        finally:
            reparametrisation.pair_sym_table = table


class _EditedRows:
    """smtbx's `pair_sym_table` with the rows that a group takes (`_counting_only`).  The images of the atoms are compared where they are
    now, so that two operations that give one image are one bond.  A row that already holds what is asked for is smtbx's own; the atoms
    of a changed row are in the order of the atoms, as smtbx has them."""

    def __init__(self, table, pivot, counted, needed, others, structure, seen):
        self.table = table
        self.structure = structure
        scatterers = structure.scatterers()

        def hydrogen(j):
            return scatterers[j].scattering_type in ("H", "D")

        # the row of X is that of the input with its heavy atoms (and whatever hydrogen atoms smtbx has there)
        self.rows = {atom: self._row(atom, bonds, hydrogen) for atom, bonds in (others or {}).items()}
        if counted is not None:
            self.rows[pivot] = self._row(pivot, counted, lambda j: False)
        elif needed and sum(len(ops) for j, ops in table[pivot].items() if seen(j)) != len(needed):
            self.rows[pivot] = self._row(pivot, needed, hydrogen)

    def _row(self, atom, bonds, keep):
        """The row of `atom`: smtbx's bonds to the atoms `keep` (by index) and those among `bonds`, and the other `bonds`."""
        unit_cell, scatterers = self.structure.unit_cell(), self.structure.scatterers()

        def same(j, a, b):
            return unit_cell.distance(a * scatterers[j].site, b * scatterers[j].site) < 0.01

        row = {}
        for j, ops in self.table[atom].items():
            kept = [op for op in ops if keep(j) or any(k == j and same(j, op, other) for k, other in bonds)]
            if kept:
                row[j] = kept
        for k, other in bonds:
            ops = row.setdefault(k, [])
            if not any(same(k, op, other) for op in ops):
                ops.append(other)
        return dict(sorted(row.items()))

    def __getitem__(self, i):
        row = self.rows.get(i)
        return self.table[i] if row is None else row


def counting_only(constraints, counted, needed=None, rows=None):
    """Give the riding groups of `constraints` their bonds (`_counting_only`), each argument {the hydrogen atoms of a group, sorted:
    ...}: `counted` and `needed` the bonds of the parent, [(atom, operation)], `rows` {atom X: its bonds}."""
    for constraint in constraints:
        if isinstance(constraint, _counting_only):
            key = tuple(sorted(constraint.constrained_site_indices))
            constraint.counted_bonds = counted.get(key)
            constraint.needed_bonds = (needed or {}).get(key)
            constraint.other_rows = (rows or {}).get(key)


@functools.cache
def _with_counted_bonds(constraint_type):
    """`constraint_type` with `_counting_only` (under the same name: smtbx takes the parameter of a group by the name of its class)."""
    return type(constraint_type.__name__, (_counting_only, constraint_type), {})


def riding_hydrogen_type(name):
    """smtbx geometrical constraint class by name, with takanawa's replacements."""
    return _with_counted_bonds(_REPLACEMENTS.get(name) or getattr(smtbx_geometrical, name))
