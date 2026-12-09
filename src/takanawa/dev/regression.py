"""Regression against deposited SHELXL refinements.

CIF -> embedded .res/.hkl -> model and Fo^2 -> statistics of the deposited
model (cycle 0) -> N cycles of refinement -> comparison with the CIF values
and with the deposited model.
"""

from __future__ import annotations

import statistics as pystats
import time
from dataclasses import dataclass, field

from scitbx.matrix import col

from .. import reflections
from ..refine import Refinement
from ..shelx import build as shelx_build
from ..shelx import insfile as shelx_insfile
from . import cifref, compare


@dataclass
class AtomShifts:
    """How far atoms moved from the deposited .res model."""
    n: int = 0
    median_distance: float = 0.0
    max_distance: float = 0.0
    max_distance_label: str | None = None
    max_distance_over_su: float | None = None
    max_distance_over_su_label: str | None = None
    max_ueq_difference: float = 0.0
    max_occupancy_difference: float = 0.0


@dataclass
class Fixed:
    """What fix_restrained() held fixed."""
    atoms: list[int]
    n_free_atoms: int
    reasons: dict[str, int]


@dataclass
class CaseResult:
    deposit: cifref.Deposit
    model: shelx_build.ShelxModel
    reflection_report: reflections.Report
    initial: object                 # Statistics of the deposited model
    cycles: list
    final_free_variables: dict
    deposited_free_variables: dict
    non_h: AtomShifts
    hydrogens: AtomShifts
    seconds: float = 0.0
    fixed: Fixed | None = None


reflection_options = reflections.options_for


# instructions whose atoms are held fixed by fix_restrained(): the restraints
# (also as written, in case an interpretation differs) and those takanawa does
# not apply yet
_RESTRAINT_LIKE = {"DFIX", "DANG", "SADI", "FLAT", "SIMU", "DELU", "RIGU", "ISOR",
                   "SAME", "CHIV", "EADP", "EXYZ", "BUMP", "NCSY"}


def fix_restrained(model):
    """Hold fixed every atom a restraint (or an unapplied SAME, EADP, ...)
    depends on, and drop the restraints.

    At SHELXL's converged model the derivative of the data term with respect
    to any parameter that no restraint involves is zero, so refining only the
    remaining atoms against the data must start with shifts close to zero if
    takanawa's data term is SHELXL's.  Riding hydrogens bring in their pivot
    and the pivot's neighbours; rigid and rotating groups are fixed whole.
    """
    xs = model.xray_structure
    ins = model.ins
    fixed, reasons = set(), {}

    def add(indices, why):
        new = set(indices) - fixed
        fixed.update(new)
        reasons[why] = reasons.get(why, 0) + len(new)

    for name, proxies in vars(model.restraints_manager).items():
        if not name.endswith("proxies") or proxies is None:
            continue
        for p in proxies:
            seqs = p.i_seqs
            if name == "bond_similarity_proxies":
                seqs = [i for pair in seqs for i in pair]
            add(seqs, name.replace("_proxies", ""))
    if ins is not None:
        for r in ins.by_keyword(*_RESTRAINT_LIKE):
            for residue in shelx_insfile.residues_of(ins, r):
                named = shelx_insfile.named_atoms(ins, r, residue)
                add(named, r.keyword)
                if r.keyword == "SAME":
                    # compared with as many non-H atoms following SAME
                    following = [a.index for a in ins.atoms
                                 if a.record.first_line > r.first_line
                                 and a.element.upper() not in ("H", "D")]
                    add(following[:len(named)], "SAME (following atoms)")
    connectivity = model.connectivity_table()
    table = connectivity.pair_asu_table.extract_pair_sym_table(
        skip_j_seq_less_than_i_seq=False, all_interactions_from_inside_asu=True)
    # the atoms that take their occupancy from one free variable (FVAR n): takanawa refuses one
    # that is refined for some of them and not for the others (spec 6.6, D-76), so they are held together
    sharing = {}
    for atom in ins.atoms if ins is not None else ():
        if atom.sof.kind in ("fv", "fv_minus_1"):
            sharing.setdefault(atom.sof.free_variable, set()).add(atom.index)
    while True:
        before = len(fixed)
        for group in model.afix_groups:
            members = set(group.atoms) | ({group.pivot} if group.pivot is not None else set())
            if not members & fixed:
                continue
            add(members, "group of a restrained atom")
            if group.pivot is not None and group.kind in ("riding_h", "riding", "rotating"):
                add(table[group.pivot].keys(), "neighbours of a restrained group's pivot")
        for members in sharing.values():
            if members & fixed:
                add(members, "shares an occupancy free variable with a held atom")
        if len(fixed) == before:
            break
    for c in model.constraints:
        indices = set(getattr(c, "constrained_site_indices", ()) or getattr(c, "indices", ()))
        if indices & fixed:
            for attr in ("rotating", "rotatable", "stretching", "sizeable"):
                if hasattr(c, attr):
                    setattr(c, attr, False)
    for i in fixed:
        f = xs.scatterers()[i].flags
        f.set_grad_site(False)
        f.set_grad_u_iso(False)
        f.set_grad_u_aniso(False)
        f.set_grad_occupancy(False)
    model.restraints_manager = None
    return Fixed(atoms=sorted(fixed), n_free_atoms=xs.scatterers().size() - len(fixed),
                 reasons=reasons)


def atom_shifts(deposited, refined, cif_labels, reference_atoms, hydrogens):
    """Compare two copies of the same structure atom by atom; su from the CIF.

    Hydrogen atoms are paired with the nearest refined hydrogen: smtbx may put
    the hydrogens of a CH2/CH3 group in a different order than SHELXL.
    """
    uc = refined.unit_cell()
    result = AtomShifts()
    distances = []
    refined_h = [sc for sc in refined.scatterers()
                 if sc.scattering_type in ("H", "D")]
    for i, (a, b) in enumerate(zip(deposited.scatterers(), refined.scatterers())):
        if (a.scattering_type in ("H", "D")) != hydrogens:
            continue
        if hydrogens:
            b = min(refined_h, key=lambda h: uc.distance(h.site, a.site))
        d = uc.distance(a.site, b.site)
        distances.append(d)
        if d >= result.max_distance:
            result.max_distance, result.max_distance_label = d, cif_labels[i]
        ref = reference_atoms.get(cif_labels[i])
        if ref is not None and all(ref.site_su):
            su = uc.length(col(ref.site_su).each_abs()) / 3 ** 0.5
            if su > 0 and (result.max_distance_over_su is None
                           or d / su > result.max_distance_over_su):
                result.max_distance_over_su = d / su
                result.max_distance_over_su_label = cif_labels[i]
        result.max_ueq_difference = max(
            result.max_ueq_difference,
            abs(a.u_iso_or_equiv(uc) - b.u_iso_or_equiv(uc)))
        result.max_occupancy_difference = max(
            result.max_occupancy_difference, abs(a.occupancy - b.occupancy))
    result.n = len(distances)
    if distances:
        result.median_distance = pystats.median(distances)
    return result


def run_case(deposit, n_cycles=3, weighting_b="smtbx", callback=None,
             restrained="as-is", **reflection_overrides):
    """restrained: 'as-is' (restraints as takanawa applies them) or 'fixed'
    (fix_restrained: restrained atoms held, restraints dropped)."""
    t0 = time.perf_counter()
    model = shelx_build.build(deposit.res_text,
                              disp_defaults=deposit.reference.dispersion)
    fixed = fix_restrained(model) if restrained == "fixed" else None
    deposited = model.xray_structure.deep_copy_scatterers()
    if deposit.hkl_text is None:
        raise ValueError("%s has no _shelx_hkl_file" % deposit.source)
    raw = reflections.read_hklf4(deposit.hkl_text,
                                 model.xray_structure.crystal_symmetry())
    fo_sq, report = reflections.prepare(
        raw, model.wavelength, reflection_options(model, **reflection_overrides))
    deposited_fv = {n: model.free_variables[n - 1]
                    for n in model.free_variable_links
                    if n - 1 < len(model.free_variables)}
    refinement = Refinement(model, fo_sq, weighting_b=weighting_b)
    initial = refinement.evaluate()
    cycles = refinement.run(n_cycles, callback=callback)
    xs = model.xray_structure
    atoms = deposit.reference.atoms
    return CaseResult(
        deposit=deposit, model=model, reflection_report=report,
        initial=initial, cycles=cycles,
        final_free_variables=refinement.free_variables(),
        deposited_free_variables=deposited_fv,
        non_h=atom_shifts(deposited, xs, model.cif_labels, atoms, hydrogens=False),
        hydrogens=atom_shifts(deposited, xs, model.cif_labels, atoms, hydrogens=True),
        seconds=time.perf_counter() - t0, fixed=fixed)


def _fmt(v, digits=4):
    if v is None:
        return "-"
    if isinstance(v, int):
        return str(v)
    return "%.*f" % (digits, v)


def agrees(reference, ours, decimals):
    """Equal when ours is rounded to the decimals the CIF value was given with."""
    if reference is None or ours is None:
        return None
    if isinstance(reference, int):
        return reference == ours
    return round(ours, decimals) == round(reference, decimals)


# the rows of the printed final statistics that are judged with the printing noise of D-52 (see
# compare.within_printed_noise), and the quantity each is: the sum of squares is the GooF's n - p
# times GooF^2, or A times wR2^2
NOISE_ROWS = {"wR2 (all)": "wr2", "GooF": "goof"}


def agrees_row(name, reference, decimals, ours, stats):
    """agrees() for one row of statistics_rows.  The wR2 and GooF of the CIF are the printed final
    statistics: with the `stats` they come from, they are judged with the printing noise (D-52).
    Where takanawa's wR2 is 0, A is not estimated and the printed rounding alone is judged (see
    compare._units).  The other rows, and the wR2 of the fo > 4 sigma reflections (not one of the
    final statistics), are compared to the printed digits as before."""
    quantity = NOISE_ROWS.get(name)
    if quantity is None or stats is None or reference is None or ours is None:
        return agrees(reference, ours, decimals)
    n_terms = stats.n_all - stats.n_parameters
    a = compare.sum_w_fo4(stats.goof, stats.wr2, n_terms)   # A = sum w Fo^4, takanawa's own value
    factor = a if quantity == "wr2" else n_terms
    return compare.within_printed_noise(reference, ours, decimals, factor, a)


def statistics_rows(result):
    """(name, reference, decimals, deposited model, after refinement, the statistics of the
    deposited model, the statistics after refinement); None for the free variables"""
    ref = result.deposit.reference
    dec = ref.decimals
    s0 = result.initial
    s1 = result.cycles[-1].stats if result.cycles else None
    def last(attr):
        return getattr(s1, attr) if s1 is not None else None
    rows = [
        ("R1 (Fo>4sig)", ref.r1_gt, dec.get("r1_gt", 4), s0.r1_gt, last("r1_gt")),
        ("R1 (all)", ref.r1_all, dec.get("r1_all", 4), s0.r1_all, last("r1_all")),
        ("wR2 (all)", ref.wr2_ref, dec.get("wr2_ref", 4), s0.wr2, last("wr2")),
        ("wR2 (Fo>4sig)", ref.wr2_gt, dec.get("wr2_gt", 4), s0.wr2_gt, last("wr2_gt")),
        ("GooF", ref.goof, dec.get("goof", 3), s0.goof, last("goof")),
        ("reflections (all)", ref.n_reflections, 0, s0.n_all, last("n_all")),
        ("reflections (Fo>4sig)", ref.n_reflections_gt, 0, s0.n_gt, last("n_gt")),
        ("parameters", ref.n_parameters, 0, s0.n_parameters, last("n_parameters")),
    ]
    out = [(name, reference, decimals, a, b, s0, s1)
           for name, reference, decimals, a, b in rows]
    for n, v in sorted(result.deposited_free_variables.items()):
        out.append(("FVAR %d" % n, v, 3, v, result.final_free_variables.get(n), None, None))
    return out


def format_result(result):
    last = "cycle %d" % len(result.cycles) if result.cycles else "-"
    lines = [
        "## %s (%s)" % (result.deposit.name, result.deposit.source.name),
        "",
        "| quantity | SHELXL (CIF) | deposited model | after %s | agrees |" % last,
        "|---|---:|---:|---:|---|",
    ]
    for name, ref, dec, a, b, stats_a, stats_b in statistics_rows(result):
        shown = 4 if dec else 0
        verdicts = [agrees_row(name, ref, dec, x, st)
                    for x, st in ((a, stats_a), (b, stats_b)) if x is not None]
        mark = "/".join("ok" if v else "DIFF" for v in verdicts if v is not None)
        lines.append("| %s | %s | %s | %s | %s |" % (
            name, _fmt(ref, dec), _fmt(a, max(shown, dec)),
            _fmt(b, max(shown, dec)), mark))
    rr = result.reflection_report
    lines += [
        "",
        "reflections: %d read, %d outside resolution limits, %d systematic "
        "absences, %d unique after merging (R(int) %s), %d removed by OMIT h k l"
        "%s, %d clipped by OMIT s; Friedel opposites %s" % (
            rr.n_read, rr.n_outside_resolution, rr.n_systematic_absences,
            rr.n_merged, _fmt(rr.r_int), rr.n_omitted_hkl,
            (" (not found: %s)" % rr.omit_hkl_not_found)
            if rr.omit_hkl_not_found else "",
            rr.n_clipped, "kept apart" if rr.anomalous_flag else "merged"),
    ]
    if result.fixed is not None:
        f = result.fixed
        lines.append("restrained atoms held fixed, restraints dropped: %d fixed, %d free (%s)"
                     % (len(f.atoms), f.n_free_atoms,
                        ", ".join("%s %d" % kv for kv in sorted(f.reasons.items()))))
    for label, s in (("non-H atoms", result.non_h), ("H atoms", result.hydrogens)):
        if not s.n:
            continue
        line = ("%s moved from the deposited model: median %.4f A, max %.4f A (%s)"
                % (label, s.median_distance, s.max_distance, s.max_distance_label))
        if s.max_distance_over_su is not None:
            line += ", max distance/su %.2f (%s)" % (
                s.max_distance_over_su, s.max_distance_over_su_label)
        line += ", max |dUeq| %.5f, max |docc| %.4f" % (
            s.max_ueq_difference, s.max_occupancy_difference)
        lines.append(line)
    if result.cycles:
        lines += ["", "| cycle | R1 (Fo>4sig) | wR2 | GooF | max shift/su | s |",
                  "|---:|---:|---:|---:|---:|---:|"]
        for c in result.cycles:
            lines.append("| %d | %.4f | %.4f | %.4f | %s | %.1f |" % (
                c.number, c.stats.r1_gt, c.stats.wr2, c.stats.goof,
                _fmt(c.max_shift_over_su, 3), c.seconds))
    if result.model.notes:
        lines += ["", "notes:"] + ["- %s" % n for n in result.model.notes]
    lines.append("")
    return "\n".join(lines)
