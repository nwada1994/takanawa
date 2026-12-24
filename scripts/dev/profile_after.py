"""Where the time of a takanawa run goes outside the cycles' product and restraints (issue #10, docs/findings/after-cycles-speed.md).

    PYTHONPATH=src python scripts/dev/profile_after.py cprofile OUT.prof NAME [takanawa options]   # cProfile, stats saved
    PYTHONPATH=src python scripts/dev/profile_after.py sections OUT.txt NAME [takanawa options]    # wall-clock sections
    python scripts/dev/profile_after.py show OUT.prof [REGEX [N]]                                  # read a saved cProfile

Run in the folder that has NAME.ins and NAME.hkl.  `sections` wraps the functions of SECTIONS (module:qualified name) in a
timer that keeps a stack, so that every second of the run is counted once: the time of a section is the time in it less
the time in the sections it calls.  The row `(rest of run)` is what no section takes.  cProfile makes small functions fat, so the
two are read together.
"""

import cProfile
import functools
import importlib
import pstats
import sys
import threading
import time

# (label, module:qualname).  The label is what the table shows; a function wrapped under two labels is not allowed, and a
# name that does not exist is skipped.  Sections that call each other are fine: a section's own time is without them.
SECTIONS = [
    ("run (the rest: start frame, listing)", "takanawa.job:run"),
    ("refine_files (the rest)", "takanawa.job:refine_files"),
    # reading and setting up
    ("read .ins (insfile.read)", "takanawa.shelx.insfile:read"),
    ("policy.check", "takanawa.shelx.policy:check"),
    ("read .hkl (read_hklf4)", "takanawa.reflections:read_hklf4"),
    ("build model (shelx.build.build)", "takanawa.shelx.build:build"),
    ("connectivity.build", "takanawa.shelx.connectivity:build"),
    ("connectivity_lines", "takanawa.bond_listing:connectivity_lines"),
    ("restraint tables: configure", "takanawa.job:_RestraintTables.configure"),
    ("restraint tables: write_summary", "takanawa.job:_RestraintTables.write_summary"),
    ("reflections.prepare", "takanawa.reflections:prepare"),
    ("statistics of reflections (listing_values)", "takanawa.listing_values:reflection_statistics_of"),
    ("_print_data", "takanawa.job:_print_data"),
    ("Refinement.__init__", "takanawa.refine:Refinement.__init__"),
    ("Refinement._setup", "takanawa.refine:Refinement._setup"),
    ("Refinement.evaluate (the rest)", "takanawa.refine:Refinement.evaluate"),
    # cycles
    ("Refinement.run (the rest)", "takanawa.refine:Refinement.run"),
    ("Refinement.cycle (the rest)", "takanawa.refine:Refinement.cycle"),
    ("Refinement._cycle (the rest)", "takanawa.refine:Refinement._cycle"),
    ("  _cycle: _atoms", "takanawa.refine:Refinement._atoms"),
    ("  _cycle: _moves", "takanawa.refine:Refinement._moves"),
    ("  _cycle: _limit_adps", "takanawa.refine:Refinement._limit_adps"),
    ("  _cycle: _statistics", "takanawa.refine:Refinement._statistics"),
    ("  _cycle: _shift_summary", "takanawa.refine:Refinement._shift_summary"),
    ("  _cycle: _damp_oscillation", "takanawa.refine:Refinement._damp_oscillation"),
    ("  _cycle: _occupancy_jacobian", "takanawa.refine:Refinement._occupancy_jacobian"),
    ("  _cycle: _verify_parameter_relations", "takanawa.refine:Refinement._verify_parameter_relations"),
    ("  _cycle: _set_weighting", "takanawa.refine:Refinement._set_weighting"),
    ("  _cycle: su_scale", "takanawa.refine:Refinement.su_scale"),
    ("  _cycle: _display_labels", "takanawa.refine:Refinement._display_labels"),
    ("  _cycle: _parameters", "takanawa.refine:Refinement._parameters"),
    ("  _cycle: stored_structure", "takanawa.refine:Refinement.stored_structure"),
    ("rows + product (native_rows.build, the rest)", "takanawa.native_rows:build"),
    ("normal_sums (product, threads)", "takanawa.native_rows:normal_sums"),
    ("intensities (Fc only, threads)", "takanawa.native_rows:intensities"),
    ("reduced_equations", "takanawa.native_rows:reduced_equations"),
    ("lapack.factorise (dpotrf)", "takanawa.lapack:factorise"),
    ("lapack.Factor.inverse (dpotri)", "takanawa.lapack:Factor.inverse"),
    ("lapack.Factor.solve (dpotrs)", "takanawa.lapack:Factor.solve"),
    ("_make_cycle_tables (the rest)", "takanawa.refine:Refinement._make_cycle_tables"),
    ("cycle_tables (the rest)", "takanawa.cycle_tables:cycle_tables"),
    ("cycle_tables._correlation", "takanawa.cycle_tables:_correlation"),
    ("tables.show (cycle listing)", "takanawa.job:_RestraintTables.show"),
    ("restraints: Rows.add_to", "takanawa.restraints:Rows.add_to"),
    ("restraints: evaluate_distances", "takanawa.restraints:evaluate_distances"),
    ("restraints: evaluate_chiv", "takanawa.restraints:evaluate_chiv"),
    ("restraints: evaluate_sump", "takanawa.restraints:evaluate_sump"),
    ("restraints: evaluate_delu", "takanawa.restraints:evaluate_delu"),
    ("restraints: evaluate_rigu", "takanawa.restraints:evaluate_rigu"),
    ("restraints: evaluate_similar_adp", "takanawa.restraints:evaluate_similar_adp"),
    ("restraints: evaluate_flat", "takanawa.restraints:evaluate_flat"),
    ("restraints: evaluate_equivalent_distances", "takanawa.restraints:evaluate_equivalent_distances"),
    # after the cycles
    ("weighting.suggest_for_with_limit", "takanawa.weighting:suggest_for_with_limit"),
    ("_difference_map (the rest)", "takanawa.job:_difference_map"),
    ("  fourier_data_at/fourier_data", "takanawa.refine:Refinement.fourier_data"),
    ("  fourier_data._fourier_data_at_scale", "takanawa.refine:Refinement._fourier_data_at_scale"),
    ("  fourier_data.structure_factors", "takanawa.fourier_data:structure_factors"),
    ("  fourier.difference_map (the rest)", "takanawa.fourier:difference_map"),
    ("  fourier.limit_plane_indices", "takanawa.fourier:limit_plane_indices"),
    ("  fourier.density_on_grid", "takanawa.fourier:density_on_grid"),
    ("  fourier.extrema", "takanawa.fourier:extrema"),
    ("  fourier.peak_list", "takanawa.fourier:peak_list"),
    ("write_res (peak_lines, tail_lines, write)", "takanawa.shelx.write_res:write"),
    ("write_res.peak_lines", "takanawa.shelx.write_res:peak_lines"),
    ("write_res.tail_lines", "takanawa.shelx.write_res:tail_lines"),
    ("_htab_for_res", "takanawa.job:_htab_for_res"),
    ("_fcf_document (the rest)", "takanawa.job:_fcf_document"),
    ("fcf.document (the rest)", "takanawa.fcf:document"),
    ("fcf.write", "takanawa.fcf:write"),
    ("_final (the rest)", "takanawa.job:_final"),
    ("_final_hydrogens", "takanawa.job:_final_hydrogens"),
    ("_print_atoms (the rest)", "takanawa.job:_print_atoms"),
    ("atom_listing.atom_rows (the rest)", "takanawa.atom_listing:atom_rows"),
    ("Refinement.full_covariance (the rest)", "takanawa.refine:Refinement.full_covariance"),
    ("Refinement.build_covariance (the rest)", "takanawa.refine:Refinement.build_covariance"),
    ("Refinement._build_covariance_of", "takanawa.refine:Refinement._build_covariance_of"),
    ("Refinement.free_variable_su", "takanawa.refine:Refinement.free_variable_su"),
    ("absolute_structure.ordinary", "takanawa.absolute_structure:ordinary"),
    ("_rms_lines", "takanawa.job:_rms_lines"),
    ("_principal_displacements", "takanawa.job:_principal_displacements"),
    ("_analysis_of_variance", "takanawa.job:_analysis_of_variance"),
    ("most_disagreeable", "takanawa.refine:Refinement.most_disagreeable"),
    ("_bond_tables (the rest)", "takanawa.job:_bond_tables"),
    ("_geometry_tables (the rest)", "takanawa.job:_geometry_tables"),
    ("geometry_listing.conf_lines", "takanawa.geometry_listing:conf_lines"),
    ("r1_after_friedel_merging", "takanawa.refine:Refinement.r1_after_friedel_merging"),
    ("_print_difference_map (the rest)", "takanawa.job:_print_difference_map"),
    ("_print_peaks", "takanawa.job:_print_peaks"),
    ("Listing.flush / line", "takanawa.job:Listing.flush"),
]


def wrap_all(sections):
    totals = {}
    stack = []

    def make(label, function):
        @functools.wraps(function)
        def timed(*args, **kwargs):
            if threading.current_thread() is not threading.main_thread():
                return function(*args, **kwargs)
            started = time.perf_counter()
            stack.append(0.0)
            try:
                return function(*args, **kwargs)
            finally:
                elapsed = time.perf_counter() - started
                inner = stack.pop()
                row = totals.setdefault(label, [0.0, 0.0, 0])
                row[0] += elapsed - inner
                row[1] += elapsed
                row[2] += 1
                if stack:
                    stack[-1] += elapsed
        return timed

    for label, target in sections:
        module_name, _, qualname = target.partition(":")
        module = importlib.import_module(module_name)
        owner, _, name = qualname.rpartition(".")
        holder = module
        try:
            for part in owner.split(".") if owner else ():
                holder = getattr(holder, part)
            function = getattr(holder, name)
        except AttributeError:
            print("section skipped (no such function):", target, file=sys.stderr)
            continue
        setattr(holder, name, make(label, function))
    return totals


def sections_of(path, argv, extra=()):
    from takanawa import cli

    totals = wrap_all([*SECTIONS, *extra])
    started = time.perf_counter()
    code = cli.main(argv)
    whole = time.perf_counter() - started
    lines = ["%-44s %9s %9s %7s" % ("section", "self s", "incl s", "calls")]
    for label, (own, inclusive, calls) in sorted(totals.items(), key=lambda item: -item[1][0]):
        lines.append("%-44s %9.3f %9.3f %7d" % (label, own, inclusive, calls))
    lines.append("%-44s %9.3f" % ("whole (cli.main)", whole))
    with open(path, "w") as handle:
        handle.write("\n".join(lines) + "\n")
    return code


def main(argv):
    mode, out, rest = argv[0], argv[1], argv[2:]
    if mode == "cprofile":
        from takanawa import cli
        profile = cProfile.Profile()
        try:
            profile.runcall(cli.main, rest)
        finally:
            profile.dump_stats(out)
    elif mode == "sections":
        sections_of(out, rest)
    elif mode == "show":
        stats = pstats.Stats(out)
        pattern = rest[0] if rest else "takanawa"
        count = int(rest[1]) if len(rest) > 1 else 40
        stats.sort_stats("tottime").print_stats(pattern, count)
        stats.sort_stats("cumulative").print_stats(pattern, count)
    else:
        sys.exit(__doc__)


if __name__ == "__main__":
    main(sys.argv[1:])
