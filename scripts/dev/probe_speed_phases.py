"""Time the phases of one takanawa run in one process (step P-0 speed survey).

    PYTHONPATH=src env/bin/python scripts/dev/probe_speed_phases.py NAME THREADS [--json FILE] [--proto "OPTIONS"]

Run it in a folder that holds NAME.ins and NAME.hkl (probe_speed_prepare.py makes them).  It sets
OMP_NUM_THREADS and OPENBLAS_NUM_THREADS as `takanawa -tN` does, wraps the functions listed in
WRAPPED with a wall-clock timer (inclusive times: a function's time contains those of the
functions it calls), replaces `normal_eqns.data_normal_equations` by a copy with timers between
its statements, runs `job.run`, and prints the table.  Nothing here is in the product; the copy of
`data_normal_equations` handles the plain path (no twin, EXTI, SWAT or Debye-Waller correction)
and the product's function is called, untimed in its parts, for any other input.

Step P-3: `--proto "--fork 8 --syrk accelerate"` (the options of probe_speed_proto.py, without NAME and -tN)
puts the prototype's data_normal_equations in place of that copy: its total is timed here, and its parts (the
rows of the workers, the sums, the product, the wait for the workers, the sum of the parts) are added from its
summary.  The functions of step P-2 (the inverse of the normal matrix by dpotri, the direct sums) are timed too.
"""

from __future__ import annotations

import collections
import functools
import json
import os
import resource
import sys
import time

TOTAL = collections.OrderedDict()
COUNT = collections.Counter()


def timed(label, fn):
    @functools.wraps(fn)
    def wrapper(*args, **kwargs):
        started = time.perf_counter()
        try:
            return fn(*args, **kwargs)
        finally:
            TOTAL[label] = TOTAL.get(label, 0.0) + time.perf_counter() - started
            COUNT[label] += 1
    return wrapper


def patch(owner, attr, label):
    TOTAL.setdefault(label, 0.0)
    setattr(owner, attr, timed(label, getattr(owner, attr)))


def add(label, seconds, count=1):
    TOTAL[label] = TOTAL.get(label, 0.0) + seconds
    COUNT[label] += count


def instrumented_data_normal_equations(original, np, flex, normal_eqns):
    """A copy of normal_eqns.data_normal_equations with timers between the statements."""
    clock = time.perf_counter
    meta = {}

    def data_normal_equations(ls):
        plain = (getattr(ls, "dw_correction", None) is None
                 and getattr(ls, "swat", None) is None
                 and ls.reparametrisation.extinction is None
                 and not len(ls.observations.merohedral_components)
                 and not len(ls.observations.twin_fractions))
        if not plain:
            return original(ls)
        t0 = clock()
        normal_eqns._refuse_unsupported_corrections(ls)
        jac = ls.reparametrisation.jacobian_transpose_matching_grad_fc()
        indices = ls.observations.fo_sq.indices()
        fo = ls.observations.fo_sq.data().as_numpy_array()
        fc = ls.fc_sq.data().as_numpy_array()
        weights = ls.weights.as_numpy_array()
        n = jac.n_rows
        meta["n_reflections"] = len(indices)
        meta["n_independent"] = n
        meta["n_full_parameters"] = jac.n_cols
        normal = np.zeros((n, n))
        yo_grad = flex.double(n, 0)
        yc_grad = flex.double(n, 0)
        yc2 = yoyc = 0.0
        linearisation = ls.one_h_linearisation
        add("    dne setup", clock() - t0)
        t_lin = t_jac = t_np = t_axpy = t_blas = 0.0
        for start in range(0, len(indices), normal_eqns.BLOCK_SIZE):
            end = min(start + normal_eqns.BLOCK_SIZE, len(indices))
            design = np.empty((end - start, n))
            for row, index in enumerate(range(start, end)):
                a = clock()
                linearisation.linearise(indices[index])
                observable_grad = linearisation.grad_observable
                b = clock()
                grad = jac * observable_grad
                c = clock()
                design[row] = grad.as_numpy_array()
                d = clock()
                w, o, cc = float(weights[index]), float(fo[index]), float(fc[index])
                yo_grad += grad * (w * o)
                yc_grad += grad * (w * cc)
                yc2 += w * cc * cc
                yoyc += w * o * cc
                e = clock()
                t_lin += b - a
                t_jac += c - b
                t_np += d - c
                t_axpy += e - d
            a = clock()
            sw = np.sqrt(weights[start:end])
            design *= sw[:, None]
            normal += design.T @ design
            t_blas += clock() - a
        add("    dne linearise(h): Fc and dFc/dparameters of one reflection (C++)", t_lin, len(indices))
        add("    dne jac * grad: sparse constraint Jacobian times the gradient (C++)", t_jac, len(indices))
        add("    dne grad -> numpy design row", t_np, len(indices))
        add("    dne yo_grad, yc_grad, sums (flex, one reflection at a time)", t_axpy, len(indices))
        add("    dne block product: sqrt(w) * design, design.T @ design (BLAS-3)", t_blas)
        t0 = clock()
        yo_grad = yo_grad.as_numpy_array()
        yc_grad = yc_grad.as_numpy_array()
        k = ls.scale_factor()
        ls.scale_cross = (k * yc_grad.copy(), yc2)
        grad_k = (yo_grad - 2 * k * yc_grad) / yc2
        rhs = k * (yo_grad - k * yc_grad) + grad_k * (yoyc - k * yc2)
        normal *= k * k
        normal += k * (np.outer(yc_grad, grad_k) + np.outer(grad_k, yc_grad))
        normal += yc2 * np.outer(grad_k, grad_k)
        normal /= ls.sum_w_yo_sq()
        rhs /= ls.sum_w_yo_sq()
        result = flex.double(normal[np.triu_indices(n)]), flex.double(rhs)
        add("    dne final: outer products, pack the upper triangle", clock() - t0)
        return result

    return data_normal_equations, meta


def main(argv):
    name, threads = argv[0], int(argv[1])
    json_path = argv[argv.index("--json") + 1] if "--json" in argv else None
    proto = argv[argv.index("--proto") + 1].split() if "--proto" in argv else None
    workers = int(proto[proto.index("--fork") + 1]) if proto and "--fork" in proto else 1
    for var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
        os.environ[var] = str(threads)
    if proto:
        os.environ["VECLIB_MAXIMUM_THREADS"] = "1" if workers > 1 else str(threads)
    started = time.perf_counter()
    import numpy as np
    from cctbx.array_family import flex
    from scitbx.lstbx import normal_eqns_solving
    from smtbx.refinement import least_squares
    from takanawa import job, normal_eqns, refine, restraints, reflections
    from takanawa.shelx import build, connectivity, insfile
    imported = time.perf_counter() - started

    # the job
    for fn in ("refine_files", "_final", "_fcf_text", "_difference_map", "_print_atoms",
               "_geometry_tables", "_bond_tables", "_analysis_of_variance", "_htab_for_res",
               "_principal_displacements", "_print_peaks", "_print_difference_map"):
        if hasattr(job, fn):
            patch(job, fn, "job." + fn)
    patch(insfile, "read", "  insfile.read")
    patch(reflections, "read_hklf4", "  reflections.read_hklf4")
    patch(build, "build", "  shelx.build.build")
    patch(connectivity, "build", "  connectivity.build")
    patch(reflections, "prepare", "  reflections.prepare")
    from takanawa import weighting
    patch(weighting, "suggest_for_with_limit", "  weighting.suggest_for_with_limit")
    from takanawa.shelx import write_res
    patch(write_res, "write", "  write_res.write")
    patch(write_res, "peak_lines", "  write_res.peak_lines")
    # the refinement
    R = refine.Refinement
    for fn, label in (("__init__", "  Refinement.__init__"), ("evaluate", "  Refinement.evaluate (objective-only passes)"),
                      ("run", "  Refinement.run (the cycles)"),
                      ("cycle", "    cycle"), ("_setup", "      _setup (reparametrisation, ls object)"),
                      ("_occupancy_jacobian", "      _occupancy_jacobian (dense Jacobian)"),
                      ("_make_cycle_tables", "      _make_cycle_tables"),
                      ("_limit_adps", "      _limit_adps"), ("_statistics", "      _statistics"),
                      ("_shift_summary", "      _shift_summary"), ("_moves", "      _moves"),
                      ("_verify_parameter_relations", "      _verify_parameter_relations"),
                      ("_update_riding_u", "        _update_riding_u"),
                      ("fourier_data", "  Refinement.fourier_data"),
                      ("r1_after_friedel_merging", "  Refinement.r1_after_friedel_merging"),
                      ("full_covariance", "  Refinement.full_covariance"),
                      ("build_covariance", "  Refinement.build_covariance"),
                      ("free_variable_su", "  Refinement.free_variable_su"),
                      ("most_disagreeable", "  Refinement.most_disagreeable"),
                      ("stored_structure", "  Refinement.stored_structure")):
        if hasattr(R, fn):
            patch(R, fn, label)
    # the solver's calls
    patch(normal_eqns_solving.naive_iterations_with_damping_and_shift_limit, "do",
          "      solver.do (build_up, damping, solve, do_scale_shifts, step_forward)")
    patch(normal_eqns_solving.journaled_non_linear_ls, "build_up",
          "        build_up (a full build: objective pass + restraints + data normal equations)")
    patch(normal_eqns_solving.journaled_non_linear_ls, "solve", "        solve (Cholesky of the normal matrix)")
    patch(normal_eqns_solving.naive_iterations_with_damping_and_shift_limit, "do_scale_shifts",
          "        do_scale_shifts (inverts the normal matrix for the su)")
    patch(normal_eqns_solving.iterations, "do_damping", "        do_damping")
    original_class = least_squares.crystallographic_ls_class

    def patched_class(*a, **k):
        K = original_class(*a, **k)
        K.build_up = timed("          smtbx build_up (objective-only Fc pass, C++ threads)", K.build_up)
        K.covariance_matrix = timed("          smtbx covariance_matrix (inverse_of_u_transpose_u)", K.covariance_matrix)
        K.step_forward = timed("        step_forward (apply shifts, linearise, store)", K.step_forward)
        return K
    least_squares.crystallographic_ls_class = patched_class
    for fn in ("evaluate_distances", "evaluate_chiv", "evaluate_sump", "evaluate_delu", "evaluate_rigu",
               "evaluate_similar_adp", "evaluate_flat", "evaluate_equivalent_distances"):
        if hasattr(restraints, fn):
            patch(restraints, fn, "          restraints." + fn)
    from takanawa import dwcut, inverse
    patch(inverse, "inverse_of_packed_u", "          dpotri inverse (inverse.inverse_of_packed_u, with the packing)")
    patch(inverse.KeptInverse, "__call__", "        KeptInverse call (hash, dpotri or the kept copy)")
    patch(dwcut, "structure_factors", "          dwcut.structure_factors (cctbx direct sum, one thread)")
    proto_info = {}
    if proto:
        sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
        import probe_speed_proto
        syrk = proto[proto.index("--syrk") + 1] if "--syrk" in proto else "numpy"
        instrumented = probe_speed_proto.make_data_normal_equations(np, flex, syrk, workers, proto_info,
                                                                    "--numpy-sums" in proto)
        meta = {"proto": " ".join(proto)}
    else:
        instrumented, meta = instrumented_data_normal_equations(
            normal_eqns.data_normal_equations, np, flex, normal_eqns)
    refine.data_normal_equations = timed("        data_normal_equations", instrumented)

    stream = open(os.devnull, "w")
    t0 = time.perf_counter()
    job.run(name, threads=threads, stream=stream, flags={"t": threads})
    total = time.perf_counter() - t0
    rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 2 ** 20     # macOS: bytes -> MiB
    print("%s -t%d: job.run %.2f s, imports %.2f s, peak RSS %.0f MiB; %s" % (
        name, threads, total, imported, rss, meta))
    if proto_info:
        d = proto_info["dne"]
        for label, key in (("    proto: workers' rows (linearise, Jacobian, design row, flex sums; the slowest worker, summed over the calls)", "rows_max"),
                           ("    proto: workers' right-hand sums by numpy (--numpy-sums only; the slowest worker)", "sums_max"),
                           ("    proto: workers' block product (the slowest worker)", "product_max"),
                           ("    proto: slowest worker in all", "worker_total_max"),
                           ("    proto: quickest worker in all", "worker_total_min"),
                           ("    proto: the parent's wait for the workers (fork to the last waitpid)", "wait"),
                           ("    proto: the parent adds the parts of the workers", "sum"),
                           ("    proto: outer products, pack the upper triangle", "final")):
            add(label, d[key], d["forked"] or d["serial_copy"])
    print("%-92s %9s %8s" % ("phase (inclusive)", "seconds", "calls"))
    for label, seconds in TOTAL.items():
        print("%-92s %9.3f %8d" % (label, seconds, COUNT[label]))
    if proto_info:
        print("proto summary:", {k: v for k, v in proto_info.items() if k != "dne"})
    if json_path:
        with open(json_path, "w") as f:
            json.dump({"name": name, "threads": threads, "job_run": total, "imports": imported,
                       "rss_mib": rss, "meta": meta,
                       "phases": {k.strip(): [v, COUNT[k]] for k, v in TOTAL.items()},
                       "proto": {k: v for k, v in proto_info.items()}}, f, indent=1)


if __name__ == "__main__":
    main(sys.argv[1:])
