"""Measure public smtbx design-matrix APIs without changing the product.

Run with PYTHONPATH=src and the project's Python. JSON results go under out/.
Threads are configured before importing numpy, as in the product CLI.
"""

from __future__ import annotations

import argparse
import gc
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import time

try:
    import resource
except ImportError:  # Keep the algebra helpers importable on Windows.
    resource = None


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cif", type=Path)
    parser.add_argument("--threads", type=int, default=1)
    parser.add_argument("--repeat", type=int, default=2)
    parser.add_argument("--blocks", default="2048,8192")
    parser.add_argument("--mode", choices=("metadata", "measure", "memory"), default="measure")
    parser.add_argument("--output", type=Path)
    return parser.parse_args()


def configure(threads):
    for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS",
                "VECLIB_MAXIMUM_THREADS"):
        os.environ[key] = str(threads)


def load(path):
    from takanawa.dev import cifref, shelxl
    from takanawa.shelx import build
    from takanawa import reflections
    from takanawa.refine import Refinement

    deposit = cifref.read_deposit(path)
    # This probe compares engines, not SHELXL. No dispersion is learned by running it.
    text = shelxl.edited(deposit.res_text, drop={"ACTA", "EXTI", "TWIN", "BASF",
        "DFIX", "DANG", "SADI", "FLAT", "SIMU", "DELU", "RIGU", "ISOR",
        "SAME", "CHIV", "SUMP", "BUMP", "XNPD"}, ls_cycles=1)
    model = build.build(text, disp_defaults=deposit.reference.dispersion)
    raw = reflections.read_hklf4(deposit.hkl_text, build.crystal_symmetry(model.ins))
    fo, report = reflections.prepare(raw, model.wavelength, reflections.options_for(model))
    model.restraints_manager = None
    return Refinement(model, fo, riding_u="shelxl")


def metadata(r):
    xs = r.model.xray_structure
    return dict(reflections=r.fo_sq.size(), parameters=r.n_parameters,
                independent=r.reparametrisation.n_independents,
                space_group=str(xs.space_group_info()),
                centric=xs.space_group().is_centric(), atoms=xs.scatterers().size(),
                special_positions=list(xs.special_position_indices()),
                riding_u=len(r.riding_u), constraints=len(r.constraints),
                anisotropic=sum(s.flags.use_u_aniso() for s in xs.scatterers()),
                max_fdp=max(abs(s.fdp) for s in xs.scatterers()), a=r.a, b=r.b)


def timed(fn):
    start = time.perf_counter()
    result = fn()
    return result, time.perf_counter() - start


def rss():
    if resource is None:
        return None
    # macOS reports bytes (Linux reports KiB).
    value = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return value / (1024 ** 3 if sys.platform == "darwin" else 1024 ** 2)


def np_array(value):
    import numpy as np
    return np.asarray(value.as_numpy_array())


def packing(matrix):
    import numpy as np
    return matrix[np.triu_indices(len(matrix))]


def unpack(packed):
    return np_array(packed.matrix_packed_u_as_symmetric()).copy()


def error(actual, reference):
    import numpy as np
    delta = np.abs(actual - reference)
    scale = max(float(np.max(np.abs(reference))), np.finfo(float).tiny)
    return dict(max_abs=float(delta.max()), max_relative=float(delta.max() / scale))


def direct_blocks(r, block):
    """Return unweighted d|F|^2/dx using public C++ linearisation and sparse J."""
    import numpy as np
    f = r.ls.one_h_linearisation
    jac = r.reparametrisation.jacobian_transpose_matching_grad_fc()
    indices = r.fo_sq.indices()
    for start in range(0, len(indices), block):
        end = min(start + block, len(indices))
        design = np.empty((end - start, jac.n_rows), dtype=np.float64)
        fc = np.empty(end - start, dtype=np.complex128)
        obs = np.empty(end - start)
        for row, index in enumerate(range(start, end)):
            f.linearise(indices[index])
            fc[row], obs[row] = f.f_calc, f.observable
            design[row] = np_array(jac * f.grad_observable)
        yield start, design, fc, obs


def normal_sums(blocks, fo, w):
    """Accumulate sufficient statistics before eliminating the separable scale."""
    import numpy as np
    normal = None
    yo_grad = yc_grad = None
    yo2 = yoyc = yc2 = 0.0
    for start, design, _, obs in blocks:
        sl = slice(start, start + len(obs))
        sw = np.sqrt(w[sl])
        design = design * sw[:, None]
        yo, yc = fo[sl] * sw, obs * sw
        this_normal = design.T @ design
        this_yo, this_yc = design.T @ yo, design.T @ yc
        if normal is None:
            normal, yo_grad, yc_grad = this_normal, this_yo, this_yc
        else:
            normal += this_normal
            yo_grad += this_yo
            yc_grad += this_yc
        yo2 += yo @ yo
        yoyc += yo @ yc
        yc2 += yc @ yc
    k = yoyc / yc2
    grad_k = (yo_grad - 2 * k * yc_grad) / yc2
    rhs = k * (yo_grad - k * yc_grad) + grad_k * (yoyc - k * yc2)
    normal *= k * k
    normal += k * (np.outer(yc_grad, grad_k) + np.outer(grad_k, yc_grad))
    normal += yc2 * np.outer(grad_k, grad_k)
    return normal / yo2, rhs / yo2, float(k)


def finish(r, normal, rhs):
    """Use the product's origin fixing, regularisation, damping and shift limit."""
    import numpy as np
    from cctbx.array_family import flex
    from scitbx import linalg
    from scitbx.lstbx import normal_eqns
    from takanawa.refine import _regularize_unidentifiable_columns

    # Build only the origin restraints, then add them to the independently built data term.
    origin = normal_eqns.linear_ls(len(rhs))
    ls = r.ls
    ls.origin_fixing_restraint.add_to(origin,
        r.reparametrisation.jacobian_transpose_matching_grad_fc(),
        r.reparametrisation.asu_scatterer_parameters)
    packed = origin.normal_matrix_packed_u()
    packed += flex.double(packing(normal))
    origin_rhs = origin.right_hand_side()
    origin_rhs += flex.double(rhs)
    affected = _regularize_unidentifiable_columns(packed, origin.right_hand_side())
    before = unpack(packed)
    right = np_array(origin.right_hand_side()).copy()
    packed.matrix_packed_u_diagonal_add_in_place(r.damping / 1000 * packed.matrix_packed_u_diagonal())
    _, solve_s = timed(origin.solve)
    covariance, cov_s = timed(lambda: linalg.inverse_of_u_transpose_u(
        origin.cholesky_factor_packed_u()))
    covariance *= ls.chi_sq() / ls.sum_w_yo_sq()
    shift = np_array(origin.solution()).copy()
    max_ratio = float(np.max(np.abs(shift) / np.sqrt(np_array(covariance.matrix_packed_u_diagonal()))))
    if max_ratio > r.limse:
        shift *= r.limse / max_ratio
    return before, right, shift, dict(solve_s=solve_s, covariance_s=cov_s,
                                      regularized=list(affected))


def measure(path, threads, blocks):
    import numpy as np
    from cctbx import xray
    from cctbx.array_family import flex
    from smtbx.refinement import least_squares as lsmod
    from takanawa.job import _set_threads
    from scitbx.lstbx import normal_eqns
    from takanawa.refine import _regularize_unidentifiable_columns

    class Reference(lsmod.crystallographic_ls_class(
            normal_eqns.non_linear_ls_with_separable_scale_factor_BLAS_2)):
        def build_up(self, objective_only=False):
            super().build_up(objective_only=objective_only)
            if not objective_only:
                self.regularized_columns = _regularize_unidentifiable_columns(
                    self.normal_matrix_packed_u(), self.opposite_of_gradient())

    _set_threads(threads)
    # The true/false template instances have separate static thread counters.
    lsmod.build_design_matrix.available_threads = threads
    r = load(path)
    data = metadata(r)
    data["rss_setup_gib"] = rss()
    r.ls.build_up(objective_only=True)
    scale = r.ls.scale_factor()
    _, data["fc_only_s"] = timed(lambda: r.ls.build_up(objective_only=True))
    scale = r.ls.scale_factor()
    r.scale = scale
    r._setup()
    # Keep this measurement's BLAS-2 reference after the product moves to BLAS-3.
    r.ls = Reference(r.fo_sq.as_xray_observations(), r.reparametrisation,
        weighting_scheme=lsmod.mainstream_shelx_weighting(r.a, r.b),
        initial_scale_factor=scale, may_parallelise=True)
    _, data["baseline_build_s"] = timed(r.ls.build_up)
    baseline_n = unpack(r.ls.normal_matrix_packed_u())
    baseline_b = np_array(r.ls.opposite_of_gradient()).copy()
    packed = r.ls.normal_matrix_packed_u()
    packed.matrix_packed_u_diagonal_add_in_place(r.damping / 1000 * packed.matrix_packed_u_diagonal())
    _, data["baseline_solve_s"] = timed(r.ls.solve)
    cov, data["baseline_covariance_s"] = timed(r.ls.covariance_matrix)
    base_shift = np_array(r.ls.step()).copy()
    ratio = np.max(np.abs(base_shift) / np.sqrt(np_array(cov.matrix_packed_u_diagonal())))
    if ratio > r.limse:
        base_shift *= r.limse / ratio
    del cov
    r._setup()
    r.reparametrisation.linearise()
    r.reparametrisation.store()
    result, data["wrapped_design_and_blas2_s"] = timed(lambda: lsmod.build_design_matrix(
        r.ls, r.fo_sq.as_xray_observations(), flex.complex_double(), r.ls.weighting_scheme,
        scale, r.ls.one_h_linearisation,
        r.reparametrisation.jacobian_transpose_matching_grad_fc(),
        xray.dummy_extinction_correction(), False, True))
    matrix, data["numpy_export_s"] = timed(lambda: np_array(result.design_matrix()))
    data["design_shape"] = list(matrix.shape)
    data["design_gib"] = matrix.nbytes / 1024 ** 3
    data["numpy_owns_data"] = bool(matrix.flags.owndata)
    copy, data["numpy_copy_s"] = timed(matrix.copy)
    del copy
    data["rss_after_design_copy_gib"] = rss()
    obs = np_array(result.observables()).copy()
    w = np_array(result.weights()).copy()
    fo = np_array(r.fo_sq.data())
    r.ls.chi_sq_data_and_restraints = r.ls.chi_sq()
    # covariance_matrix uses restrained_goof(), which delegates to chi_sq().
    matrix_checks = []
    for block in [len(matrix), *blocks]:
        def chunks():
            for start in range(0, len(matrix), block):
                yield start, matrix[start:start + block], None, obs[start:start + block]
        (n, b, k), seconds = timed(lambda: normal_sums(chunks(), fo, w))
        # Save the raw API data normal equations for an independent comparison too.
        raw_n = unpack(r.ls.normal_matrix_packed_u())
        raw_b = np_array(r.ls.opposite_of_gradient()).copy()
        raw_errors = dict(normal=error(n, raw_n), rhs=error(b, raw_b))
        n, b, shift, times = finish(r, n, b)
        matrix_checks.append(dict(block=block, multiply_s=seconds,
            normal=error(n, baseline_n), rhs=error(b, baseline_b),
            shift=error(shift, base_shift), raw=raw_errors, **times))
        del n, b
    data["matrix_checks"] = matrix_checks
    del matrix, result
    gc.collect()
    data["direct_checks"] = []
    for block in blocks:
        # Measure generation independently, then generation + BLAS-3 in one streaming pass.
        count = 0
        start = time.perf_counter()
        obs_error = 0.0
        for offset, design, fc, val in direct_blocks(r, block):
            count += len(val)
            obs_error = max(obs_error, float(np.max(np.abs(val - obs[offset:offset + len(val)]))))
        generation = time.perf_counter() - start
        del design, fc, val
        (n, b, k), seconds = timed(lambda: normal_sums(direct_blocks(r, block), fo, w))
        n, b, shift, times = finish(r, n, b)
        data["direct_checks"].append(dict(block=block, generation_s=generation,
            generation_and_multiply_s=seconds, count=count, observable_max_abs=obs_error,
            normal=error(n, baseline_n), rhs=error(b, baseline_b),
            shift=error(shift, base_shift), **times))
    data["rss_peak_gib"] = rss()
    return data


def streaming_memory(path, threads, block):
    """Isolated streaming RSS: no full design matrix or reference normal matrix."""
    from takanawa.job import _set_threads

    _set_threads(threads)
    r = load(path)
    r.ls.build_up(objective_only=True)
    r.ls.build_up(objective_only=True)
    w = np_array(r.ls.weights)
    fo = np_array(r.fo_sq.data())
    data = metadata(r)
    data["rss_setup_gib"] = rss()
    (n, b, k), data["generation_and_multiply_s"] = timed(
        lambda: normal_sums(direct_blocks(r, block), fo, w))
    # A single buffer for the weighted design is included in normal_sums.
    data.update(block=block, normal_shape=list(n.shape), scale=k, rss_peak_gib=rss())
    return data


def main():
    args = parse_args()
    configure(args.threads)
    output = args.output or Path("out/blas3") / (args.cif.stem + "-t%d.json" % args.threads)
    output.parent.mkdir(parents=True, exist_ok=True)
    if args.mode == "metadata":
        print(json.dumps(metadata(load(args.cif)), indent=2))
        return
    info = dict(cif=str(args.cif), threads=args.threads, cpu_count=os.cpu_count(),
                python=sys.version, started=time.strftime("%Y-%m-%dT%H:%M:%S%z"),
                processes=(subprocess.check_output(["ps", "-Ao", "pid,pcpu,comm"], text=True)
                           if shutil.which("ps") else None),
                runs=[])
    for index in range(args.repeat):
        blocks = [int(x) for x in args.blocks.split(",")]
        data = (streaming_memory(args.cif, args.threads, blocks[0])
                if args.mode == "memory" else measure(args.cif, args.threads, blocks))
        info["runs"].append(data)
        output.write_text(json.dumps(info, indent=2) + "\n")
        print(json.dumps(dict(run=index + 1, **data)), flush=True)


if __name__ == "__main__":
    main()
