"""Diagnosis of the two inputs where only takanawa does not converge (step 29: COD 2020017, 2237875).

Nothing here changes the product (src/).  Three tools, all reading stored shelxl output (no shelxl run):

  cycles A.lst B.lst
      the largest shift/su of every cycle of two listings side by side (shelxl's A, takanawa's B;
      `compare` writes WORKDIR/cycles.txt in the same form for the run it makes)

  compare DIR NAME WORKDIR MODE [CYCLES]
      refine DIR/NAME.ins (+ .hkl) with takanawa and compare it with the shelxl run stored in DIR
      (NAME.res, NAME.lst) by takanawa.dev.compare, spec section 2.  MODE is
        none  the product (the shifts as the solver gives them),
        late  the prototype: shelxl's damping of oscillating shifts from the second cycle on,
        full  the prototype with shelxl's first-cycle factor 0.75 as well (I-28).
      The prototype multiplies the shift d_n of each independent parameter (after the limse
      scaling) by a factor that keeps the applied shift between 0.5 d_n and d_n:
          applied = clip(0.75 d_n + 0.25 d_(n-1), [min(.5 d_n, d_n), max(.5 d_n, d_n)])
      (docs/findings/shift-rule.md; the public manual says only that the factors go "to a value
      between 0.5 and 1 for parameters that tend to oscillate").

  curvature DIR NAME CYCLES WORKDIR
      after CYCLES cycles: the analytic d(Fc^2)/d(tors) against finite differences, and the true
      second difference of the objective along each tors against the Gauss-Newton curvature.
"""
import re
import shutil
import sys
from pathlib import Path

import numpy as np
from cctbx.array_family import flex
from scitbx.lstbx import normal_eqns_solving

import takanawa.refine as refine
from takanawa import job
from takanawa.dev import compare, shelxl
from takanawa.shelx import insfile


# ------------------------------------------------------------------ cycles

def cycles(path):
    out, cur = [], {}
    for line in open(path, encoding="latin-1"):
        m = re.match(r"\s*Least-squares cycle\s+(\d+)", line)
        if m:
            cur = {"cycle": int(m.group(1))}
            out.append(cur)
            continue
        m = re.match(r"\s*wR2 =\s*([\d.]+) before cycle", line)
        if m and cur:
            cur["wR2"] = float(m.group(1))
        m = re.match(r"\s*Mean shift/esd =\s*([\d.]+)\s+Maximum =\s*(-?[\d.]+) for\s+(.*?)\s*$", line)
        if m and cur:
            cur["max"], cur["par"] = float(m.group(2)), m.group(3).split(" at ")[0].strip()
        m = re.match(r"\s*Max. shift =\s*([\d.]+) A for (\S+)", line)
        if m and cur:
            cur["maxA"], cur["at"] = float(m.group(1)), m.group(2)
    return out


def show_cycles(a_path, b_path):
    a, b = cycles(a_path), cycles(b_path)
    print("%3s | %-42s | %-42s" % ("cyc", "A: max shift/su, parameter, max A", "B"))
    for i in range(max(len(a), len(b))):
        def cell(rows):
            if i >= len(rows) or "max" not in rows[i]:
                return ""
            c = rows[i]
            return "%7.3f %-12s %.3f %-6s" % (c["max"], c["par"], c.get("maxA", 0), c.get("at", ""))
        print("%3d | %-42s | %-42s" % (i + 1, cell(a), cell(b)))


# ------------------------------------------------------------------ the prototype

def install_damping(mode):
    """Replace the solver of Refinement.cycle by one that damps oscillating shifts."""
    history = {"previous": None}
    base = normal_eqns_solving.naive_iterations_with_damping_and_shift_limit

    class Damped(base):
        def do(self):
            self.n_iterations = 0
            while self.n_iterations < self.n_max_iterations:
                self.non_linear_ls.build_up()
                self.do_damping(self.damping_value)
                self.non_linear_ls.solve()
                self.do_scale_shifts(self.max_shift_over_esd)          # limse
                step = self.non_linear_ls.step()
                d = np.array(step.as_numpy_array())
                before = history["previous"]
                if before is None:
                    applied = 0.75 * d if mode == "full" else d
                else:
                    applied = np.clip(0.75 * d + 0.25 * before, np.minimum(0.5 * d, d),
                                      np.maximum(0.5 * d, d))
                history["previous"] = d.copy()
                nonzero = d != 0
                step *= flex.double(np.where(nonzero, applied / np.where(nonzero, d, 1.0), 1.0))
                self.non_linear_ls.step_forward()
                self.n_iterations += 1

    refine.normal_eqns_solving.naive_iterations_with_damping_and_shift_limit = Damped


def compare_stored(directory, name, workdir, mode, ls_cycles=None):
    directory, workdir = Path(directory), Path(workdir)
    if mode != "none":
        install_damping(mode)
    work = workdir / "takanawa"
    work.mkdir(parents=True, exist_ok=True)
    for suffix in (".res", ".lst", ".fcf", ".cif"):
        (work / (name + suffix)).unlink(missing_ok=True)
    ins = (directory / (name + ".ins")).read_text(encoding="latin-1")
    if ls_cycles is not None:
        ins = shelxl.edited(ins, ls_cycles=ls_cycles)
    (work / (name + ".ins")).write_text(ins, encoding="latin-1")
    shutil.copy(directory / (name + ".hkl"), work / (name + ".hkl"))
    lst = shelxl.read_listing((directory / (name + ".lst")).read_text(encoding="latin-1"))
    res_shelxl = (directory / (name + ".res")).read_text(encoding="latin-1")
    result = job.refine_files(work / (name + ".ins"), strict=False)
    res_takanawa = (work / (name + ".res")).read_text(encoding="latin-1")
    comparison = compare.Comparison(name)
    compare._statistics(comparison, lst, result)
    compare._parameters(comparison, lst, insfile.read(res_shelxl, apply_shared=False),
                        insfile.read(res_takanawa, apply_shared=False), result)
    text = compare.format_comparison(comparison)
    (workdir / "comparison.md").write_text(text)
    # the cycle lines of the run, in the form `cycles` reads
    (workdir / "cycles.txt").write_text("".join(
        " Least-squares cycle %3d\n Mean shift/esd = %7.3f  Maximum = %9.3f for %s\n"
        " Max. shift = %.3f A for %s\n" % (c.number, c.mean_shift_over_su or 0, c.max_shift_signed or 0,
                                           " ".join(c.max_shift_parameter), c.max_displacement or 0,
                                           c.max_displacement_atom) for c in result.cycles))
    last = result.cycles[-1]
    print("%s %s: %s; last cycle max shift/su %.3g for %s"
          % (name, mode, [l for l in text.splitlines() if "compared" in l][0],
             last.max_shift_signed, " ".join(last.max_shift_parameter)))
    return comparison


# ------------------------------------------------------------------ curvature of the tors

def curvature(directory, name, n_cycles, workdir):
    directory, workdir = Path(directory), Path(workdir)
    workdir.mkdir(parents=True, exist_ok=True)
    for suffix in (".ins", ".hkl"):
        shutil.copy(directory / (name + suffix), workdir / (name + suffix))
    result = job.refine_files(workdir / (name + ".ins"), n_cycles=n_cycles, strict=False)
    r = result.refinement
    r._setup()
    r._set_weighting()
    r.ls.build_up()
    names = r._parameter_names()
    tors = [k for k, n in enumerate(names) if n[0] == "tors"]
    ls = r.ls
    repar = ls.reparametrisation
    jac = repar.jacobian_transpose_matching_grad_fc()
    indices = ls.observations.fo_sq.indices()
    linearisation = ls.one_h_linearisation
    components = ls.observations.merohedral_components
    analytic = {}
    for k in tors:
        column = np.empty(len(indices))
        for i in range(len(indices)):
            h = indices[i]
            linearisation.linearise(h)
            g = (jac * linearisation.grad_observable)[k]
            if len(components):
                g *= 1 - sum(c.value for c in components)
                for c in components:
                    law = c.twin_law.num()
                    t = tuple(sum(int(h[a]) * law[3 * a + b] for a in range(3)) for b in range(3))
                    linearisation.linearise(t)
                    g += c.value * (jac * linearisation.grad_observable)[k]
            column[i] = g
        analytic[k] = column

    def fc2():
        ls.build_up(objective_only=True)
        return ls.fc_sq.data().as_numpy_array().copy()

    def move(k, amount):
        shift = flex.double(repar.n_independents, 0)
        shift[k] = amount
        repar.apply_shifts(shift)
        repar.linearise()
        repar.store()

    fo = ls.observations.fo_sq.data().as_numpy_array()
    w = ls.weights.as_numpy_array()
    scale = ls.scale_factor()
    base = fc2()
    q0 = np.sum(w * (fo - scale * base) ** 2)
    for k in tors:
        an = analytic[k]
        h = 1e-4
        move(k, h)
        plus = fc2()
        move(k, -2 * h)
        minus = fc2()
        move(k, h)
        fd = (plus - minus) / (2 * h)
        big = np.abs(an) > 1e-6 * np.abs(an).max()
        slope = fd[big] @ an[big] / (an[big] @ an[big])
        a_gn = np.sum(w * (scale * an) ** 2)
        g_gn = np.sum(w * (fo - scale * base) * scale * an)
        h = 1e-2
        q = []
        for sign in (1, -1):
            move(k, sign * h)
            q.append(np.sum(w * (fo - scale * fc2()) ** 2))
            move(k, -sign * h)
        a_true = (q[0] + q[1] - 2 * q0) / (2 * h * h)
        print("%-10s derivative fd/analytic %.6f; curvature true/Gauss-Newton %.3f; "
              "Gauss-Newton step %.4f deg" % (" ".join(names[k]), slope, a_true / a_gn,
                                              np.degrees(g_gn / a_gn)))


def main(argv):
    if len(argv) >= 3 and argv[0] == "cycles":
        show_cycles(argv[1], argv[2])
    elif len(argv) >= 5 and argv[0] == "compare":
        compare_stored(argv[1], argv[2], argv[3], argv[4], int(argv[5]) if len(argv) > 5 else None)
    elif len(argv) == 5 and argv[0] == "curvature":
        curvature(argv[1], argv[2], int(argv[3]), argv[4])
    else:
        print(__doc__)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
