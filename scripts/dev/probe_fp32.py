"""The single-precision study (issue #7, docs/findings/fp32.md): run takanawa with parts of the least squares in single
precision (TAKANAWA_FP32, src/takanawa/fp32.py) and compare with takanawa in double and with shelxl.

    PYTHONPATH=src env/bin/python scripts/dev/probe_fp32.py prepare CASE [--ls 0 1 10]    # inputs, DISP, shelxl runs
    PYTHONPATH=src env/bin/python scripts/dev/probe_fp32.py run CASE VARIANT [--ls 1]      # one takanawa run + JSON
    PYTHONPATH=src env/bin/python scripts/dev/probe_fp32.py table CASE [--ls 1]            # the comparison of the variants
    PYTHONPATH=src env/bin/python scripts/dev/probe_fp32.py time CASE VARIANT [--ls 10]    # wall time and memory

CASE is a name of `cases()` (a deposited structure, or a structure made from one by the changes in `build_case`).
VARIANT is a TAKANAWA_FP32 value ("" for double).  Everything goes to out/fp32/<case>/ (not in git: it holds inputs of
the CCDC structures).  shelxl runs once per case and number of cycles and is kept (out/fp32/<case>/ls<n>/shelxl).

The worker (`run`) refines in one process with the variant's environment and writes result.json: every parameter and su
in full precision, the shifts of every cycle, the statistics, the largest correlations, the rows of spec §2's comparison
with the cached shelxl run, and the condition number of the final normal matrix (scaled to a unit diagonal).
"""

from __future__ import annotations

import argparse
import json
import math
import os
import shutil
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "out" / "fp32"
DATA = ROOT / "tests" / "data"
sys.path.insert(0, str(ROOT / "tests" / "shelxl"))
sys.path.insert(0, str(ROOT / "scripts" / "dev"))

# ---------------------------------------------------------------------------------------------------------- the cases


def _deposit(path):
    from takanawa.dev import cifref
    d = cifref.read_deposit(Path(path))
    return d.res_text, d.hkl_text


def _cod(cod):
    for path in (DATA / "cod" / (cod + ".cif"), *sorted((DATA / "cod").glob("*/" + cod + ".cif"))):
        if path.exists():
            return _deposit(path)
    raise FileNotFoundError(cod)


# the deposited structures: name -> function giving (.res text, .hkl text)
BASES = {"ccdc2333601": lambda: _deposit(DATA / "2333601.cif"), "ccdc2506278": lambda: _deposit(DATA / "2506278.cif")}


def base(name):
    if name in BASES:
        return BASES[name]()
    return _cod(name.replace("cod", ""))


def build_case(case):
    """(.ins text, .hkl text) of a case: `<base>` or `<base>+<change>+<change>...`.  A change is one of
    dfix, restr (strong restraints), exti, swat, twin (inversion twin: data made from the model), cgls, strong
    (the strongest reflections multiplied), free (free occupancies of a few atoms), trunc<d> (data up to d Angstrom)."""
    from takanawa.dev import shelxl
    import sponge_inputs
    parts = case.split("+")
    ins, hkl = base(parts[0])
    add, drop = [], {"ACTA"}
    cgls = False
    for change in parts[1:]:
        if change == "restr":
            add += sponge_inputs.restraint_lines(ins, ["DFIX"], count=40)
            add += [line.replace("0.02 ", "0.001 ", 1) for line in sponge_inputs.restraint_lines(ins, ["DFIX"], count=0)]
            frame_lines = sponge_inputs.restraint_lines(ins, ["DELU", "RIGU", "SIMU"])
            add += [l.replace(" 0.01 ", " 0.001 ").replace(" 0.002 ", " 0.001 ").replace(" 0.04 ", " 0.001 ") for l in frame_lines]
            add = [l.replace(" 0.02 ", " 0.001 ", 1) if l.startswith("DFIX") else l for l in add]
        elif change == "exti":
            add.append("EXTI 0.002")
        elif change == "swat":
            add.append("SWAT")
        elif change == "cgls":
            cgls = True
        elif change == "twin":
            ins = shelxl.edited(ins, drop=drop | {"HKLF"})
            hkl = sponge_inputs.twinned_hkl(ins, 0.35, d_min=0.9)
            add += ["TWIN -1 0 0 0 -1 0 0 0 -1 2", "BASF 0.3"]
        elif change == "strong":
            hkl = strong_reflections(hkl)
        elif change == "free":
            ins, extra = free_occupancies(ins)
            add += extra
        elif change.startswith("trunc"):
            hkl = truncated(ins, hkl, float(change[5:]))
        else:
            raise ValueError(change)
    ins = shelxl.edited(ins, drop=drop, add=add)
    if cgls:
        ins = "\n".join("CGLS 10" if l.startswith("L.S.") else l for l in ins.split("\n"))
    return ins, hkl


def strong_reflections(hkl_text, count=6, factor=40.0):
    """The data with the `count` strongest measurements multiplied by `factor` (intensity and sigma)."""
    lines = hkl_text.splitlines()
    rows = []
    for k, line in enumerate(lines):
        if len(line) >= 28 and line[:12].split() and (line[0:4].strip() or True):
            try:
                rows.append((float(line[12:20]), k))
            except ValueError:
                pass
    for _, k in sorted(rows, reverse=True)[:count]:
        line = lines[k]
        i, s = float(line[12:20]) * factor, float(line[20:28]) * factor
        lines[k] = line[:12] + "%8.2f%8.2f" % (i, s) + line[28:]
    return "\n".join(lines) + "\n"


def truncated(ins_text, hkl_text, d_min):
    """The data with the reflections of d below d_min left out."""
    from takanawa.shelx import build
    cell = build.build(ins_text).xray_structure.unit_cell()
    out = []
    for line in hkl_text.splitlines():
        if len(line) >= 12:
            h = (int(line[0:4]), int(line[4:8]), int(line[8:12]))
            if h != (0, 0, 0) and cell.d(h) < d_min:
                continue
        out.append(line)
    return "\n".join(out) + "\n"


def free_occupancies(ins_text, count=6):
    """The .ins with the occupancy of the `count` heaviest atoms set to a free variable each (FVAR 2, 3, ...), and the
    lines to add (none: FVAR is written in the .ins, so the text is changed here, and the values are put by the caller)."""
    from takanawa.shelx import insfile
    ins = insfile.read(ins_text)
    atoms = [a for a in ins.atoms if not insfile._is_hydrogen(a) and a.part == 0]
    heavy = sorted(atoms, key=lambda a: -sum(1 for _ in a.label))[:0]   # (names only: the order of the file is kept)
    chosen = atoms[:count]
    lines = ins_text.split("\n")
    names = {a.label for a in chosen}
    out, k = [], 0
    fvar_added = False
    for line in lines:
        head = line.split()[:1]
        if head and head[0] in names and len(line.split()) >= 6 and not line.startswith(" "):
            f = line.split()
            number = 2 + sorted(names).index(head[0])
            f[5] = "%d1.00000" % (number)
            line = " ".join(f)
        out.append(line)
    text = "\n".join(out)
    values = " ".join("0.9" for _ in names)
    text = "\n".join(("FVAR " + (l.split(None, 1)[1].split()[0] + " " + values)) if l.startswith("FVAR") else l
                     for l in text.split("\n"))
    return text, []


# --------------------------------------------------------------------------------------------------- preparing inputs

SHELXL_MEM = "2g"


def case_dir(case):
    return OUT / case.replace("+", "_")


def prepare(case, ls_list):
    from takanawa.dev import compare, shelxl
    from takanawa.shelx import insfile
    d = case_dir(case)
    d.mkdir(parents=True, exist_ok=True)
    name = "m"
    if not (d / "input.ins").exists():
        ins, hkl = build_case(case)
        parsed = insfile.read(ins)
        if any(el.upper() not in {k.upper() for k in parsed.disp} for el in parsed.sfac):
            disp = compare.learn_disp(ins, hkl, d / "disp", name, mem=SHELXL_MEM)
            ins = shelxl.with_disp(ins, disp)
        (d / "input.ins").write_text(ins, encoding="latin-1")
        (d / "input.hkl").write_text(hkl, encoding="latin-1")
    ins = (d / "input.ins").read_text(encoding="latin-1")
    hkl = (d / "input.hkl").read_text(encoding="latin-1")
    for n in ls_list:
        s = d / ("ls%d" % n) / "shelxl"
        if (s / (name + ".lst")).exists() and (s / (name + ".res")).stat().st_size:
            continue
        s.mkdir(parents=True, exist_ok=True)
        text = shelxl.edited(ins, drop={"ACTA"}, ls_cycles=n)
        for suffix in (".res", ".lst", ".fcf", ".cif"):
            (s / (name + suffix)).unlink(missing_ok=True)
        (s / (name + ".ins")).write_text(text, encoding="latin-1")
        (s / (name + ".hkl")).write_text(hkl, encoding="latin-1")
        started = time.time()
        shelxl.run(s, name, flags=("-t1",), mem=SHELXL_MEM)
        print("shelxl %s L.S. %d: %.1f s" % (case, n, time.time() - started), flush=True)


def variant_dir(case, n, variant):
    return case_dir(case) / ("ls%d" % n) / ("v_" + (variant.replace(",", "-") or "double"))


# ----------------------------------------------------------------------------------------------------------- the worker

def worker(case, n, variant, threads):
    """Refine in this process (the environment has TAKANAWA_FP32) and write result.json."""
    import numpy as np
    from cctbx import adptbx
    from takanawa import fork_blocks, job, refine
    from takanawa.dev import compare, shelxl
    from takanawa.shelx import insfile
    name = "m"
    d = variant_dir(case, n, variant)
    d.mkdir(parents=True, exist_ok=True)
    cd = case_dir(case)
    ins = shelxl.edited((cd / "input.ins").read_text(encoding="latin-1"), drop={"ACTA"}, ls_cycles=n)
    for suffix in (".res", ".lst", ".fcf"):
        (d / (name + suffix)).unlink(missing_ok=True)
    (d / (name + ".ins")).write_text(ins, encoding="latin-1")
    shutil.copy(cd / "input.hkl", d / (name + ".hkl"))
    fork_blocks.configure(threads)
    records = []
    original = refine._OnceInverted.step_forward

    def step_forward(self):
        step = np.array(self._ls.step().as_numpy_array())
        try:
            su = np.sqrt(np.maximum(np.array(self.covariance_matrix().matrix_packed_u_diagonal()), 0.0))
        except Exception:                                   # noqa: BLE001
            su = np.full(step.shape, np.nan)
        records.append((step, su))
        return original(self)
    refine._OnceInverted.step_forward = step_forward
    started = time.perf_counter()
    tk = job.refine_files(d / (name + ".ins"), strict=True)
    wall = time.perf_counter() - started
    refine._OnceInverted.step_forward = original
    r = tk.refinement
    result = {"case": case, "ls": n, "variant": variant, "wall": wall}
    result["cycles"] = [{"n": c.number, "max_shift_over_su": c.max_shift_over_su, "mean_shift_over_su": c.mean_shift_over_su,
                         "step": records[k][0].tolist() if k < len(records) else None,
                         "su": records[k][1].tolist() if k < len(records) else None}
                        for k, c in enumerate(tk.cycles)]
    s = tk.final
    result["stats"] = {key: getattr(s, key, None) for key in ("r1_gt", "r1_all", "wr2", "goof", "n_all", "n_gt", "n_parameters")}
    result["stats"]["restrained_goof"] = r.restrained_goof(s)
    result["fvar"] = list(tk.fvar)
    res_t = (d / (name + ".res")).read_text(encoding="latin-1")
    # spec §2's statistics rows first, as compare.compare does them (takanawa_su builds the matrix again, and with it
    # the Fc^2 of the least-squares object that the R1 rows are made from)
    shelxl_dir = cd / ("ls%d" % n) / "shelxl"
    comparison = lst = res_s = None
    if (shelxl_dir / (name + ".lst")).exists() and (shelxl_dir / (name + ".res")).stat().st_size:
        lst = shelxl.read_listing((shelxl_dir / (name + ".lst")).read_text(encoding="latin-1"))
        res_s = (shelxl_dir / (name + ".res")).read_text(encoding="latin-1")
        comparison = compare.Comparison(case)
        compare._statistics(comparison, lst, tk)
    # the su of the final structure (one build of the normal matrix, with the settings of this variant)
    su = compare.takanawa_su(r)
    structure = r.stored_structure()
    cell = structure.unit_cell()
    values, sus = {}, {}
    for i, sc in enumerate(structure.scatterers()):
        entries = {"x": sc.site[0], "y": sc.site[1], "z": sc.site[2], "occ": sc.occupancy}
        if sc.flags.use_u_iso():
            entries["U"] = sc.u_iso
        if sc.flags.use_u_aniso():
            for key, v in zip(("U11", "U22", "U33", "U23", "U13", "U12"),
                              (lambda t: (t[0], t[1], t[2], t[5], t[4], t[3]))(adptbx.u_star_as_u_cif(cell, sc.u_star))):
                entries[key] = v
        for key, v in entries.items():
            values["%d %s %s" % (i, sc.label, key)] = v
            if key in su.get(i, {}):
                sus["%d %s %s" % (i, sc.label, key)] = su[i][key]
    result["values"], result["su"] = values, sus
    fv_su = r.free_variable_su()
    result["fvar_su"] = {str(k): v for k, v in fv_su.items()}
    last = tk.cycles[-1] if tk.cycles else None
    if last is not None and last.correlation is not None:
        result["correlation"] = [list(e) for e in last.correlation.elements]
    try:
        cov = r.covariance_ls().covariance_matrix().matrix_packed_u_as_symmetric().as_numpy_array()
        diag = np.sqrt(np.maximum(np.diag(cov), 1e-300))
        corr = cov / diag[:, None] / diag[None, :]
        np.fill_diagonal(corr, 0.0)
        result["max_correlation"] = float(np.max(np.abs(corr)))
        result["n_independent"] = int(len(diag))
        if len(diag) <= 2600:
            a = r.covariance_ls().normal_matrix_packed_u().matrix_packed_u_as_symmetric().as_numpy_array()
            dd = np.sqrt(np.maximum(np.diag(a), 1e-300))
            w = np.linalg.eigvalsh(a / dd[:, None] / dd[None, :])
            result["condition"] = float(w[-1] / max(w[0], 1e-300))
            result["lowest_eigenvalue"] = float(w[0])
    except Exception as error:                              # noqa: BLE001
        result["covariance_error"] = repr(error)
    if comparison is not None:
        original_su = compare.takanawa_su
        compare.takanawa_su = lambda refinement: su
        try:
            compare._parameters(comparison, lst, insfile.read(res_s, apply_shared=False),
                                insfile.read(res_t, apply_shared=False), tk)
        finally:
            compare.takanawa_su = original_su
        result["rows"] = [[row.item, _plain(row.shelxl), _plain(row.takanawa), row.tolerance, row.ok] for row in comparison.rows]
    from takanawa import fp32
    fp32.report()
    (d / "result.json").write_text(json.dumps(result))
    return result


def _plain(value):
    if isinstance(value, (list, tuple)):
        return [_plain(v) for v in value]
    if isinstance(value, (int, float, str)) or value is None:
        return value
    return str(value)


def run(case, n, variant, threads=8):
    """The worker in a process of its own."""
    d = variant_dir(case, n, variant)
    d.mkdir(parents=True, exist_ok=True)
    env = dict(os.environ, PYTHONPATH=str(ROOT / "src"), TAKANAWA_FP32=(variant + ",log=" + str(d / "log.jsonl")).lstrip(","),
               OMP_NUM_THREADS=str(threads), OPENBLAS_NUM_THREADS=str(threads))
    (d / "log.jsonl").unlink(missing_ok=True)
    started = time.time()
    out = subprocess.run([sys.executable, __file__, "worker", case, "--ls", str(n), "--variant", variant,
                          "--threads", str(threads)], env=env, capture_output=True, text=True)
    if out.returncode:
        print(out.stdout[-2000:], out.stderr[-3000:])
        raise SystemExit("worker failed: %s %s %s" % (case, n, variant))
    return json.loads((d / "result.json").read_text()), time.time() - started


# ------------------------------------------------------------------------------------------------------------ comparing

def ratio(row):
    """|shelxl - takanawa| / tolerance of a row of the comparison, None where it is not a number comparison."""
    item, s, t, tol, ok = row
    try:
        return abs(float(s) - float(t)) / float(str(tol).split()[0])
    except (TypeError, ValueError, ZeroDivisionError):
        return None


def versus_double(a, b):
    """The differences of the result `b` from the result `a` (the double run): the values in su, the su in relative,
    the statistics, the first cycle's shift, the number of cycles to a shift of 1e-3 su."""
    import numpy as np
    out = {}
    worst = (0.0, "")
    for key, v in a["values"].items():
        su = a["su"].get(key)
        if su and key in b["values"]:
            dv = abs(v - b["values"][key]) / su
            if dv > worst[0]:
                worst = (dv, key)
    out["value_su"] = worst
    worst = (0.0, "")
    for key, v in a["su"].items():
        if v and key in b["su"]:
            dv = abs(v - b["su"][key]) / v
            if dv > worst[0]:
                worst = (dv, key)
    out["su_rel"] = worst
    out["stats"] = {k: (None if a["stats"][k] is None or b["stats"][k] is None else b["stats"][k] - a["stats"][k])
                    for k in ("r1_gt", "r1_all", "wr2", "goof", "restrained_goof")}
    if a["cycles"] and b["cycles"] and a["cycles"][0]["step"] and b["cycles"][0]["step"]:
        sa, sb = np.array(a["cycles"][0]["step"]), np.array(b["cycles"][0]["step"])
        su = np.array(a["cycles"][0]["su"])
        out["first_shift_su"] = float(np.max(np.abs(sa - sb) / np.maximum(su, 1e-300)))
    out["cycles"] = [cycles_to(a), cycles_to(b)]
    ca, cb = {tuple(e[1:]): e[0] for e in a.get("correlation", [])}, {tuple(e[1:]): e[0] for e in b.get("correlation", [])}
    both = [abs(ca[k] - cb[k]) for k in ca if k in cb]
    out["correlation"] = max(both) if both else None
    out["fvar"] = max((abs(x - y) for x, y in zip(a["fvar"], b["fvar"])), default=None)
    return out


def cycles_to(result, limit=1e-3):
    for c in result["cycles"]:
        if c["max_shift_over_su"] is not None and c["max_shift_over_su"] < limit:
            return c["n"]
    return None


def shelxl_summary(result):
    """(rows outside the criteria, the largest ratio of a value row, of a su row, number of rows compared)."""
    rows = result.get("rows")
    if rows is None:
        return None
    fails = [r[0] for r in rows if r[4] is False]
    v = max((x for r in rows if not r[0].endswith(" su") and (x := ratio(r)) is not None), default=0.0)
    s = max((x for r in rows if r[0].endswith(" su") and (x := ratio(r)) is not None), default=0.0)
    return fails, v, s, len(rows)


def table(case, ls_list, variants):
    for n in ls_list:
        double = None
        print("\n### %s L.S. %d" % (case, n))
        print("| variant | cond | cycles | dvalue/su | dsu rel | dR1 | dwR2 | dGooF | shift1/su | corr | fails(shelxl) | value ratio | su ratio |")
        print("|---|---:|---|---:|---:|---:|---:|---:|---:|---:|---|---:|---:|")
        for v in variants:
            f = variant_dir(case, n, v) / "result.json"
            if not f.exists():
                continue
            res = json.loads(f.read_text())
            if v == "":
                double = res
            sm = shelxl_summary(res)
            cmp_ = versus_double(double, res) if double is not None else None
            print("| %s | %s | %s | %s | %s | %s | %s | %s | %s | %s | %s | %s | %s |" % (
                v or "double",
                "%.3g" % res["condition"] if res.get("condition") else "-",
                "/".join(str(c) for c in cmp_["cycles"]) if cmp_ else str(cycles_to(res)),
                "%.3g" % cmp_["value_su"][0] if cmp_ else "-", "%.3g" % cmp_["su_rel"][0] if cmp_ else "-",
                "%.1e" % cmp_["stats"]["r1_gt"] if cmp_ and cmp_["stats"]["r1_gt"] is not None else "-",
                "%.1e" % cmp_["stats"]["wr2"] if cmp_ and cmp_["stats"]["wr2"] is not None else "-",
                "%.1e" % cmp_["stats"]["goof"] if cmp_ and cmp_["stats"]["goof"] is not None else "-",
                "%.2g" % cmp_["first_shift_su"] if cmp_ and "first_shift_su" in cmp_ else "-",
                "%.1e" % cmp_["correlation"] if cmp_ and cmp_["correlation"] is not None else "-",
                ("%d: %s" % (len(sm[0]), ", ".join(sm[0][:3])) if sm[0] else "0") if sm else "-",
                "%.2f" % sm[1] if sm else "-", "%.2f" % sm[2] if sm else "-"))


# ------------------------------------------------------------------------------------------------------------- timing

def timed_run(case, n, variant, threads=8, repeat=1):
    """Wall time and peak memory of `python -m takanawa` with the variant, `repeat` times (the median is printed)."""
    d = variant_dir(case, n, variant)
    d.mkdir(parents=True, exist_ok=True)
    name = "m"
    from takanawa.dev import shelxl
    (d / (name + ".ins")).write_text(shelxl.edited((case_dir(case) / "input.ins").read_text(encoding="latin-1"),
                                                   drop={"ACTA"}, ls_cycles=n), encoding="latin-1")
    shutil.copy(case_dir(case) / "input.hkl", d / (name + ".hkl"))
    env = dict(os.environ, PYTHONPATH=str(ROOT / "src"), TAKANAWA_FP32=variant)
    walls, memory = [], []
    for _ in range(repeat):
        started = time.time()
        out = subprocess.run(["/usr/bin/time", "-l", sys.executable, "-m", "takanawa", name, "-t%d" % threads],
                             cwd=d, env=env, capture_output=True, text=True)
        walls.append(time.time() - started)
        for line in out.stderr.splitlines():
            if "maximum resident set size" in line:
                memory.append(int(line.split()[0]) / 2 ** 30)
    walls.sort()
    return {"case": case, "ls": n, "variant": variant, "threads": threads, "walls": walls, "median": walls[len(walls) // 2],
            "peak_gib": max(memory) if memory else None}


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("command", choices=("prepare", "run", "worker", "table", "time"))
    parser.add_argument("case")
    parser.add_argument("variants", nargs="*")
    parser.add_argument("--ls", type=int, nargs="+", default=[1])
    parser.add_argument("--variant", default="")
    parser.add_argument("--threads", type=int, default=8)
    parser.add_argument("--repeat", type=int, default=1)
    args = parser.parse_args(argv)
    if args.command == "prepare":
        prepare(args.case, args.ls)
    elif args.command == "worker":
        worker(args.case, args.ls[0], args.variant, args.threads)
    elif args.command == "run":
        for n in args.ls:
            for v in args.variants or [""]:
                result, seconds = run(args.case, n, v, args.threads)
                print("%s L.S. %d %-12s %.1f s (in %s)" % (args.case, n, v or "double", result["wall"], "%.1f" % seconds), flush=True)
    elif args.command == "table":
        table(args.case, args.ls, args.variants or [""])
    elif args.command == "time":
        for n in args.ls:
            for v in args.variants or [""]:
                print(json.dumps(timed_run(args.case, n, v, args.threads, args.repeat)), flush=True)


if __name__ == "__main__":
    main()
