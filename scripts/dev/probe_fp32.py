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
    if name.startswith("swat-"):                # the micro models of scripts/dev/probe_swat.py, whose data carry a SWAT multiplier
        import probe_swat
        ins, hkl, _ = probe_swat.case(name[5:])
        return ins, hkl
    if name.startswith("synth-"):
        import fp32_synth
        ins, hkl = fp32_synth.build(name[6:])
        return ins, hkl
    if name in BASES:
        return BASES[name]()
    return _cod(name.replace("cod", ""))


def build_case(case):
    """(.ins text, .hkl text) of a case: `<base>` or `<base>+<change>+<change>...`.  A change is one of
    dfix, restr (strong restraints), damp0 (no damping), exti, swat, twin (inversion twin: data made from the model), cgls, strong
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
        elif change == "conv":
            pass                                # only a name: a case that starts from shelxl's minimum (prepare --converge)
        elif change == "damp0":
            add.append("DAMP 0 15")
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
        elif change == "perturb":
            ins = perturbed(ins)
        elif change.startswith("trunc"):
            hkl = truncated(ins, hkl, float(change[5:]))
        else:
            raise ValueError(change)
    return shelxl.edited(ins, drop=drop, add=add), hkl


def perturbed(ins_text, seed=3, site=0.0012, u_factor=0.2):
    """The .ins with the sites of the atoms that are not hydrogen atoms moved by about `site` (fractional) and their U
    scaled by 1 +- u_factor, as a start that is not at the minimum (the number of cycles to converge)."""
    import random
    rng = random.Random(seed)
    out, factor = [], None
    for line in ins_text.split("\n"):
        words = line.split()
        if factor is not None:                     # the continuation line of an atom: more U
            new = [("%.5f" % (float(w) * factor)) if _is_number(w) else w for w in words]
            out.append("      " + " ".join(new))
            factor = factor if words and words[-1] == "=" else None
            continue
        is_atom = (len(words) >= 7 and words[1].isdigit() and all(_is_number(w) for w in words[2:7])
                   and not line.startswith((" ", "AFIX", "PART", "RESI", "EQIV", "CELL", "SFAC", "UNIT", "ZERR")))
        if is_atom and not words[0].upper().startswith(("H", "Q")) and float(words[5]) > 5:
            factor = 1 + rng.uniform(-u_factor, u_factor)
            x = [float(w) + rng.gauss(0, site) for w in words[2:5]]
            rest = [("%.5f" % (float(w) * factor)) if _is_number(w) else w for w in words[6:]]
            out.append("%s %s %.6f %.6f %.6f %s %s" % (words[0], words[1], *x, words[5], " ".join(rest)))
            if not (rest and rest[-1] == "="):
                factor = None
            continue
        out.append(line)
    return "\n".join(out)


def _is_number(word):
    try:
        float(word)
        return True
    except ValueError:
        return False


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

SHELXL_MEM = os.environ.get("FP32_SHELXL_MEM", "2g")
SHELXL_FLAGS = tuple(os.environ.get("FP32_SHELXL_FLAGS", "").split())      # e.g. -b2 for 5000 parameters


def case_dir(case):
    return OUT / case.replace("+", "_").replace("/", "_")


def prepare(case, ls_list, converge=0):
    """The inputs of a case and shelxl's runs.  `converge` n: the input is shelxl's own structure after n cycles from the
    one built (both programs then start from the minimum, where the comparison is of the minimum and not of the way to it);
    a case named `.../raw` keeps the start as built (for the number of cycles to converge)."""
    from takanawa.dev import compare, shelxl
    from takanawa.shelx import insfile
    if SHELXL_FLAGS:
        original = shelxl.run
        shelxl.run = lambda directory, name, flags=(), mem=None, timeout=None: original(
            directory, name, flags=tuple(flags) + SHELXL_FLAGS, mem=mem, timeout=timeout)
    d = case_dir(case)
    d.mkdir(parents=True, exist_ok=True)
    name = "m"
    raw = case.endswith("/raw")
    built = case[:-4] if raw else case
    if not (d / "input.ins").exists():
        ins, hkl = build_case(built)
        parsed = insfile.read(ins)
        if any(el.upper() not in {k.upper() for k in parsed.disp} for el in parsed.sfac):
            try:
                disp = compare.learn_disp(ins, hkl, d / "disp", name, mem=SHELXL_MEM)
            except RuntimeError:
                # shelxl does not finish the run that writes the CIF (a singular matrix): the values of another case with
                # the same elements and wavelength
                disp = None
                for other in sorted(OUT.glob("*/input.ins")):
                    text = other.read_text(encoding="latin-1")
                    known = insfile.read(text)
                    if known.sfac == parsed.sfac and all(el in known.disp for el in parsed.sfac):
                        disp = {el: tuple(known.disp[el][:2]) for el in parsed.sfac}
                        break
                if disp is None:
                    raise
            ins = shelxl.with_disp(ins, disp)
        if converge and not raw:
            pre = d / "pre"
            pre.mkdir(exist_ok=True)
            (pre / (name + ".ins")).write_text(shelxl.edited(ins, drop={"ACTA"}, ls_cycles=converge), encoding="latin-1")
            (pre / (name + ".hkl")).write_text(hkl, encoding="latin-1")
            for suffix in (".res", ".lst"):
                (pre / (name + suffix)).unlink(missing_ok=True)
            shelxl.run(pre, name, flags=("-t1",), mem=SHELXL_MEM)
            res = (pre / (name + ".res")).read_text(encoding="latin-1")
            if not res.strip():
                raise SystemExit("shelxl did not converge a start for " + case)
            ins = shelxl.edited(res, drop={"ACTA"})
        (d / "input.ins").write_text(ins, encoding="latin-1")
        (d / "input.hkl").write_text(hkl, encoding="latin-1")
    ins = (d / "input.ins").read_text(encoding="latin-1")
    hkl = (d / "input.hkl").read_text(encoding="latin-1")
    for n in ls_list:
        s = d / ("ls%d" % n) / "shelxl"
        if (s / (name + ".lst")).exists() and (s / (name + ".res")).stat().st_size:
            continue
        s.mkdir(parents=True, exist_ok=True)
        text = with_cycles(case, ins, n)
        for suffix in (".res", ".lst", ".fcf", ".cif"):
            (s / (name + suffix)).unlink(missing_ok=True)
        (s / (name + ".ins")).write_text(text, encoding="latin-1")
        (s / (name + ".hkl")).write_text(hkl, encoding="latin-1")
        started = time.time()
        shelxl.run(s, name, flags=("-t1",), mem=SHELXL_MEM)
        print("shelxl %s L.S. %d: %.1f s" % (case, n, time.time() - started), flush=True)


def with_cycles(case, ins_text, n):
    """The .ins with `n` cycles: `L.S. n`, or `CGLS n` for a case with the change cgls."""
    from takanawa.dev import shelxl
    text = shelxl.edited(ins_text, drop={"ACTA"}, ls_cycles=n)
    if "+cgls" in case:
        text = "\n".join("CGLS %d" % n if l.startswith("L.S.") else l for l in text.split("\n"))
    return text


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
    ins = with_cycles(case, (cd / "input.ins").read_text(encoding="latin-1"), n)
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
    from takanawa import lapack
    matrices = []
    factorise = lapack.factorise

    def recording_factorise(packed, n, final=False):
        if n <= 2600:
            matrices.append((packed.deep_copy(), n))
        return factorise(packed, n, final)
    lapack.factorise = recording_factorise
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
        if matrices:
            # the matrix the last solution was made of (the final su's), scaled to a unit diagonal
            a = matrices[-1][0].matrix_packed_u_as_symmetric().as_numpy_array()
            dd = np.sqrt(np.maximum(np.diag(a), 1e-300))
            w = np.linalg.eigvalsh(a / dd[:, None] / dd[None, :])
            result["condition"] = float(w[-1] / max(w[0], 1e-300))
            result["lowest_eigenvalue"] = float(w[0])
    except Exception as error:                              # noqa: BLE001
        result["covariance_error"] = repr(error)
    lapack.factorise = factorise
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
    (d / "failed.txt").unlink(missing_ok=True)
    (d / "result.json").unlink(missing_ok=True)
    started = time.time()
    out = subprocess.run([sys.executable, __file__, "worker", case, "--ls", str(n), "--variant", variant,
                          "--threads", str(threads)], env=env, capture_output=True, text=True)
    if out.returncode:
        (d / "failed.txt").write_text(out.stdout[-2000:] + out.stderr[-3000:])      # the reason of a stop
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


def new_failures(double, res):
    """The items that fail against shelxl in `res` and did not in the double run."""
    if double.get("rows") is None or res.get("rows") is None:
        return []
    before = {r[0] for r in double["rows"] if r[4] is False}
    return [r[0] for r in res["rows"] if r[4] is False and r[0] not in before]


def matrix(variants, ls_list, cases=None, what="value"):
    """One line per case: for every variant the largest difference from the double run over the runs found, in su
    (`value`: coordinates, U, occupancies, FVAR; `su`: the su relatively), and `F` for items outside the criteria of §2
    that the double run has inside."""
    names = cases or sorted(p.name for p in OUT.iterdir() if (p / "input.ins").exists())
    print("| case | " + " | ".join(v or "double" for v in variants) + " |")
    print("|---|" + "---:|" * len(variants))
    for name in names:
        cells = []
        for v in variants:
            worst, failed, found = 0.0, [], 0
            for n in ls_list:
                double_file = OUT / name / ("ls%d" % n) / "v_double" / "result.json"
                f = variant_dir_of(name, n, v) / "result.json"
                if not (double_file.exists() and f.exists()):
                    continue
                found += 1
                double, res = json.loads(double_file.read_text()), json.loads(f.read_text())
                c = versus_double(double, res)
                worst = max(worst, c["value_su"][0] if what == "value" else c["su_rel"][0])
                failed += new_failures(double, res)
            cells.append("-" if not found else "%.2g%s" % (worst, " F(%s)" % ",".join(sorted(set(failed))[:2]) if failed else ""))
        print("| %s | %s |" % (name, " | ".join(cells)))


def condition_table(prefixes, variants, ls_list):
    """The cases whose name starts with one of `prefixes`, by the condition number of the final normal matrix (scaled to a
    unit diagonal): the largest max-correlation, and for every variant the su that differs most from the double run
    (relative) and the values (in su), with F where it fails more of spec §2 against shelxl than the double run."""
    rows = []
    for p in sorted(OUT.iterdir()):
        if not (p / "input.ins").exists() or not any(p.name.startswith(x) for x in prefixes):
            continue
        for n in ls_list:
            double_file = variant_dir_of(p.name, n, "") / "result.json"
            if not double_file.exists():
                continue
            double = json.loads(double_file.read_text())
            cells = []
            for v in variants:
                f = variant_dir_of(p.name, n, v) / "result.json"
                if not f.exists():
                    cells.append("STOP" if (variant_dir_of(p.name, n, v) / "log.jsonl").exists() else "-")
                    continue
                res = json.loads(f.read_text())
                c = versus_double(double, res)
                failed = new_failures(double, res)
                cells.append("%.1e / %.1e%s" % (c["su_rel"][0], c["value_su"][0], " F" if failed else ""))
            sm = shelxl_summary(double)
            rows.append((double.get("condition") or 0.0, p.name, n, double.get("max_correlation"),
                         "%d" % len(sm[0]) if sm else "-", cells))
    print("| case | L.S. | cond | max corr | fails of double vs shelxl | " + " | ".join(variants) + " |")
    print("|---|---:|---:|---:|---:|" + "---:|" * len(variants))
    for cond, name, n, corr, fails, cells in sorted(rows):
        print("| %s | %d | %.2g | %s | %s | %s |" % (name, n, cond, "%.6f" % corr if corr else "-", fails, " | ".join(cells)))


GROUPS = [("CCDC の 2 件", r"^ccdc\d+$"), ("COD の deposit", r"^cod\d+$"),
          ("COD に restraint・EXTI・SWAT・強い反射・CGLS・反転双晶・自由占有率を足した入力", r"_(restr|exti|swat|strong|cgls|twin|free)$"),
          ("SWAT の模型", r"^swat-"), ("COD から出発点を動かした入力", r"_perturb$"), ("合成の 5000 パラメータ（shelxl の極小から）", r"^synth-big555_conv$"),
          ("合成の 5000 パラメータ（出発点が極小から遠い）", r"^synth-big555$"),
          ("合成（shelxl の極小から。原子の対、占有率）", r"^synth-(pair|occ|pairocc)[0-9.]+$"),
          ("合成（真の構造から。DAMP は既定）", r"^synth-(?!.*damp0)(?!big).*_raw$"),
          ("合成（真の構造から。DAMP 0、条件数 1e7 まで）", r"damp0_raw$")]


def summary(variants, ls_list):
    """For each group of cases and variant: the largest difference from the double run (values in su, su relative) over
    all runs of the group, the number of cases that fail more of §2 against shelxl than double does, and the stops."""
    import re
    names = sorted(p.name for p in OUT.iterdir() if (p / "input.ins").exists())
    print("| group (cases, runs) | " + " | ".join(v or "double" for v in variants) + " |")
    print("|---|" + "---:|" * len(variants))
    for label, pattern in GROUPS:
        members = [n for n in names if re.search(pattern, n)]
        cells, cases_found, runs = [], set(), 0
        for v in variants:
            worst_v, worst_s, new, stops, found = (0.0, ""), (0.0, ""), [], 0, 0
            for name in members:
                for n in ls_list:
                    double_file = variant_dir_of(name, n, "") / "result.json"
                    f = variant_dir_of(name, n, v) / "result.json"
                    if not double_file.exists():
                        continue
                    if not f.exists():
                        if variant_dir_of(name, n, v).exists() and (variant_dir_of(name, n, v) / "log.jsonl").exists():
                            stops += 1      # a run that double does and this variant did not finish (or is still going)
                        continue
                    found += 1
                    cases_found.add(name)
                    double, res = json.loads(double_file.read_text()), json.loads(f.read_text())
                    c = versus_double(double, res)
                    worst_v = max(worst_v, (c["value_su"][0], name + " L.S. %d " % n + c["value_su"][1]))
                    worst_s = max(worst_s, (c["su_rel"][0], name + " L.S. %d " % n + c["su_rel"][1]))
                    if new_failures(double, res):
                        new.append("%s L.S. %d" % (name, n))
            runs = max(runs, found)
            cells.append("%.1e / %.1e%s%s" % (worst_v[0], worst_s[0], " F%d" % len(new) if new else "", " stop%d" % stops if stops else ""))
        print("| %s (%d, %d) | %s |" % (label, len(cases_found), runs, " | ".join(cells)))


def variant_dir_of(dirname, n, variant):
    return OUT / dirname / ("ls%d" % n) / ("v_" + (variant.replace(",", "-") or "double"))


# ------------------------------------------------------------------------------------------------------------- timing

def quiet(limit=60.0, wait=30.0):
    """Wait until the processes of others (everything but this run) use less than `limit` % of one core together; returns (True,
    that sum) or (False, the last sum) after `wait` seconds.  The VMs of shelxl runs and the tests of other workers show here."""
    deadline = time.time() + wait
    while True:
        out = subprocess.run(["ps", "-Ao", "pid,pcpu,command"], capture_output=True, text=True).stdout.splitlines()[1:]
        busy = 0.0
        me = {str(os.getpid()), str(os.getppid())}
        for line in out:
            parts = line.split(None, 2)
            if len(parts) < 3 or parts[0] in me or "/usr/bin/time" in parts[2] or "takanawa" in parts[2] and " m -t" in parts[2]:
                continue
            busy += float(parts[1])
        if busy < limit or time.time() > deadline:
            return busy < limit, busy
        time.sleep(5)


def timed_run(case, n, variant, threads=8, repeat=1):
    """Wall time and peak memory of `python -m takanawa` with the variant, `repeat` times (the median is printed)."""
    d = variant_dir(case, n, variant)
    d.mkdir(parents=True, exist_ok=True)
    name = "m"
    from takanawa.dev import shelxl
    (d / (name + ".ins")).write_text(with_cycles(case, (case_dir(case) / "input.ins").read_text(encoding="latin-1"), n),
                                     encoding="latin-1")
    shutil.copy(case_dir(case) / "input.hkl", d / (name + ".hkl"))
    env = dict(os.environ, PYTHONPATH=str(ROOT / "src"), TAKANAWA_FP32=variant)
    walls, memory = [], []
    busy = []
    for _ in range(repeat):
        busy.append(quiet())
        started = time.time()
        out = subprocess.run(["/usr/bin/time", "-l", sys.executable, "-m", "takanawa", name, "-t%d" % threads],
                             cwd=d, env=env, capture_output=True, text=True)
        walls.append(time.time() - started)
        for line in out.stderr.splitlines():
            if "maximum resident set size" in line:
                memory.append(int(line.split()[0]) / 2 ** 30)
    walls.sort()
    return {"case": case, "ls": n, "variant": variant, "threads": threads, "walls": walls, "median": walls[len(walls) // 2],
            "peak_gib": max(memory) if memory else None, "others_busy": [round(b[1]) for b in busy],
            "quiet": all(b[0] for b in busy)}


def thread_check(case, n, variant, threads_list):
    """The sums of the normal equations of every cycle (hashes in the log) and the .res and .fcf for -t of each of
    `threads_list`: whether they are the same bits."""
    import hashlib
    d0 = case_dir(case) / ("ls%d" % n) / ("t_" + (variant.replace(",", "-") or "double"))
    found = {}
    for t in threads_list:
        d = d0 / ("t%d" % t)
        d.mkdir(parents=True, exist_ok=True)
        (d / "m.ins").write_text(with_cycles(case, (case_dir(case) / "input.ins").read_text(encoding="latin-1"), n), encoding="latin-1")
        shutil.copy(case_dir(case) / "input.hkl", d / "m.hkl")
        log = d / "log.jsonl"
        log.unlink(missing_ok=True)
        env = dict(os.environ, PYTHONPATH=str(ROOT / "src"), TAKANAWA_FP32=(variant + ",log=" + str(log)).lstrip(","))
        subprocess.run([sys.executable, "-m", "takanawa", "m", "-t%d" % t], cwd=d, env=env, capture_output=True, text=True)
        sums = [json.loads(l) for l in log.read_text().splitlines() if '"sums"' in l] if log.exists() else []
        res = "".join(l for l in (d / "m.res").read_text(encoding="latin-1").splitlines(True) if "created by" not in l)
        fcf = "".join(l for l in (d / "m.fcf").read_text(encoding="latin-1").splitlines(True) if "created by" not in l)
        found[t] = ([(x["normal"], x["right_hand_side"]) for x in sums], hashlib.sha1(res.encode()).hexdigest()[:10],
                    hashlib.sha1(fcf.encode()).hexdigest()[:10])
    first = found[threads_list[0]]
    return {"sums_same": all(found[t][0] == first[0] for t in threads_list), "n_sums": len(first[0]),
            "first_same": all(found[t][0][:1] == first[0][:1] for t in threads_list),
            "res_same": all(found[t][1] == first[1] for t in threads_list),
            "fcf_same": all(found[t][2] == first[2] for t in threads_list)}


def case_variant_line(args, v):
    r = thread_check(args.case, args.ls[0], v, [1, 3, 8])
    return "%s L.S. %d %-14s first sums %s, all sums %s (%d builds) res %s fcf %s" % (
        args.case, args.ls[0], v or "double", r["first_same"], r["sums_same"], r["n_sums"], r["res_same"], r["fcf_same"])


def breakdown(case, n, variant, threads=8):
    """One run with `time` on: the seconds of the parts (the sum over the threads for the rows and the product, wall for the
    Cholesky factor, the solution and the inverse) from the log, and the wall time of the run."""
    d = variant_dir(case, n, variant) / "breakdown"
    d.mkdir(parents=True, exist_ok=True)
    (d / "m.ins").write_text(with_cycles(case, (case_dir(case) / "input.ins").read_text(encoding="latin-1"), n), encoding="latin-1")
    shutil.copy(case_dir(case) / "input.hkl", d / "m.hkl")
    log = d / "log.jsonl"
    log.unlink(missing_ok=True)
    env = dict(os.environ, PYTHONPATH=str(ROOT / "src"), TAKANAWA_FP32=(variant + ",time,log=" + str(log)).lstrip(","),
               OMP_NUM_THREADS=str(threads), OPENBLAS_NUM_THREADS=str(threads))
    started = time.time()
    subprocess.run([sys.executable, "-c", "from takanawa import cli, fp32; cli.main(['m', '-t%d']); fp32.report()" % threads],
                   cwd=d, env=env, capture_output=True, text=True)
    wall = time.time() - started
    seconds = {}
    for line in log.read_text().splitlines():
        record = json.loads(line)
        if record["event"] == "times":
            seconds = record["seconds"]
    return {"case": case, "ls": n, "variant": variant, "wall": wall, "seconds": seconds}


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("command", choices=("prepare", "run", "worker", "table", "time", "matrix", "tcheck", "cond", "summary", "breakdown"))
    parser.add_argument("case")
    parser.add_argument("variants", nargs="*")
    parser.add_argument("--ls", type=int, nargs="+", default=[1])
    parser.add_argument("--variant", default="")
    parser.add_argument("--threads", type=int, default=8)
    parser.add_argument("--repeat", type=int, default=1)
    parser.add_argument("--converge", type=int, default=0)
    parser.add_argument("--what", default="value")
    args = parser.parse_args(argv)
    if args.command == "prepare":
        prepare(args.case, args.ls, args.converge)
    elif args.command == "worker":
        worker(args.case, args.ls[0], args.variant, args.threads)
    elif args.command == "run":
        for n in args.ls:
            for v in args.variants or [""]:
                try:
                    result, seconds = run(args.case, n, v, args.threads)
                except SystemExit as stop:          # a run that the policy refuses (L.S. 0 with TWIN, say) goes on to the next
                    print("%s L.S. %d %-12s FAILED: %s" % (args.case, n, v or "double", stop), flush=True)
                    continue
                print("%s L.S. %d %-12s %.1f s (in %s)" % (args.case, n, v or "double", result["wall"], "%.1f" % seconds), flush=True)
    elif args.command == "table":
        table(args.case, args.ls, args.variants or [""])
    elif args.command == "breakdown":
        for n in args.ls:
            for v in args.variants or [""]:
                print(json.dumps(breakdown(args.case, n, v, args.threads)), flush=True)
    elif args.command == "summary":
        summary(args.variants, args.ls)
    elif args.command == "cond":
        condition_table(args.case.split(","), args.variants, args.ls)
    elif args.command == "tcheck":
        for v in args.variants or [""]:
            print(case_variant_line(args, v), flush=True)
    elif args.command == "matrix":
        matrix(args.variants or [""], args.ls, None if args.case == "all" else [args.case], args.what)
    elif args.command == "time":
        for n in args.ls:
            for v in args.variants or [""]:
                print(json.dumps(timed_run(args.case, n, v, args.threads, args.repeat)), flush=True)


if __name__ == "__main__":
    main()
