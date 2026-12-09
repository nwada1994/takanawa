"""Step R-2: 2333601 with parts of the model taken away, against SHELXL, to see which of (a), (b), (c) of I-37 stay
(docs/findings/su-2333601.md).  The start is SHELXL's converged .res of the full model (out/r2/s_t.res, from step R-1),
so both programs reach the same point in a few cycles; the comparison counts the su that are outside the criteria
of spec section 2 (compare.py) and the maximum shift/su of both at the end.

    PYTHONPATH=src:scripts/dev:tests/shelxl env/bin/python scripts/dev/probe_r2_reduce.py VARIANT-OF-ROW NAME [NAME ...]

    PYTHONPATH=src:scripts/dev:tests/shelxl env/bin/python scripts/dev/probe_r2_reduce.py recount [NAME ...]    (offline)

VARIANT-OF-ROW is none (takanawa's row as it is) or diag (probe_r2_prototype.py); NAME is one of REDUCTIONS.
SHELXL goes through the cache of r2_plugin (a real run is counted in out/r2/shelxl-runs.log).  The CCDC data are read
from out/r2 and not written anywhere else.
"""
from __future__ import annotations

import json
import re
import sys
from pathlib import Path

import probe_r2_prototype as proto
import r2_plugin                       # noqa: F401  (SHELXL through the cache of step R-2)
from takanawa.dev import compare, shelxl
from takanawa.shelx import insfile

OUT = Path(__file__).resolve().parents[2] / "out" / "r2"
GEOMETRY = {"DFIX", "DANG", "SADI", "SAME", "FLAT"}
ADP = {"SIMU", "RIGU", "ISOR"}
KEEP_OUT = {"ACTA", "PLAN", "BOND", "LIST", "MORE", "FMAP", "GRID", "CONF", "HTAB", "SIZE"}


def base_text(cycles=15):
    text = (OUT / "s_t.res").read_text(encoding="latin-1")
    return shelxl.edited(text, drop=KEEP_OUT, ls_cycles=cycles)


def fvar_values(text):
    values = []
    for line in text.splitlines():
        if line.startswith("FVAR"):
            values += [float(x) for x in line.split()[1:]]
    return values


def _atom_line(w):
    return len(w) > 6 and re.match(r"^[A-Za-z]+\d+[A-Za-z]*(\^\w)?$", w[0]) and w[1].isdigit() and \
        re.match(r"^-?\d+\.\d+$", w[5])


def _with_sof(line, value):
    parts = re.split(r"(\s+)", line.rstrip("\n"))
    k = 0
    for i, token in enumerate(parts):
        if token and not token.isspace():
            if k == 5:
                parts[i] = "%.5f" % value
                break
            k += 1
    return "".join(parts)


def fix_occupancies(text):
    """Every sof 10m+f (m a free variable) as a fixed 10 + f * FVAR(m) (or f * (1 - FVAR(m)) for -m)."""
    fv = fvar_values(text)
    out = []
    for line in text.splitlines():
        w = line.split()
        if _atom_line(w):
            s = float(w[5])
            if 20 < abs(s) < 1000:                  # a free variable code (21 and up)
                m, f = divmod(abs(s), 10)
                occ = f * (fv[int(m) - 1] if s > 0 else 1 - fv[int(m) - 1])
                line = _with_sof(line, 10 + occ)
        out.append(line)
    return "\n".join(out) + "\n"


def drop_hydrogens(text):
    ins = insfile.read(text)
    h_types = {i + 1 for i, el in enumerate(ins.sfac) if el.upper() == "H"}
    out = []
    for line in text.splitlines():
        w = line.split()
        if w and w[0].upper() in ("AFIX", "HFIX"):
            continue
        if _atom_line(w) and int(w[1]) in h_types:
            continue
        out.append(line)
    return "\n".join(out) + "\n"


def drop_second_part_of_iodine(text):
    """The atoms of PART 2 gone, those of PART 1 at the occupancy 1."""
    out = []
    part = 0
    for line in text.splitlines():
        w = line.split()
        if w and w[0].upper() == "PART":
            part = int(w[1])
        if part == 2 and _atom_line(w):
            continue
        if part == 1 and _atom_line(w) and abs(float(w[5])) > 20:
            line = _with_sof(line, 11.0)
        out.append(line)
    return "\n".join(out) + "\n"


REDUCTIONS = {
    "full": lambda t: t,
    "no-restraints": lambda t: shelxl.edited(t, drop=GEOMETRY | ADP),
    "no-geometry-restraints": lambda t: shelxl.edited(t, drop=GEOMETRY),
    "no-adp-restraints": lambda t: shelxl.edited(t, drop=ADP),
    "fixed-occupancies": fix_occupancies,
    "no-hydrogens": drop_hydrogens,
    "one-iodine-component": drop_second_part_of_iodine,
}


def first_cycle(name):
    """SHELXL one cycle (L.S. 1) from SHELXL's converged structure with the reduction applied; its su are those of
    the matrix at the input structure.  takanawa's state at the same input (probe_r2_cov.dump) gives the su of the
    rows to be tried, offline (probe_r2_survey.evaluate).  Returns the dict of counts."""
    import probe_r2_cov as C
    import probe_r2_lib as L
    import probe_r2_survey as V
    wd = OUT / "reduce" / name
    wd.mkdir(parents=True, exist_ok=True)
    text = REDUCTIONS[name](base_text(1))
    (wd / "t.ins").write_text(text, encoding="latin-1")
    (wd / "t.hkl").write_text((OUT / "t.hkl").read_text(encoding="latin-1"), encoding="latin-1")
    r2_plugin.cached_run(wd, "t", flags=("-t1",), mem="2g")
    C.dump("reduce_" + name, "reduce/%s/t.ins" % name, "reduce/%s/t.hkl" % name)
    S = L.load("reduce_" + name)
    shx = L.shelxl_su(S, (wd / "t.lst").read_text(encoding="latin-1"))
    result = V.evaluate(S, shx)
    result["n_independent"] = S["c"]["n_ind"]
    result["n_restraints"] = S["c"]["n_restraints"]
    print(name, json.dumps(result, default=str), flush=True)
    (wd / "summary.json").write_text(json.dumps(result, indent=1, default=str))
    return result


def recount(names=None):
    """The counts of `first` again from the states and the .lst files already there (nothing runs: no takanawa, no
    SHELXL), with the criteria of compare.py (no lower limit on SHELXL's su; probe_r2_survey.evaluate) and, as in the first
    version, only SHELXL's su of 5e-4 or more without the su of isotropic U.  Writes reduce/NAME/summary_recount.json."""
    import probe_r2_survey as V
    out = {}
    for name in names or REDUCTIONS:
        wd = OUT / "reduce" / name
        if not (wd / "t.lst").exists():
            continue
        S, shx = V.recount_state("reduce_" + name, wd / "t.lst")
        _, shx_first = V.recount_state("reduce_" + name, wd / "t.lst", iso=False)
        result = dict(now=V.evaluate(S, shx), first=V.evaluate(S, shx_first, floor=5e-4),
                      n_independent=S["c"]["n_ind"], n_restraints=S["c"]["n_restraints"])
        (wd / "summary_recount.json").write_text(json.dumps(result, indent=1, default=str))
        out[name] = result
    return out


def categorise(item):
    m = re.match(r"^(\S+) (x|y|z) su$", item)
    if m:
        return "%s su" % m.group(2)
    if re.match(r"^\S+ U\d\d su$", item):
        return "U su"
    if re.match(r"^FVAR \d+ su$", item):
        return "FVAR su"
    if item.endswith(" su"):
        return "other su"
    return "values etc."


def run(variant, name):
    proto.install(variant, 1.0)
    text = REDUCTIONS[name](base_text())
    hkl = (OUT / "t.hkl").read_text(encoding="latin-1")
    wd = OUT / "reduce" / ("%s-%s" % (name, variant))
    wd.mkdir(parents=True, exist_ok=True)
    result = compare.compare(text, hkl, wd, name="t", mem="2g")
    (wd / "comparison.md").write_text(compare.format_comparison(result, all_rows=True))
    counts = {}
    for r in result.failures:
        counts[categorise(r.item)] = counts.get(categorise(r.item), 0) + 1
    rows = {r.item: r for r in result.rows}
    compared = sum(r.ok is not None for r in result.rows)
    summary = dict(name=name, variant=variant, compared=compared, outside=len(result.failures), by_kind=counts,
                   max_shift=[rows[k].shelxl for k in rows if k.startswith("max shift")][:1] +
                             [rows[k].takanawa for k in rows if k.startswith("max shift")][:1],
                   parameters=[rows["parameters"].shelxl, rows["parameters"].takanawa] if "parameters" in rows else None,
                   restraints=[rows["restraints"].shelxl, rows["restraints"].takanawa] if "restraints" in rows else None,
                   notes=list(result.notes), shelxl_errors=list(result.shelxl_errors))
    (wd / "summary.json").write_text(json.dumps(summary, indent=1, default=str))
    print(json.dumps(summary, default=str), flush=True)


if __name__ == "__main__":
    if sys.argv[1] == "first":
        for n in sys.argv[2:]:
            first_cycle(n)
    elif sys.argv[1] == "recount":
        for n, r in recount(sys.argv[2:] or None).items():
            print(n, {v: (r["now"][v]["all"], r["first"][v]["all"]) for v in r["now"]})
    else:
        for n in sys.argv[2:]:
            run(sys.argv[1], n)
