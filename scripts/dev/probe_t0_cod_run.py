"""Run shelxl on the real COD inputs with HKLF 5 or ABIN that probe_t0_cod.py found (step T-0, issue takanawa_private#9).

usage: probe_t0_cod_run.py NUMBER [NUMBER ...]   (the CIFs are in out/t0/cod/ or the earlier caches under out/)

Each CIF's `_shelx_res_file`, `_shelx_hkl_file` and `_shelx_fab_file` are written as name.ins, name.hkl, name.fab in
out/t0/exp/cod/<number>/ and shelxl is run on them as they are (-t1), then with L.S. 0 on the .res of its own result.
Prints the lines of the .lst that matter for HKLF 5 and ABIN and the CIF's own R values."""

import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import t0_run                                   # noqa: E402

TOP = Path(__file__).resolve().parents[2]


def find(number):
    for root in (TOP / "out" / "t0" / "cod", TOP.parents[2] / "out" / "t0" / "cod"):
        p = root / ("%d.cif" % number)
        if p.exists():
            return p
    for root in (TOP / "out", TOP.parents[2] / "out"):
        for p in root.glob("*/cod-search/%d.cif" % number):
            return p
    raise FileNotFoundError(number)


def field(text, tag):
    m = re.search(r"(?ms)^%s\s*\n;\s*\n(.*?)\n;" % re.escape(tag), text)
    return m.group(1) if m else None


def cif_value(text, tag):
    m = re.search(r"(?m)^%s\s+(\S+)" % re.escape(tag), text)
    return m.group(1) if m else None


def main():
    pat = re.compile(r"\*\*|Reflections read|Systematic absence|Data suppressed|R\(int\)|R\(sigma\)|wR2 = 0|^ R1 = |"
                     r"Reflection statistics|Unique reflections found|Unique reflections,|Inconsistent|Flack|"
                     r"parameters refined|BASF|ABIN|Mean shift|before cycle +1 |TWST|FVAR")
    for number in map(int, sys.argv[1:]):
        text = find(number).read_text(errors="replace")
        res, hkl, fab = (field(text, t) for t in ("_shelx_res_file", "_shelx_hkl_file", "_shelx_fab_file"))
        name = "c%d" % number
        d = t0_run.ROOT / "cod" / ("%d" % number)
        d.mkdir(parents=True, exist_ok=True)
        (d / (name + ".ins")).write_text(res + "\n")
        (d / (name + ".hkl")).write_text(hkl + "\n")
        if fab is not None:
            (d / (name + ".fab")).write_text(fab + "\n")
        from takanawa.dev import shelxl
        proc = shelxl.run(d, name, flags=("-t1",), mem="2g", timeout=3600)
        (d / "stdout.txt").write_text(proc.stdout)
        print("#" * 8, number, "CIF: R1(gt) %s wR2 %s GooF %s refine_ls_number_parameters %s" % (
            cif_value(text, "_refine_ls_R_factor_gt"), cif_value(text, "_refine_ls_wR_factor_ref"),
            cif_value(text, "_refine_ls_goodness_of_fit_ref"), cif_value(text, "_refine_ls_number_parameters")))
        lst = (d / (name + ".lst")).read_text(errors="replace")
        print("\n".join(l for l in lst.splitlines() if pat.search(l))[-3500:])
        print("stdout Data lines:", [l.strip() for l in proc.stdout.splitlines() if l.startswith(" Data:") or "Systematic absence violations:" in l])


if __name__ == "__main__":
    main()
