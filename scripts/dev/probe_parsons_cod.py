"""The absolute-structure lines of shelxl and of takanawa on COD structures (docs/findings/absolute-structure.md, 0.3.0).

    PYTHONPATH=src env/bin/python scripts/dev/probe_parsons_cod.py [CIF ...] [--work DIR]

Without names: every structure of tests/data/cod without a centre of symmetry (LATT < 0) and without HKLF 5, except the four
that the rules were looked at with.  ACTA is left out, the cycles are those of the deposit, and the DISP that shelxl uses is
written for both programs.  Same: the number of quotients, x within 0.05 su + 0.001, su within one unit of its last digit,
and the same remarks in the same order.
"""
import re
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))
from takanawa.dev import cifref, compare, listing_check, shelxl  # noqa: E402

LOOKED_AT = {"2243787", "2022948", "1571068", "2244034"}
VALUE = re.compile(r"Flack x =\s*([-\d.]+)\((\d+)\) (by classical|from (\d+) selected)")


def lines_of(stdout, lst, own_warnings=False):
    """The values of the standard output, and every line of name.lst from the first value to the next section."""
    return ([(float(m[1]), int(m[2]), m[4] and int(m[4])) for m in map(VALUE.search, stdout.splitlines()) if m],
            [line for line in listing_check.absolute_block(lst, own_warnings) if "from # selected" not in line and "by classical" not in line])


def same(a, b):
    (va, ra), (vb, rb) = a, b
    return (ra == rb and len(va) == len(vb) and all(
        q[2] == p[2] and abs(q[1] - p[1]) <= 1 and (abs(q[0] - p[0]) <= 0.05 * p[1] / 1000 + 0.001 + 1e-9 or p[1] == 999)
        for p, q in zip(va, vb)))


def one(cif, work):
    try:
        deposit = cifref.read_deposit(cif)
    except Exception as e:      # noqa: BLE001 - a CIF that the reader does not take, or one without .res and .hkl
        return type(e).__name__
    if not deposit.res_text or not deposit.hkl_text:
        return None
    work = work / cif.stem
    work.mkdir(parents=True, exist_ok=True)
    ins = shelxl.edited(deposit.res_text, drop={"ACTA"})
    if not re.search(r"(?mi)^LATT\s+-", ins) or re.search(r"(?mi)^HKLF\s+5", ins):
        return None
    try:
        ins = shelxl.with_disp(ins, compare.learn_disp(ins, deposit.hkl_text, work / "disp", "pre", mem="2g"))
    except Exception:       # noqa: BLE001 - the input has its DISP already, or shelxl makes no CIF of it
        pass
    out = listing_check.run_both(ins, deposit.hkl_text, work, "x")
    twin = bool(re.search(r"(?mi)^TWIN", ins))
    return lines_of(*out["shelxl"][:2]), lines_of(*out["takanawa"][:2], own_warnings=True), twin, bool(re.search(r"(?mi)^EXTI", ins)), out["takanawa"][0]


def main(argv):
    work = ROOT / "out" / "parsons-cod"
    names = [Path(a) for a in argv] or [p for p in sorted((ROOT / "tests/data/cod").rglob("*.cif")) if p.stem not in LOOKED_AT]
    with ThreadPoolExecutor(2) as pool:
        def guarded(cif):
            try:
                return one(cif, work)
            except Exception as e:      # noqa: BLE001 - named in the table, and the others go on
                return "%s: %s" % (type(e).__name__, str(e)[:90])

        for cif, r in zip(names, pool.map(guarded, names)):
            if r is None:
                continue
            if isinstance(r, str):
                print(cif.stem, "not read (%s)" % r, flush=True)
                continue
            a, b, twin, exti, text = r
            verdict = "SAME" if same(a, b) else "DIFFERENT"
            if not b[0]:
                stop = [line for line in text.splitlines() if "**" in line and "Warning" not in line]
                verdict = "no value from takanawa (%s)" % (stop[0].strip() if stop else "named" if "for this model" in text else "none")
                if not a[0]:
                    verdict = "SAME: none in both"
            print(cif.stem, "TWIN" if twin else "", "EXTI" if exti else "", verdict, "| shelxl", *a, "| takanawa", *b, flush=True)


if __name__ == "__main__":
    main(sys.argv[1:])
