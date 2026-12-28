"""takanawa against SHELXL on EADP and EXYZ for atoms on special positions (issue #11).

    PYTHONPATH=src:scripts/dev env/bin/python scripts/dev/compare_eadp_special.py list
    PYTHONPATH=src:scripts/dev env/bin/python scripts/dev/compare_eadp_special.py GROUP[:NAME] ...

The cases are those of probe_eadp_special.py (`cases_<group>`), refined to convergence
(L.S. 40, no DAMP) and compared with takanawa.dev.compare (spec §2).  Output goes to
out/eadp-special/compare/<group>/<name>/ (not in git); one line per case is printed, with the
rows outside the criteria.
"""

from __future__ import annotations

import os
import sys
import time
from pathlib import Path

for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(key, "1")

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts" / "dev"))

import eadp_special_synth as S          # noqa: E402
import probe_eadp_special as P          # noqa: E402
from takanawa.dev import compare        # noqa: E402

OUT = ROOT / "out" / "eadp-special" / "compare"
GROUPS = ("pmmm", "high", "iso_all", "coded", "occ", "exyz", "sof", "combined", "twin", "more", "apart",
          "iso_coded")


def converged(cell, atoms, instructions, seed=1, fvar="1.0", ls=40, data_atoms=None, exti=0.0, **kw):
    """The case of the probe, with the cycles that converge and no DAMP."""
    for key in ("damp", "more"):
        kw.pop(key, None)
    text = S.ins(cell, atoms, instructions=instructions, ls=ls, seed=seed, fvar=fvar, **kw)
    return text, S.data(cell, data_atoms or atoms, seed=seed, fvar_values=[float(v) for v in fvar.split()],
                        exti=exti)


def cases(group):
    P.case = converged
    return getattr(P, "cases_" + group)()


def run(group, name, workdir):
    ins, hkl = cases(group)[name]
    return compare.compare(ins, hkl, workdir, name="t", mem="2g")


def main():
    if sys.argv[1:] == ["list"]:
        for group in GROUPS:
            print(group, " ".join(cases(group)))
        return 0
    bad = 0
    for word in sys.argv[1:]:
        group, _, only = word.partition(":")
        for name in [only] if only else list(cases(group)):
            started = time.time()
            try:
                result = run(group, name, OUT / group / name)
            except Exception as e:      # noqa: BLE001 - a stop of shelxl is a case of its own
                print("%-10s %-24s %s: %s" % (group, name, type(e).__name__, str(e)[:200]))
                bad += 1
                continue
            text = compare.format_comparison(result)
            (OUT / group / name / "compare.txt").write_text(compare.format_comparison(result, all_rows=True))
            n = sum(r.ok is not None for r in result.rows)
            bad += bool(result.failures)
            print("%-10s %-24s rows %d failures %d (%.0f s)" % (group, name, n, len(result.failures),
                                                                time.time() - started))
            for row in result.failures[:8]:
                print("      %s: %s / %s (%s)" % (row.item, row.shelxl, row.takanawa, row.tolerance))
            if result.notes:
                print("      notes: %s" % result.notes)
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
