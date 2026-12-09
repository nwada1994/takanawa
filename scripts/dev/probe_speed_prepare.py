"""Write name.ins (the deposited .res without ACTA) and name.hkl for the step P-0 speed survey.

    PYTHONPATH=src env/bin/python scripts/dev/probe_speed_prepare.py OUTDIR NAME...

NAME is a COD number (tests/data/cod/NAME.cif) or 2506278 (tests/data/2506278.cif).  Each input
goes to OUTDIR/NAME/NAME.{ins,hkl}; a one-line summary (atoms, L.S., reflections in the .hkl) is printed.
"""

from __future__ import annotations

import re
import sys
from pathlib import Path

from takanawa.dev import cifref

REPO = Path(__file__).resolve().parents[2]


def main(argv):
    out = Path(argv[0]).resolve()
    for name in argv[1:]:
        path = REPO / "tests" / "data" / (name + ".cif")
        if not path.exists():
            path = REPO / "tests" / "data" / "cod" / (name + ".cif")
        deposit = cifref.read_deposits(path)[0]
        folder = out / name
        folder.mkdir(parents=True, exist_ok=True)
        kept = [line for line in deposit.res_text.splitlines(keepends=True)
                if not re.match(r"^\s*ACTA(\s|$)", line, re.IGNORECASE)]
        (folder / (name + ".ins")).write_text("".join(kept), encoding="latin-1")
        (folder / (name + ".hkl")).write_text(deposit.hkl_text or "", encoding="latin-1")
        ls = [l for l in kept if re.match(r"^\s*L\.S\.", l)]
        n_hkl = sum(1 for l in (deposit.hkl_text or "").splitlines() if l.strip())
        print(name, "ls:", ls[0].strip() if ls else None, "hkl lines:", n_hkl,
              "params(ref):", deposit.reference.n_parameters)


if __name__ == "__main__":
    main(sys.argv[1:])
