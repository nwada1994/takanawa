"""Step R-2: the COD structures of tests/shelxl/test_cod.py without the KNOWN allowances: how many rows of each compare
are outside the criteria of spec section 2, with takanawa's row as it is (none) and with the prototype rows
(probe_r2_prototype.py).  SHELXL runs through the cache of r2_plugin.

    PYTHONPATH=src:scripts/dev:tests/shelxl env/bin/python scripts/dev/probe_r2_cod.py [VARIANT ...]
"""
import json
import sys
import tempfile
from pathlib import Path

import probe_r2_prototype as proto
import r2_plugin                       # noqa: F401
from takanawa.dev import cifref, compare, shelxl

ROOT = Path(__file__).resolve().parents[2]
CIFS = sorted((ROOT / "tests" / "data" / "cod").glob("*.cif")) + [ROOT / "tests" / "data" / "cod" / "extra" / "1572657.cif"]


def main(variants):
    table = {}
    for variant in variants:
        proto.install(variant, 1.0)
        for cif in CIFS:
            d = cifref.read_deposit(cif)
            ins = shelxl.edited(d.res_text, drop={"ACTA"}, ls_cycles=10)
            with tempfile.TemporaryDirectory() as tmp:
                c = compare.compare(ins, d.hkl_text, Path(tmp), name=cif.stem, mem="2g")
            rows = [(r.item, r.shelxl, r.takanawa) for r in c.failures]
            table.setdefault(cif.stem, {})[variant] = rows
            print(variant, cif.stem, len(rows), flush=True)
    (ROOT / "out" / "r2" / "cod_rows.json").write_text(json.dumps(table, indent=1, default=str))


if __name__ == "__main__":
    main(sys.argv[1:] or ["none", "diag", "diag+damp"])
