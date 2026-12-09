"""Choose the new hold-out CODs of the D-109 rule (docs/findings/qpeaks-near-atoms.md section 2.16).

The rule of choosing is written in 2.16 before this script is run.  COD numbers are taken in order; of each the
first 30 kB (a Range request) give the cell, the space group and the volume; the whole CIF is fetched only when the
cell passes.  No difference map, no Q peak list of takanawa or shelxl is computed here: the last test is only whether
takanawa takes the input (L.S. 10 without FMAP and PLAN, the same refusals as for the comparison).

    PYTHONPATH=src env/bin/python scripts/dev/probe_qpeaks_holdout_select.py up 2023295 [limit]
    PYTHONPATH=src env/bin/python scripts/dev/probe_qpeaks_holdout_select.py down 2022794 [limit]

Output: out/qpeaks-2/holdout29/<number>.cif (the CIFs whose cell passed), selection.log (one line per number seen).
"""
from __future__ import annotations

import json
import re
import sys
import time
import urllib.error
import urllib.request
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = Path("out/qpeaks-2/holdout29")
URL = "https://www.crystallography.net/cod/%d.cif"
HEAD_BYTES = 30000
MIN_ANGLE = 111.0           # the largest cell angle as written in the CIF
MAX_VOLUME = 2600.0         # A^3
MIN_ATOMS = 30              # atoms of the .res (hydrogen atoms included)
PER_SPACE_GROUP = 2
MAX_HEXAGONAL = 2           # inputs whose largest angle is exactly 120 degrees
WANT = 6
PAUSE = 1.0                 # seconds between two requests
EXCLUDED = set()            # numbers of tests/data/cod (and findings 2.12): filled in main()


def get(number, head=True):
    request = urllib.request.Request(URL % number, headers={"Range": "bytes=0-%d" % (HEAD_BYTES - 1)} if head else {})
    try:
        with urllib.request.urlopen(request, timeout=30) as response:
            return response.read(6_000_000)
    except urllib.error.HTTPError as e:
        if e.code == 404:
            return None
        raise


def cell_of(text):
    """(angles, volume, space group symbol) as the CIF writes them; None for what is missing."""
    number = lambda name: (lambda m: float(m.group(1)) if m else None)(
        re.search(r"(?m)^_%s\s+([-+0-9.]+)" % name, text))
    angles = tuple(number("cell_angle_" + k) for k in ("alpha", "beta", "gamma"))
    m = re.search(r"(?m)^_(?:space_group|symmetry_space_group)_name_H-M(?:_alt)?\s+(?:'([^']*)'|\"([^\"]*)\"|(\S+))", text)
    symbol = "".join(next(g for g in m.groups() if g is not None).split()) if m else None
    return angles, number("cell_volume"), symbol


def main(argv):
    direction, start = argv[0], int(argv[1])
    limit = int(argv[2]) if len(argv) > 2 else 600
    step = 1 if direction == "up" else -1
    from takanawa.dev import cifref, fourier_check as fc, shelxl
    from takanawa.shelx import insfile
    ROOT.mkdir(parents=True, exist_ok=True)
    data = HERE.parents[1] / "tests" / "data" / "cod"
    used = {int(p.stem) for p in data.rglob("*.cif") if p.stem.isdigit() and p.parent.name != "holdout29"}
    used |= {2243923, 2023221, 2244034, 2237875, 2023025, 2243787, 1572657, 1569852}
    chosen = json.loads((ROOT / "chosen.json").read_text()) if (ROOT / "chosen.json").exists() else []
    log = (ROOT / "selection.log").open("a")

    def say(number, what):
        line = "%d %s" % (number, what)
        print(line, flush=True)
        log.write(line + "\n")
        log.flush()

    seen = 0
    for k in range(limit):
        number = start + step * k
        if len(chosen) >= WANT:
            break
        if number in used:
            say(number, "used before")
            continue
        time.sleep(PAUSE)
        text = get(number)
        if text is None:
            say(number, "no CIF")
            continue
        seen += 1
        angles, volume, symbol = cell_of(text.decode("latin-1"))
        if None in angles or volume is None:
            say(number, "cell not in the first %d bytes (angles %s, volume %s)" % (HEAD_BYTES, angles, volume))
            continue
        largest = max(angles)
        if largest < MIN_ANGLE or volume > MAX_VOLUME:
            say(number, "cell: largest angle %.3f, volume %.0f, %s: not taken" % (largest, volume, symbol))
            continue
        time.sleep(PAUSE)
        path = ROOT / ("%d.cif" % number)
        path.write_bytes(get(number, head=False))
        body = path.read_text(encoding="latin-1", errors="replace")
        if "_shelx_res_file" not in body or "_shelx_hkl_file" not in body:
            say(number, "cell passes (%.3f, %.0f, %s) but no _shelx_res_file/_shelx_hkl_file" % (largest, volume, symbol))
            continue
        try:
            d = cifref.read_deposit(path)
            n_atoms = len(insfile.read(d.res_text).atoms)
        except Exception as e:                                          # noqa: BLE001
            say(number, "cell passes (%.3f, %.0f, %s) but the deposit cannot be read: %s: %s"
                % (largest, volume, symbol, type(e).__name__, str(e)[:100]))
            continue
        if n_atoms < MIN_ATOMS:
            say(number, "cell passes (%.3f, %.0f, %s) but %d atoms" % (largest, volume, symbol, n_atoms))
            continue
        same = sum(1 for c in chosen if c["space_group"] == symbol)
        hexagonal = abs(largest - 120.0) < 0.005
        if same >= PER_SPACE_GROUP:
            say(number, "cell passes (%.3f, %.0f, %s, %d atoms) but the space group is taken twice" % (largest, volume, symbol, n_atoms))
            continue
        if hexagonal and sum(1 for c in chosen if abs(c["max_angle"] - 120.0) < 0.005) >= MAX_HEXAGONAL:
            say(number, "cell passes (%.3f, %.0f, %s, %d atoms) but two of 120 degrees are taken" % (largest, volume, symbol, n_atoms))
            continue
        ins = shelxl.with_disp(shelxl.edited(d.res_text, drop={"ACTA", "LIST", "FMAP", "PLAN", "GRID"}, ls_cycles=10),
                               d.reference.dispersion)
        out = fc.run_takanawa(ins, d.hkl_text, ROOT / "accept" / str(number), "t")
        if not out["takanawa_res"].strip():
            say(number, "cell passes (%.3f, %.0f, %s, %d atoms) but takanawa does not take it: %s"
                % (largest, volume, symbol, n_atoms, " | ".join(l.strip() for l in out["takanawa"][0].splitlines() if "**" in l)[:200]))
            continue
        chosen.append(dict(number=number, space_group=symbol, max_angle=largest, volume=volume, atoms=n_atoms,
                           angles=angles))
        (ROOT / "chosen.json").write_text(json.dumps(chosen, indent=1))
        say(number, "CHOSEN: %s, angles %s, volume %.0f, %d atoms (%d of %d)" % (symbol, angles, volume, n_atoms, len(chosen), WANT))
    say(start + step * (k if k < limit else limit - 1), "stop: %d numbers looked at, %d with a CIF, %d chosen" % (k + 1, seen, len(chosen)))


if __name__ == "__main__":
    main(sys.argv[1:])
