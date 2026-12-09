"""Step R-2: find SHELXL outputs lying in the main checkout's out/ that can serve as extra data for the origin-fixing
rows: a polar space group, a .res and a .lst of the same run with at least 5 cycles and a small last shift,
and the .hkl.  Writes out/r2/scan.json (one entry per distinct (hkl size, cell) family; the newest run).

    PYTHONPATH=src env/bin/python scripts/dev/probe_r2_scan.py ROOT
"""
import json
import os
import re
import sys
from pathlib import Path

from cctbx import sgtbx

OUT = Path(__file__).resolve().parents[2] / "out" / "r2"


def space_group(res_text):
    latt, symm = None, []
    for line in res_text.splitlines():
        w = line.split()
        if not w:
            continue
        if w[0].upper() == "LATT":
            latt = int(w[1])
        elif w[0].upper() == "SYMM":
            symm.append(line[4:].strip())
        elif w[0].upper() == "SFAC":
            break
    if latt is None:
        return None
    sg = sgtbx.space_group()
    try:
        if latt > 0:
            sg.expand_inv(sgtbx.tr_vec((0, 0, 0)))
        sg.expand_smx(sgtbx.rt_mx("x,y,z"))
        for s in symm:
            sg.expand_smx(sgtbx.rt_mx(s.replace(" ", "").replace("+-", "-")))
        sg.expand_ltr(sgtbx.tr_vec({2: (0.5, 0.5, 0.5), 3: (2 / 3, 1 / 3, 1 / 3), 4: (0, .5, .5), 5: (.5, 0, .5),
                                    6: (.5, .5, 0), 7: (.5, .5, 0)}.get(abs(latt), (0, 0, 0))))
        if latt == 4:
            sg.expand_ltr(sgtbx.tr_vec((0.5, 0, 0.5)))
            sg.expand_ltr(sgtbx.tr_vec((0.5, 0.5, 0)))
        if latt == 3:
            sg.expand_ltr(sgtbx.tr_vec((1 / 3, 2 / 3, 2 / 3)))
    except Exception:
        return None
    return sg


def polar_dims(sg):
    return len(sgtbx.structure_seminvariants(sg).select(discrete=False).vectors_and_moduli())


def main(root):
    found = {}
    for dirpath, dirnames, filenames in os.walk(root):
        for f in filenames:
            if not f.endswith(".lst"):
                continue
            name = f[:-4]
            d = Path(dirpath)
            res, hkl = d / (name + ".res"), d / (name + ".hkl")
            if not res.exists() or not hkl.exists() or "shelxl" not in dirpath:
                continue
            try:
                lst = (d / f).read_text(encoding="latin-1")
                res_text = res.read_text(encoding="latin-1")
            except OSError:
                continue
            cycles = re.findall(r"Least-squares cycle\s+(\d+)", lst)
            if not cycles or int(cycles[-1]) < 5:
                continue
            m = re.findall(r"Mean shift/esd =\s*([-\d.]+)\s+Maximum =\s*([-\d.]+)", lst)
            if not m or abs(float(m[-1][1])) > 0.05:
                continue
            if "Floating origin restraints generated" not in lst:
                continue
            sg = space_group(res_text)
            if sg is None or polar_dims(sg) == 0:
                continue
            cell = re.search(r"^CELL\s+(.*)$", res_text, re.M)
            key = (hkl.stat().st_size, cell.group(1).split()[1:4].__repr__() if cell else "")
            mtime = (d / f).stat().st_mtime
            if key not in found or mtime > found[key]["mtime"]:
                found[key] = dict(dir=str(d), name=name, mtime=mtime, cycles=int(cycles[-1]), group=str(sg.info()),
                                  polar=polar_dims(sg), hkl_bytes=hkl.stat().st_size,
                                  restraints=len(re.findall(r"^(DFIX|DANG|SADI|SAME|SIMU|RIGU|ISOR|FLAT|DELU)\b", res_text, re.M)),
                                  fvar=bool(re.search(r"^FVAR\s+\S+\s+\S+", res_text, re.M)))
    OUT.mkdir(parents=True, exist_ok=True)
    entries = sorted(found.values(), key=lambda e: (e["group"], e["dir"]))
    (OUT / "scan.json").write_text(json.dumps(entries, indent=1))
    print(len(entries), "families")
    from collections import Counter
    print(Counter(e["group"] for e in entries))


if __name__ == "__main__":
    main(sys.argv[1])
