"""Step R-2: the su that SHELXL prints are rounded to 5 decimals, which limits what the su of the heavy atoms can say about
the origin-fixing row.  Here the sigma of every reflection is multiplied by a factor (the su grow by about the same
factor, the intensities, the weights relative to each other and the structure do not change much), SHELXL is run on
that, and the state of takanawa at SHELXL's final structure is dumped (probe_r2_cov.dump) so that the su of other rows
can be tried against su that carry more digits.

    PYTHONPATH=src:scripts/dev:tests/shelxl env/bin/python scripts/dev/probe_r2_scaled.py TAG SOURCE_DIR NAME [FACTOR [CYCLES]]

SOURCE_DIR holds NAME.res and NAME.hkl of an earlier SHELXL run (the .res is the start, L.S. 10).  Writes
out/r2/scaled/TAG/ and the state out/r2/state `scaled_TAG`.  SHELXL runs through the cache of r2_plugin (counted).
"""
import re
import sys
from pathlib import Path

import probe_r2_cov as C
import r2_plugin                       # noqa: F401
from takanawa.dev import shelxl

OUT = C.OUT


def _fit(value, width, decimals):
    while decimals >= 0:
        text = "%*.*f" % (width, decimals, value)
        if len(text) <= width:
            return text
        decimals -= 1
    raise ValueError("does not fit: %r" % value)


def scale_hkl(text, factor):
    """HKLF 4 lines (3I4, 2F8.x, maybe a batch number) with sigma times factor; other lines as they are."""
    lines = []
    for line in text.splitlines():
        if len(line) >= 28 and re.match(r"^[-\d ]{12}$", line[:12]) and "." in line[12:20] and "." in line[20:28]:
            fo, sg = line[12:20], line[20:28]
            decimals = len(sg.strip().split(".")[1])
            lines.append("%s%s%s%s" % (line[:12], fo, _fit(float(sg) * factor, 8, decimals), line[28:]))
        else:
            lines.append(line)
    return "\n".join(lines) + "\n"


def main(tag, source, name, factor=10.0, cycles=1):
    source = Path(source)
    d = OUT / "scaled" / tag
    d.mkdir(parents=True, exist_ok=True)
    res = (source / (name + ".res")).read_text(encoding="latin-1")
    ins = shelxl.edited(res, drop={"ACTA", "PLAN", "BOND", "LIST", "MORE", "FMAP", "GRID", "CONF", "HTAB", "SIZE"},
                        ls_cycles=cycles)
    (d / "t.ins").write_text(ins, encoding="latin-1")
    (d / "t.hkl").write_text(scale_hkl((source / (name + ".hkl")).read_text(encoding="latin-1"), factor),
                             encoding="latin-1")
    r2_plugin.cached_run(d, "t", flags=("-t1",), mem="2g")
    lst = (d / "t.lst").read_text(encoding="latin-1")
    cycles = re.findall(r"Least-squares cycle\s+(\d+)", lst)
    shift = re.findall(r"Mean shift/esd =\s*([-\d.]+)\s+Maximum =\s*([-\d.]+) for\s+(.*)", lst)
    print(tag, "cycles", cycles[-1] if cycles else None, "last max shift/esd", shift[-1] if shift else None, flush=True)
    # the matrix of the first cycle is at the input structure: takanawa's state is dumped there (t.ins), not at the
    # structure the cycle ends in (t.res), when cycles == 1
    C.dump("scaled_" + tag, "scaled/%s/%s" % (tag, "t.ins" if cycles == 1 else "t.res"), "scaled/%s/t.hkl" % tag)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2], sys.argv[3], float(sys.argv[4]) if len(sys.argv) > 4 else 10.0,
         int(sys.argv[5]) if len(sys.argv) > 5 else 1)
