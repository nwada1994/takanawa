"""Compare extinction advice after changing selected synthetic intensities."""

from pathlib import Path
import re

from cctbx import uctbx
from takanawa.dev import shelxl


def main():
    source = Path(str(Path.home()) + "/claude/takanawa/out/swat/cmp/t-p-1-14b-controlfull/main/shelxl")
    ins = (source / "t.res").read_text(encoding="latin-1")
    ins = re.sub(r"(?m)^L\.S\.\s+\d+", "L.S. 0", ins)
    ins = re.sub(r"(?m)^FVAR\s+\S+", "FVAR 0.8", ins, count=1)
    hkl = (source / "t.hkl").read_text().splitlines()
    cell = uctbx.unit_cell((14, 15, 16, 90, 90, 90))
    cases = (("baseline", 1.0, 1.0), ("low_angle_down", 0.5, 1.0),
             ("low_angle_up", 1.5, 1.0), ("high_angle_down", 1.0, 0.5),
             ("high_angle_up", 1.0, 1.5))
    for name, low, high in cases:
        dest = Path("out/warnings/exti_" + name).resolve()
        dest.mkdir(parents=True, exist_ok=True)
        (dest / "t.ins").write_text(ins, encoding="latin-1")
        lines = []
        for line in hkl:
            h, k, l = (int(line[i:i+4]) for i in (0, 4, 8))
            if (h, k, l) == (0, 0, 0):
                lines.append(line)
                continue
            d = cell.d((h, k, l))
            factor = low if d > 3 else high if d < 1.3 else 1.0
            fo = float(line[12:20]) * factor
            sig = float(line[20:28]) * factor
            lines.append("%4d%4d%4d%8.2f%8.2f" % (h, k, l, fo, sig))
        (dest / "t.hkl").write_text("\n".join(lines) + "\n")
        proc = shelxl.run(dest, "t", flags=("-t1",), mem="2g")
        (dest / "stdout.txt").write_text(proc.stdout)
        lst = (dest / "t.lst").read_text(encoding="latin-1")
        print(name, proc.returncode, "correction may be required" in lst)


if __name__ == "__main__":
    main()
