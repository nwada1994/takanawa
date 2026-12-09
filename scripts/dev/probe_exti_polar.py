"""Split the polar-direction differences of a comparison.md of probe_exti_nc.py into the common
translation of the origin and the rest (step 27a, docs/findings/exti.md).

For each axis named: the mean difference takanawa - shelxl over the atoms (A), the largest
difference left after removing the mean in units of the shelxl su, and the range of
su(takanawa)/su(shelxl).  Usage: probe_exti_polar.py AXES comparison.md [...]  (AXES: y, z, xyz)
"""
import re
import sys

CELL = {"x": 14.0, "y": 15.0, "z": 16.0}


def read(path, cell=CELL):
    rows = {}
    for line in open(path, encoding="utf-8"):
        m = re.match(r"\| (\S+) ([xyz])( su)? \| (\S+) \| (\S+) \|", line)
        if m:
            name, axis, su, shelxl, takanawa = m.groups()
            try:
                rows.setdefault((name, axis), {})["su" if su else "value"] = (float(shelxl), float(takanawa))
            except ValueError:
                pass
    return rows


def main(axes, paths):
    for path in paths:
        rows = read(path)
        for axis in axes:
            atoms = [k for k in rows if k[1] == axis and "value" in rows[k] and "su" in rows[k]]
            if not atoms:
                continue
            d = [(rows[k]["value"][1] - rows[k]["value"][0]) for k in atoms]
            mean = sum(d) / len(d)
            su = [rows[k]["su"][0] for k in atoms]
            resid = [abs(x - mean) / s if s > 0 else 0 for x, s in zip(d, su)]
            ratio = [rows[k]["su"][1] / rows[k]["su"][0] for k in atoms if rows[k]["su"][0] > 0]
            print("%s axis %s: n=%d, mean difference %.2e (frac), %.5f A; largest |difference - mean| %.2f su "
                  "(shelxl su); largest |difference| %.2f su; su ratio takanawa/shelxl %.2f..%.2f"
                  % (path, axis, len(atoms), mean, mean * (CELL[axis] if len(sys.argv) else 1), max(resid),
                     max(abs(x) / s for x, s in zip(d, su) if s > 0), min(ratio), max(ratio)))


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2:])
