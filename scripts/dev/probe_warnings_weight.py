"""Compare uncapped weight search for a synthetic model without BUMP."""

from pathlib import Path

from takanawa import job, weighting
from takanawa.dev import shelxl


def main():
    source = Path(str(Path.home()) + "/claude/takanawa/out/bond-table/synthetic/path14")
    text = (source / "t.ins").read_text().replace("BUMP\n", "")
    for cycles in (0, 1, 10):
        root = Path("out/warnings/weight_cycles_%d" % cycles).resolve()
        root.mkdir(parents=True, exist_ok=True)
        ins = text.replace("L.S. 0", "L.S. %d" % cycles)
        (root / "t.ins").write_text(ins)
        (root / "t.hkl").write_bytes((source / "t.hkl").read_bytes())
        proc = shelxl.run(root, "t", flags=("-t1",), mem="2g")
        (root / "stdout.txt").write_text(proc.stdout)
        lst = (root / "t.lst").read_text(encoding="latin-1")
        for line in lst.splitlines():
            if "Recommended weighting" in line or "appear excessive" in line:
                print(cycles, line)
        result = job.refine_files(root / "t.ins", strict=True)
        fo, sig, fc, k, n = weighting._data(result.refinement)
        group = weighting._Groups(weighting.fc_groups(fc), fo / k, sig / k, fc, n)
        print(cycles, "uncapped", weighting.search(group))


if __name__ == "__main__":
    main()
