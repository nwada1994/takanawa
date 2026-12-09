"""Observe EXTI parameter diagnostics at four widely separated input values."""

from pathlib import Path
import re

from takanawa.dev import shelxl


def main():
    source = Path(str(Path.home()) + "/claude/takanawa/out/swat/forms/t-p-1-14_ls0_SWAT_1_5_2")
    text = (source / "t.ins").read_text(encoding="latin-1")
    for name, value in (("negative", "-0.1"), ("small", "0.1"),
                        ("one", "1"), ("large", "10")):
        dest = Path("out/warnings/exti_parameter_" + name).resolve()
        dest.mkdir(parents=True, exist_ok=True)
        ins = re.sub(r"(?m)^SWAT.*$", "EXTI " + value, text)
        (dest / "t.ins").write_text(ins, encoding="latin-1")
        (dest / "t.hkl").write_bytes((source / "t.hkl").read_bytes())
        proc = shelxl.run(dest, "t", flags=("-t1",), mem="2g")
        (dest / "stdout.txt").write_text(proc.stdout)
        listing = (dest / "t.lst").read_text(encoding="latin-1")
        warnings = [line for line in listing.splitlines() if "EXTI" in line and "**" in line]
        print(name, proc.returncode, warnings)


if __name__ == "__main__":
    main()
