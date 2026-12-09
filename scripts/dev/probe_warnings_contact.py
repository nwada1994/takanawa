"""Run close-contact controls using the split-axis synthetic input."""

from pathlib import Path

from takanawa.dev import shelxl


def main():
    base = Path("out/warnings/split_axes")
    source = (base / "t.ins").read_text()
    old = "C2 1 0.12000 0.38000 0.44000"
    assert old in source
    cases = {
        "identity_02": ("C2 1 0.33000 0.17000 0.22000", False),
        "identity_08": ("C2 1 0.39000 0.17000 0.22000", False),
        "inversion_08": ("C2 1 0.77000 0.83000 0.78000", False),
        "different_parts": ("C2 1 0.39000 0.17000 0.22000", True),
    }
    for name, (line, parts) in cases.items():
        directory = Path("out/warnings/contact_" + name).resolve()
        directory.mkdir(parents=True, exist_ok=True)
        text = source.replace(old, line)
        if parts:
            text = text.replace("C1 1 ", "PART 1\nC1 1 ")
            text = text.replace("C2 1 ", "PART 2\nC2 1 ")
            text = text.replace("C3 1 ", "PART 0\nC3 1 ")
        (directory / "t.ins").write_text(text)
        (directory / "t.hkl").write_bytes((base / "t.hkl").read_bytes())
        proc = shelxl.run(directory, "t", flags=("-t1",), mem="2g")
        (directory / "stdout.txt").write_text(proc.stdout)
        listing = (directory / "t.lst").read_text(encoding="latin-1")
        print(name, proc.returncode)
        for entry in listing.splitlines():
            if entry.startswith(" **"):
                print(entry)


if __name__ == "__main__":
    main()
