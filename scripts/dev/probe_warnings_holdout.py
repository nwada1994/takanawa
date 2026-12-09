"""Record warning lines for the four preselected independent COD inputs."""

from pathlib import Path
import io
import sys

from takanawa import job
from takanawa.dev import cifref, shelxl


def selected(text):
    terms = ("may be split", "NON POSITIVE DEFINITE", "correction may be required",
             "unusual EXTI or SWAT", "appear excessive")
    return [line for line in text.splitlines() if any(term in line for term in terms)]


def main():
    for cod in sys.argv[1:] or ("2020017", "2023137", "2020001", "2023221"):
        source = Path("tests/data/cod/stage4/%s.cif" % cod)
        if not source.exists():
            source = Path("tests/data/cod/%s.cif" % cod)
        deposit = cifref.read_deposit(source)
        ins = shelxl.edited(deposit.res_text, drop={"ACTA"}, ls_cycles=0)
        root = Path("out/warnings/holdout_" + cod).resolve()
        for program in ("shelxl", "takanawa"):
            path = root / program
            path.mkdir(parents=True, exist_ok=True)
            (path / "t.ins").write_text(ins, encoding="latin-1")
            (path / "t.hkl").write_text(deposit.hkl_text, encoding="latin-1")
            if program == "shelxl":
                proc = shelxl.run(path, "t", flags=("-t1",), mem="2g")
                stdout = proc.stdout
            else:
                stream = io.StringIO()
                job.run(str(path / "t"), stream=stream)
                stdout = stream.getvalue()
            (path / "stdout.txt").write_text(stdout, encoding="utf-8")
            listing = (path / "t.lst").read_text(encoding="latin-1")
            print(cod, program, "stdout", selected(stdout))
            print(cod, program, "listing", selected(listing))
            print(cod, program, "finished", "for all data" in listing)


if __name__ == "__main__":
    main()
