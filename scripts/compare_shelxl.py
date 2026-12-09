"""Refine with shelxl and with takanawa and compare (development tool, spec §2).

    env/bin/python scripts/compare_shelxl.py tests/data/cod/2243923.cif --cycles 10
    env/bin/python scripts/compare_shelxl.py path/to/name [--cycles 10] [--drop-restraints]

A CIF gives its embedded .res/.hkl; a name gives name.ins (or name.res) and
name.hkl.  Work files go to --workdir (default out/compare/<name>).
"""

import argparse
import sys
from pathlib import Path

from takanawa.dev import cifref, compare, shelxl

RESTRAINTS = {"DFIX", "DANG", "SADI", "SAME", "FLAT", "CHIV", "DELU", "SIMU", "RIGU",
              "ISOR", "SUMP", "DEFS", "BUMP", "XNPD", "NCSY"}


def inputs(path):
    path = Path(path)
    if path.suffix.lower() == ".cif":
        d = cifref.read_deposit(path)
        return d.name, d.res_text, d.hkl_text
    # names may contain dots: add suffixes to the string, as shelxl does
    stem = str(path)
    if stem.lower().endswith((".ins", ".res")):
        stem = stem[:-4]
    ins = Path(stem + ".ins")
    if not ins.exists():
        ins = Path(stem + ".res")
    return (Path(stem).name, ins.read_text(encoding="latin-1"),
            Path(stem + ".hkl").read_text(encoding="latin-1"))


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("input", help="a SHELXL CIF, or a name (name.ins + name.hkl)")
    parser.add_argument("--cycles", type=int, help="L.S. n for both (default: as in the file)")
    parser.add_argument("--drop-restraints", action="store_true",
                        help="remove the restraints (%s)" % " ".join(sorted(RESTRAINTS)))
    parser.add_argument("--workdir")
    parser.add_argument("--mem", default=None, help="SHELXL_MEM for the shelxl launcher")
    parser.add_argument("--all", action="store_true", help="show every compared row")
    parser.add_argument("--report", help="also write the table to this file")
    args = parser.parse_args(argv)
    if shelxl.find() is None:
        print("shelxl not found", file=sys.stderr)
        return 1
    name, ins, hkl = inputs(args.input)
    drop = {"ACTA"} | (RESTRAINTS if args.drop_restraints else set())
    ins = shelxl.edited(ins, drop=drop, ls_cycles=args.cycles)
    workdir = Path(args.workdir or Path("out/compare") / name)
    c = compare.compare(ins, hkl, workdir, name=name, mem=args.mem)
    text = compare.format_comparison(c, all_rows=args.all)
    print(text)
    if args.report:
        Path(args.report).parent.mkdir(parents=True, exist_ok=True)
        Path(args.report).write_text(text)
    return 0 if not c.failures else 2


if __name__ == "__main__":
    sys.exit(main())
