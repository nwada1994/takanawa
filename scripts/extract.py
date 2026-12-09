"""Write the .res/.hkl embedded in SHELXL CIFs (development tool).

    env/bin/python scripts/extract.py tests/data/X.cif [-o dir]
"""

import argparse
import sys
from pathlib import Path

from takanawa.dev import cifref


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("cif", nargs="+")
    parser.add_argument("-o", "--output", help="directory (default: next to the CIF)")
    args = parser.parse_args(argv)
    for path in args.cif:
        for deposit in cifref.read_deposits(path):
            out = Path(args.output or Path(path).parent)
            out.mkdir(parents=True, exist_ok=True)
            for suffix, text in ((".res", deposit.res_text),
                                 (".hkl", deposit.hkl_text),
                                 (".fab", deposit.fab_text)):
                if text is None:
                    continue
                target = out / (deposit.name + suffix)
                target.write_text(text, encoding="latin-1")
                print(target)
    return 0


if __name__ == "__main__":
    sys.exit(main())
