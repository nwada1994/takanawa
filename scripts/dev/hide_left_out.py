"""Move the libraries that packaging/left_out.py leaves out of the folder out of a conda environment, so that what runs from that
environment (the unit tests) runs without them, as the executable does (for .github/workflows/build.yml on Windows, and by hand).

    python scripts/dev/hide_left_out.py [--prefix ENV] [--system win32|linux|darwin] [--dry-run] DIR

Every shared library (.dll, .pyd, .so, .dylib) under ENV (default: sys.prefix) with a name that is left out for the system is moved
into DIR, which is made, and listed.
A file that something in the environment still asks for then fails at its import or its first call, which names a use of the
library that the executable's own runs may not reach (Intel MKL opens its parts by name, so a part that is left out and is used
stops with "Intel MKL FATAL ERROR").  Files are moved, not copied: do not run it in an environment that is to be kept.
"""

from __future__ import annotations

import argparse
import os
import re
import shutil
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "packaging"))
import left_out  # noqa: E402

LIBRARY = re.compile(r"\.(so(\.[0-9.]+)?|dylib|dll|pyd)$", re.IGNORECASE)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("folder", metavar="DIR")
    parser.add_argument("--prefix", default=sys.prefix)
    parser.add_argument("--system", default=sys.platform)
    parser.add_argument("--dry-run", action="store_true")
    args = parser.parse_args(argv)
    prefix, target = Path(args.prefix), Path(args.folder)
    moved = 0
    for root, folders, files in os.walk(prefix):
        folders[:] = [f for f in folders if f != "pkgs"]
        for name in sorted(files):
            path = Path(root) / name
            if LIBRARY.search(name) and left_out.is_left_out(name, args.system) and not path.is_symlink():
                print("%s %s (%.1f MB)" % ("would move" if args.dry_run else "moving", path.relative_to(prefix),
                                           path.stat().st_size / 1e6))
                if not args.dry_run:
                    target.mkdir(parents=True, exist_ok=True)
                    shutil.move(str(path), str(target / ("%d_%s" % (moved, name))))
                moved += 1
    print("%d files %s" % (moved, "found" if args.dry_run else "moved to %s" % target))
    return 0 if moved else 1


if __name__ == "__main__":
    sys.exit(main())
