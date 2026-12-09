"""The oldest glibc that a folder of ELF files runs on.

    python scripts/dev/glibc_floor.py FOLDER [--summary] [--top N]

Reads every ELF file under FOLDER (the executable and the shared libraries of a PyInstaller
folder) and takes the `GLIBC_x.y[.z]` version names in it, which a dynamic ELF file keeps in its
version-needed table for each glibc function it uses.  The highest of them is the glibc that the
folder needs.  No tool but this python is used (no objdump); the strings are read as bytes, so a
file that only mentions such a name in a message would count (none does in these folders;
`objdump -p FILE` lists the same names under "Version References", which the CI log of
.github/workflows/build.yml also shows for the file that asks for the highest one).

Without --summary the files that ask for the highest versions are listed (--top N, default 10).
With --summary only the highest version is printed (for example `2.17`).
"""

from __future__ import annotations

import argparse
import os
import re
import sys

NAME = re.compile(rb"GLIBC_(\d+(?:\.\d+)+)")


def version_key(text):
    return tuple(int(part) for part in text.split("."))


def scan(folder):
    """{path: highest GLIBC version name in the file} for the ELF files under `folder`."""
    found = {}
    for root, _, names in os.walk(folder):
        for name in names:
            path = os.path.join(root, name)
            if os.path.islink(path):
                continue
            with open(path, "rb") as handle:
                if handle.read(4) != b"\x7fELF":
                    continue
                handle.seek(0)
                data = handle.read()
            versions = {m.decode() for m in NAME.findall(data)}
            if versions:
                found[path] = max(versions, key=version_key)
    return found


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("folder")
    parser.add_argument("--summary", action="store_true", help="print only the highest version")
    parser.add_argument("--top", type=int, default=10)
    args = parser.parse_args(argv)
    found = scan(args.folder)
    if not found:
        print("no ELF file with GLIBC versions under %s" % args.folder, file=sys.stderr)
        return 1
    ranked = sorted(found.items(), key=lambda item: (version_key(item[1]), item[0]), reverse=True)
    if args.summary:
        print(ranked[0][1])
        return 0
    print("%d ELF files with GLIBC versions; the highest version each asks for:" % len(found))
    for path, version in ranked[:args.top]:
        print("  GLIBC_%-6s %s" % (version, os.path.relpath(path, args.folder)))
    print("glibc needed: %s" % ranked[0][1])
    return 0


if __name__ == "__main__":
    sys.exit(main())
