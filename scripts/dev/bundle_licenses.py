"""List the libraries inside a PyInstaller folder with the conda package and the license of each.

    python scripts/dev/bundle_licenses.py FOLDER [--prefix ENV] [--markdown FILE]

For each binary file under FOLDER (shared libraries, DLLs, Python extension modules, executables) the
file of the same name that a conda package of the environment ENV (default: this python's prefix) lists
in `conda-meta/*.json` is looked up; the table gives, per package, its version, the `license` that the
package states, and the files of it that are in the folder.  Files that no package has, or that more
than one package has, are listed apart (a library that PyInstaller took from the system, for one).

The license is what the conda package says (conda-forge's recipe: an SPDX name or a text); a package
that bundles another library (a static Boost, an OpenMP runtime) is under its own file in
`share/licenses/` or `info/licenses/` of the package, which this does not read.
"""

from __future__ import annotations

import argparse
import json
import os
import re
import sys
from collections import defaultdict
from pathlib import Path

BINARY = re.compile(r"\.(so(\.[\d.]+)?|dylib|dll|pyd|exe)$|\.so\.", re.IGNORECASE)


def packages_by_file(prefix):
    """{base name: [(package, version, license)]} over the files that the packages of `prefix` list."""
    table = defaultdict(list)
    for meta in sorted(Path(prefix, "conda-meta").glob("*.json")):
        data = json.loads(meta.read_text(encoding="utf-8"))
        entry = (data["name"], data["version"], data.get("license") or "?")
        for relative in data.get("files", []):
            base = os.path.basename(relative)
            if BINARY.search(base) and entry not in table[base]:
                table[base].append(entry)
    return table


def bundled_binaries(folder):
    for root, _, names in os.walk(folder):
        for name in names:
            path = Path(root, name)
            if BINARY.search(name) and not path.is_symlink():
                yield path


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("folder")
    parser.add_argument("--prefix", default=sys.prefix)
    parser.add_argument("--markdown", help="write the table to this file as well")
    args = parser.parse_args(argv)
    table = packages_by_file(args.prefix)
    by_package = defaultdict(list)
    unknown, ambiguous = [], []
    for path in sorted(bundled_binaries(args.folder)):
        owners = table.get(path.name, [])
        shown = str(path.relative_to(args.folder))
        if not owners:
            unknown.append(shown)
        elif len(owners) > 1:
            ambiguous.append((shown, owners))
        else:
            by_package[owners[0]].append(path.name)
    lines = ["| package | version | license | files in the folder |", "|---|---|---|---|"]
    full = list(lines)
    for (name, version, license_), files in sorted(by_package.items()):
        listed = ", ".join(files[:4]) + (" ... (%d)" % len(files) if len(files) > 4 else "")
        row = "| %s | %s | %s | %s |"
        lines.append(row % (name, version, license_.replace("|", "/"), listed))
        full.append(row % (name, version, license_.replace("|", "/"), ", ".join(files)))
    count = sum(len(v) for v in by_package.values())
    tail = ["", "%d binary files from %d packages" % (count, len(by_package)),
            "licenses stated: " + "; ".join(sorted({k[2] for k in by_package}))]
    lines.extend(tail)
    full.extend(tail)
    rest = []
    if ambiguous:
        rest.append("")
        rest.append("files that more than one package lists:")
        rest.extend("  %s: %s" % (shown, ", ".join("%s %s (%s)" % o for o in owners)) for shown, owners in ambiguous)
    if unknown:
        rest.append("")
        rest.append("files that no package of the environment lists (%d):" % len(unknown))
        rest.extend("  " + shown for shown in unknown)
    print("\n".join(lines + rest))
    if args.markdown:
        Path(args.markdown).parent.mkdir(parents=True, exist_ok=True)
        Path(args.markdown).write_text("\n".join(full + rest) + "\n", encoding="utf-8")
    return 0


if __name__ == "__main__":
    sys.exit(main())
