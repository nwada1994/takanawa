"""Write licenses/THIRD_PARTY_LICENSES.txt into a takanawa executable folder.

    python packaging/third_party_licenses.py FOLDER WORKPATH

FOLDER is the executable folder (bin/takanawa_<platform>) and WORKPATH the PyInstaller
work folder of the same build (out/pyinstaller/takanawa), which holds COLLECT-00.toc and
PYZ-00.toc. The python that runs this must be the one that built the folder: its
sys.prefix is the conda environment whose packages are listed.

Every part of the folder except takanawa itself is listed once: the files that COLLECT
puts in the folder (shared libraries, DLLs, extension modules, data files), the modules
inside the executable (PYZ), the PyInstaller bootloader and the Python interpreter.
Each part is listed under the conda-forge package it came from, with the license that
the package states and the license texts. The texts are the package's info/licenses and
share/licenses, and always also the license files among its installed files: a package
carries the texts of the parts it vendors (numpy's lapack_lite and pocketfft, scipy's
qhull and fft, setuptools' _vendor). When a package has no text at all, the text is taken
from packaging/licenses/common/ (PACKAGE_TEXTS below).

The script fails, and no THIRD_PARTY_LICENSES.txt is written, when a part has no license
text, when a part of the folder is owned by no package, when a file of the folder that is
outside the environment is not a binary or is owned by more than one package by its name,
and when a module of the executable is outside the environment (takanawa's own src/ and
packaging/ excepted). So no folder is made without its licenses.
"""

from __future__ import annotations

import argparse
import ast
import hashlib
import json
import os
import re
import sys
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
COMMON = ROOT / "packaging" / "licenses" / "common"

# A part that is one library of a package, with a license that the package does not
# state in its text: (file name prefix, part name, license, file in the folder's licenses/
# that has the text, note). libquadmath is in the conda package libgcc, which carries
# the GCC Runtime Library Exception but no LGPL text (packaging/licenses/README.md).
LIBRARY_PARTS = [
    ("libquadmath", "libquadmath", "LGPL-2.1-only", "COPYING.LIB",
     "the GCC runtime library libquadmath; the package it comes from (libgcc) carries no LGPL text"),
]

# A package that carries no license text: the text is a file of packaging/licenses/common/
# (copied from the source named in the note).
PACKAGE_TEXTS = {
    "libsqlite": ("sqlite-public-domain.txt",
                  "SQLite copyright page, https://www.sqlite.org/copyright.html, section "
                  "'SQLite Is Public Domain' (the package states the license as 'blessing')"),
}

# Packages that the spec excludes (packaging/takanawa.spec); none of their files may be in the folder.
EXCLUDED_PACKAGES = ("certifi",)
EXCLUDED_FILES = ("cacert.pem",)

PYTHON_PACKAGE = "python"
BOOTLOADER_PACKAGE = "pyinstaller"

DOCUMENT_SUFFIXES = (".docx", ".doc", ".rtf", ".pdf", ".odt")

LICENSE_NAME = re.compile(r"^(LICEN[CS]E|COPYING|NOTICE|OFL|RUNTIME\.LIBRARY)", re.IGNORECASE)
LICENSE_SUFFIXES = ("", ".txt", ".md", ".rst")


def key(path: str) -> str:
    """A path as a key: forward slashes, and case-folded on Windows."""
    text = path.replace("\\", "/")
    return text.lower() if os.name == "nt" else text


def is_license_file(rel: str) -> bool:
    """A file of an installed package that holds a license text: under share/licenses; any
    file under licenses/ of a dist-info; or a LICENSE, COPYING, NOTICE or OFL file in plain
    text (not a .py module such as license.py)."""
    parts = rel.split("/")
    if "share" in parts[:-1] and "licenses" in parts[:-1]:
        return True
    if any(p.endswith(".dist-info") for p in parts[:-1]) and "licenses" in parts[:-1]:
        return True
    name = parts[-1]
    return bool(LICENSE_NAME.match(name)) and os.path.splitext(name)[1].lower() in LICENSE_SUFFIXES


class Index:
    """The packages of the environment: their files, and their directories."""

    def __init__(self, prefix: Path):
        self.prefix = prefix
        self.prefixes = {Path(os.path.abspath(prefix)), Path(os.path.realpath(prefix))}
        self.packages = {}
        self.owners = defaultdict(set)   # key(relative file) -> package names
        self.dirs = defaultdict(set)     # key(relative directory) -> package names
        self.names = defaultdict(set)    # key(base name) -> package names
        for meta in sorted((prefix / "conda-meta").glob("*.json")):
            data = json.loads(meta.read_text(encoding="utf-8"))
            name = data["name"]
            self.packages[name] = {
                "name": name,
                "version": data["version"],
                "build": data.get("build", ""),
                "license": data.get("license") or "?",
                "dir": data.get("extracted_package_dir", ""),
                "files": list(data.get("files", [])),
            }
            for rel in data.get("files", []):
                rel = rel.replace("\\", "/")
                self.owners[key(rel)].add(name)
                self.names[key(rel.rpartition("/")[2])].add(name)
                parent = rel.rpartition("/")[0]
                while parent:
                    self.dirs[key(parent)].add(name)
                    parent = parent.rpartition("/")[0]
        py = "%d.%d" % sys.version_info[:2]
        self.stdlib_dirs = ("lib/python%s" % py, "Lib")
        self.module_roots = ("lib/python%s/site-packages" % py, "lib/python%s" % py,
                             "Lib/site-packages", "Lib")

    def relative(self, path: str):
        """The path relative to the environment (posix), or None when it is outside."""
        for prefix in self.prefixes:
            try:
                return Path(os.path.abspath(path)).relative_to(prefix).as_posix()
            except ValueError:
                pass
        return None

    def owners_of_file(self, path: str):
        """The packages that own a file of the environment, by its place in the environment
        (None for a file outside it)."""
        rel = self.relative(path)
        if rel is None:
            return None
        names = self.owners.get(key(rel))
        return sorted(names) if names else None

    def owners_by_name(self, path: str):
        """For a binary outside the environment (a DLL that the build took from the system
        folder): the packages that have a file of the same name. The caller fails unless
        there is exactly one."""
        names = self.names.get(key(os.path.basename(path)))
        return sorted(names) if names else None

    def owners_of_module(self, module: str):
        """Owner of a namespace package (a module without a file of its own)."""
        rel = module.replace(".", "/")
        for root in self.module_roots:
            names = self.dirs.get(key(root + "/" + rel))
            if names:
                return sorted(names)
        return None

    def stdlib_owner(self):
        for root in self.stdlib_dirs:
            names = self.owners.get(key(root + "/os.py"))
            if names:
                return sorted(names)
        return None


def is_under(path: str, folder: Path) -> bool:
    return Path(os.path.abspath(path)).is_relative_to(os.path.abspath(folder))


def project_code(path: str) -> bool:
    """takanawa's own code (src/, packaging/), which is not a third-party part."""
    return any(is_under(path, ROOT / d) for d in ("src", "packaging"))


def read_toc(path: Path):
    return ast.literal_eval(path.read_text(encoding="utf-8"))


def text_of(data: bytes) -> str:
    return data.decode("utf-8", errors="replace").replace("\r\n", "\n")


def is_plain_text(path: Path, data: bytes) -> bool:
    """Not a document format: conda-forge's vc14_runtime carries LICENSE.DOCX and LICENSE.RTF
    beside LICENSE.TXT, and the plain text is the one to copy."""
    return path.suffix.lower() not in DOCUMENT_SUFFIXES and b"\0" not in data


def package_texts(pkg: dict, index: Index):
    """[(label, text)] of a package: its own license files (info/licenses, share/licenses), and
    always the license files among its installed files (the texts of the parts it vendors);
    when it has none, packaging/licenses/common. Empty when none is found. The same text is
    written once by main()."""
    texts = []
    base = Path(pkg["dir"]) if pkg["dir"] else None
    if base is not None and base.is_dir():
        for sub in ("info/licenses", "share/licenses"):
            folder = base / sub
            if folder.is_dir():
                for path in sorted(p for p in folder.rglob("*") if p.is_file()):
                    data = path.read_bytes()
                    if is_plain_text(path, data):
                        texts.append((path.relative_to(base).as_posix(), text_of(data)))
    for rel in pkg["files"]:
        path = index.prefix / rel
        if is_license_file(rel) and path.is_file():
            data = path.read_bytes()
            if is_plain_text(path, data):
                texts.append(("installed " + rel, text_of(data)))
    if not texts and pkg["name"] in PACKAGE_TEXTS:
        name, note = PACKAGE_TEXTS[pkg["name"]]
        path = COMMON / name
        texts.append(("packaging/licenses/common/%s (%s)" % (name, note), text_of(path.read_bytes())))
    return texts


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("folder", help="the executable folder, e.g. bin/takanawa_linux_x86_64")
    parser.add_argument("workpath", help="the PyInstaller work folder, e.g. out/pyinstaller/takanawa")
    args = parser.parse_args(argv)
    folder, work = Path(args.folder), Path(args.workpath)
    index = Index(Path(sys.prefix))
    problems = []
    # part key -> {"name", "version", "build", "license", "packages", "members", "texts"}
    parts = {}

    def part_for_package(name):
        if name not in parts:
            pkg = index.packages[name]
            parts[name] = {"name": name, "version": pkg["version"], "build": pkg["build"],
                           "license": pkg["license"], "packages": [name], "members": [],
                           "texts": None, "pkg": pkg}
        return parts[name]

    def library_part(file_name):
        for prefix, name, license_, text_file, note in LIBRARY_PARTS:
            if file_name.lower().startswith(prefix):
                return name, license_, text_file, note
        return None

    # 1. the files of the folder (COLLECT)
    collect = read_toc(work / "COLLECT-00.toc")[0]
    by_name = []   # binaries whose source is outside the environment: matched by their name
    excluded = {key(name) for name in EXCLUDED_FILES}
    for dest, src, typ in collect:
        if typ in ("SYMLINK", "EXECUTABLE"):
            continue                      # links; takanawa itself
        if key(os.path.basename(dest)) in excluded:
            problems.append("excluded file in the folder: %s" % dest)
        if project_code(src):
            continue
        if is_under(src, work):           # made by PyInstaller from the standard library
            owners = index.stdlib_owner()
        elif index.relative(src) is None:
            # outside the environment (a DLL that the build took from the system folder): only a
            # binary is matched, by its name, and only when exactly one package has that name
            if typ != "BINARY":
                problems.append("%s is outside the environment and is not a binary (%s)" % (dest, src))
                continue
            owners = index.owners_by_name(src)
            if owners and len(owners) > 1:
                problems.append("%s (%s) is outside the environment and %d packages have a file of that "
                                "name: %s" % (dest, src, len(owners), ", ".join(owners)))
                continue
            if owners:
                by_name.append(dest)
        else:
            owners = index.owners_of_file(src)
        if not owners:
            problems.append("no package owns %s (%s)" % (dest, src))
            continue
        library = library_part(os.path.basename(dest))
        for owner in owners:
            if library:
                name, license_, text_file, note = library
                part = parts.setdefault("library:" + name, {
                    "name": name, "version": index.packages[owner]["version"],
                    "build": index.packages[owner]["build"], "license": license_,
                    "packages": [owner], "members": [], "texts": None,
                    "library": (text_file, note)})
                if owner not in part["packages"]:
                    part["packages"].append(owner)
                part["members"].append(dest)
            else:
                part_for_package(owner)["members"].append(dest)

    # 2. the modules inside the executable (PYZ)
    pyz = read_toc(work / "PYZ-00.toc")[1]
    for module, src, typ in pyz:
        if src != "-" and project_code(src):
            continue
        if src == "-":
            owners = index.owners_of_module(module)
        elif index.relative(src) is None:
            problems.append("module %s is outside the environment (%s)" % (module, src))
            continue
        else:
            owners = index.owners_of_file(src)
        if not owners:
            problems.append("no package owns the module %s (%s)" % (module, src))
            continue
        for owner in owners:
            part_for_package(owner)["members"].append("module " + module)

    # 3. the Python interpreter and its standard library, and the PyInstaller bootloader
    for name in (PYTHON_PACKAGE, BOOTLOADER_PACKAGE):
        if name in index.packages:
            part_for_package(name)["members"].append(
                "the Python interpreter and standard library" if name == PYTHON_PACKAGE
                else "the bootloader of the takanawa executable")
        else:
            problems.append("package %s not in the environment" % name)

    for name in EXCLUDED_PACKAGES:
        if name in parts:
            problems.append("excluded package %s is in the folder" % name)

    # 4. the license texts of each part
    for part in parts.values():
        if "pkg" in part:
            texts = package_texts(part["pkg"], index)
        else:
            text_file, note = part["library"]
            path = folder / "licenses" / text_file
            texts = [("licenses/%s (%s)" % (text_file, note), text_of(path.read_bytes()))] \
                if path.is_file() else []
        if not texts:
            problems.append("no license text for %s %s (%s)" % (
                part["name"], part["version"], ", ".join(part["packages"])))
        part["texts"] = texts

    if by_name:
        print("third_party_licenses.py: %d file(s) taken from outside the environment, owned by name: %s"
              % (len(by_name), ", ".join(sorted(by_name))), file=sys.stderr)

    if problems:
        for line in problems:
            print("third_party_licenses.py: " + line, file=sys.stderr)
        print("third_party_licenses.py: %d problem(s); no THIRD_PARTY_LICENSES.txt written"
              % len(problems), file=sys.stderr)
        return 1

    # 5. write the file: each distinct text once, at its first part
    shown = {}
    lines = [
        "THIRD-PARTY LICENSES of the takanawa executable folder %s" % folder.name,
        "",
        "This file lists the parts of this folder other than takanawa itself: each part, the",
        "conda-forge package (or the PyInstaller and Python packages) it came from, the license",
        "that package states, and the license text. It is written at build time by",
        "packaging/third_party_licenses.py from the environment the folder was built from.",
        "takanawa itself (the executable's own modules, src/takanawa) is not listed.",
        "The license texts are copied unchanged from the packages (LF line endings), except three",
        "kinds that are named where they are used: a text labelled packaging/licenses/common/ is from",
        "the source that its label names (libsqlite's text is from sqlite.org, not from the package);",
        "a text labelled licenses/COPYING.LIB is the LGPL-2.1 text of the libiconv package, used for",
        "libquadmath (the libgcc package has no LGPL text); a text labelled 'installed' is a license file",
        "among the installed files of its package.",
        "",
        "Parts: %d (from %d packages)" % (len(parts), len({p for v in parts.values() for p in v["packages"]})),
        "",
    ]
    for number, part in enumerate(sorted(parts.values(), key=lambda v: v["name"].lower()), 1):
        members = sorted(set(part["members"]))
        examples = ", ".join(members[:5]) + (" ... (%d)" % len(members) if len(members) > 5 else "")
        lines += [
            "=" * 72,
            "Part %d: %s %s (conda build %s)" % (number, part["name"], part["version"], part["build"]),
            "License stated by the package: %s" % part["license"],
            "Packages: %s" % ", ".join(part["packages"]),
            "In this folder (%d): %s" % (len(members), examples),
        ]
        for label, text in part["texts"]:
            digest = hashlib.sha256(text.encode("utf-8")).hexdigest()
            if digest in shown:
                lines.append("License text: %s (the same text as text %d, shown above)" % (label, shown[digest]))
                continue
            shown[digest] = len(shown) + 1
            lines += ["License text %d: %s" % (shown[digest], label), "-" * 72,
                      text.rstrip("\n"), "-" * 72]
        lines.append("")
    lines += ["=" * 72, "Distinct license texts: %d" % len(shown), ""]
    output = folder / "licenses" / "THIRD_PARTY_LICENSES.txt"
    output.parent.mkdir(parents=True, exist_ok=True)
    if output.exists():
        output.unlink()
    output.write_text("\n".join(lines), encoding="utf-8", newline="\n")
    print("wrote %s: %d parts, %d distinct license texts" % (output, len(parts), len(shown)))
    return 0


if __name__ == "__main__":
    sys.exit(main())
