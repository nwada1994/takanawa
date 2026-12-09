"""Pack the complete corresponding source of the LGPL libraries in an executable folder.

    python scripts/dev/lgpl_sources.py FOLDER --platform P --version V --output FILE.tar.gz
        [--prefix ENV] [--work DIR] [--expect libgcc,libiconv | --expect none]

FOLDER is a PyInstaller folder of takanawa (bin/takanawa_<platform>), ENV the conda environment
that built it (default: this python's prefix; its `conda-meta/*.json` say which package owns which
file).  The libraries under the GNU Lesser General Public License that the folder has are found
by name (LGPL_PARTS: libquadmath, which is in the conda package libgcc, and libiconv), each file is
tied to exactly one conda package, and for that package (the very file that the environment
installed: its sha256 is checked against `conda-meta`)

  - the recipe is taken from the package itself (`info/recipe/`: the rendered meta.yaml with the
    source URLs and sha256, the patches, and the build scripts),
  - the upstream source archives that the recipe names are downloaded, and each is checked against
    the sha256 of the recipe,
  - and the patches that the recipe lists must be in the recipe.

All of it goes into FILE.tar.gz with a README.txt that says which library file came from which
package, version and build, and the URL and sha256 of every source.  Nothing is guessed: when a
library file has no single owner, the package has no recipe, a source has no sha256, a patch is
missing, or no URL gives a file with the sha256 of the recipe, the script stops with an error and
writes nothing.  It also stops when a package that the folder uses has `LGPL` in the license that
conda states and is not one of those handled here (LGPL_NOT_IN_FOLDER names the packages that state
LGPL for parts that are not in the folder), and, with --expect, when the packages found are not the
ones that the NOTICE.txt of that platform names (packaging/licenses/<platform>/NOTICE.txt).
With --expect none the folder must have no LGPL library, and no file is written.

The python needs to read .conda packages (zstd in tarfile: Python 3.14) and PyYAML (cctbx-base has it).
"""

from __future__ import annotations

import argparse
import hashlib
import io
import json
import os
import posixpath
import re
import shutil
import sys
import tarfile
import time
import urllib.parse
import urllib.request
import zipfile
from pathlib import Path

# The LGPL parts of a takanawa folder: (name, regular expression for the file name, conda package that
# has the file, the license as takanawa's NOTICE.txt gives it).  libquadmath is a library of GCC; the
# conda package libgcc carries it (with the GCC Runtime Library Exception for the other parts), and the
# license that the package states does not say LGPL (packaging/licenses/README.md).
LGPL_PARTS = [
    ("libquadmath", re.compile(r"^libquadmath(\.|$)", re.IGNORECASE), "libgcc", "LGPL-2.1"),
    ("libiconv", re.compile(r"^(lib)?(iconv|charset)(\.|$)", re.IGNORECASE), "libiconv", "LGPL-2.1"),
]

# Packages that state LGPL among their licenses but whose LGPL parts are not in the folder
# (cctbx-base states the licenses of everything it ships: ANN, CMA-ES, CCP4's MTZ library and wx;
# packaging/takanawa.spec excludes them, and docs/findings/ci-build.md, section 7, checked it).
LGPL_NOT_IN_FOLDER = ("cctbx-base",)

BINARY = re.compile(r"\.(so(\.[\d.]+)?|dylib|dll|pyd|exe)$|\.so\.", re.IGNORECASE)
USER_AGENT = "takanawa-release-build (+https://github.com/nwada1994/takanawa)"


class Stop(Exception):
    """A source cannot be identified with certainty (or a download failed): nothing is written."""


def sha256_of(path):
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def md5_of(path):
    digest = hashlib.md5(usedforsecurity=False)
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


# ---- which conda package owns which file -------------------------------------------------------

def load_records(prefix):
    """The `conda-meta/*.json` records of the environment, by package name."""
    records = {}
    for meta in sorted(Path(prefix, "conda-meta").glob("*.json")):
        data = json.loads(meta.read_text(encoding="utf-8"))
        records[data["name"]] = data
    if not records:
        raise Stop("no conda-meta/*.json under %s" % prefix)
    return records


def owners_by_name(records):
    """{lower-case base name: [package names]} over the files that the packages list."""
    table = {}
    for name, data in records.items():
        for relative in data.get("files", []):
            base = posixpath.basename(relative.replace("\\", "/")).lower()
            if BINARY.search(base):
                owners = table.setdefault(base, [])
                if name not in owners:
                    owners.append(name)
    return table


def folder_binaries(folder):
    """[(path relative to the folder with /, base name)] of the binary files and links under `folder`."""
    found = []
    for root, _, names in os.walk(folder):
        for name in names:
            if BINARY.search(name):
                relative = Path(root, name).relative_to(folder).as_posix()
                found.append((relative, name))
    return sorted(found)


def find_lgpl_parts(folder, records):
    """{package name: {part name: [file relative to the folder]}} for the LGPL libraries of the folder.

    Raises Stop when a library file has no single owner or the owner is not the package that the part
    belongs to, or when a package with LGPL in its license is neither handled nor listed as not in the folder.
    """
    owners = owners_by_name(records)
    files = folder_binaries(folder)
    found = {}
    for relative, base in files:
        for part, pattern, package, _ in LGPL_PARTS:
            if not pattern.search(base):
                continue
            who = owners.get(base.lower(), [])
            if who != [package]:
                raise Stop("%s (%s) is not owned by exactly the conda package %s: its owners are %s"
                           % (relative, part, package, who or "none"))
            found.setdefault(package, {}).setdefault(part, []).append(relative)
    handled = {package for _, _, package, _ in LGPL_PARTS}
    unlisted = {}
    for relative, base in files:
        for package in owners.get(base.lower(), []):
            license_ = records[package].get("license") or ""
            if "LGPL" in license_.upper() and package not in handled and package not in LGPL_NOT_IN_FOLDER:
                unlisted.setdefault(package, []).append(relative)
    if unlisted:
        raise Stop("packages with LGPL in their license that this script does not handle: %s; "
                   "a person has to decide" % "; ".join(
                       "%s (%s) has %s" % (package, records[package].get("license"), ", ".join(sorted(items)[:3]))
                       for package, items in sorted(unlisted.items())))
    return found


# ---- the package, its recipe, the sources ----------------------------------------------------------

def open_url(url, timeout=120):
    request = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
    return urllib.request.urlopen(request, timeout=timeout)


def download(url, destination, attempts=3):
    """Download `url` to `destination` (a .part file is renamed when complete); returns the sha256."""
    last = None
    for attempt in range(attempts):
        if attempt:
            time.sleep(5 * 3 ** (attempt - 1))
        try:
            digest = hashlib.sha256()
            part = Path(str(destination) + ".part")
            with open_url(url) as response, open(part, "wb") as out:
                for block in iter(lambda: response.read(1 << 20), b""):
                    digest.update(block)
                    out.write(block)
            os.replace(part, destination)
            return digest.hexdigest()
        except (OSError, ValueError) as error:    # URLError and HTTPError are OSError
            last = error
            print("  download of %s failed (%s)" % (url, error), flush=True)
    raise Stop("cannot download %s: %s" % (url, last))


def candidate_urls(urls):
    """The URLs to try for one source: those of the recipe, with https for http and GNU's mirror redirector
    for ftp.gnu.org (the sha256 of the recipe decides whether a file is the source)."""
    out = []
    for url in urls:
        out.append(url)
        parts = urllib.parse.urlsplit(url)
        if parts.scheme == "http":
            out.append(urllib.parse.urlunsplit(("https",) + tuple(parts[1:])))
        if parts.netloc == "ftp.gnu.org":
            tail = re.sub(r"^/(pub/)?gnu/", "", parts.path)
            if tail != parts.path:
                out.append("https://ftpmirror.gnu.org/" + tail)
    seen = []
    for url in out:
        if url not in seen:
            seen.append(url)
    return seen


def fetch_package(record, work):
    """The path of the package file that the environment installed, checked against `conda-meta`."""
    expected = record.get("sha256")
    path = record.get("package_tarball_full_path")
    if not (path and os.path.isfile(path)):
        name = record.get("fn") or posixpath.basename(record["url"])
        path = Path(work) / "packages" / name
        path.parent.mkdir(parents=True, exist_ok=True)
        if not path.is_file():
            print("  downloading the package %s" % record["url"], flush=True)
            download(record["url"], path)
    if expected:
        got = sha256_of(path)
        if got != expected:
            raise Stop("the package file %s has sha256 %s, but conda-meta says %s" % (path, got, expected))
    elif record.get("md5"):
        got = md5_of(path)
        if got != record["md5"]:
            raise Stop("the package file %s has md5 %s, but conda-meta says %s" % (path, got, record["md5"]))
    else:
        raise Stop("conda-meta has no sha256 or md5 for %s: the package cannot be checked" % record["name"])
    return Path(path)


def extract_info(package, destination):
    """Extract info/recipe/, info/about.json and info/index.json of a .conda or .tar.bz2 package."""
    wanted = ("info/recipe/", "info/about.json", "info/index.json")

    def extract(archive):
        for member in archive:
            if member.name.startswith(wanted) or member.name in wanted:
                archive.extract(member, destination, filter="data")

    name = str(package)
    if name.endswith(".conda"):
        with zipfile.ZipFile(package) as bundle:
            inner = [n for n in bundle.namelist() if n.startswith("info-") and n.endswith(".tar.zst")]
            if len(inner) != 1:
                raise Stop("%s has %d info-*.tar.zst members" % (package, len(inner)))
            with tarfile.open(fileobj=io.BytesIO(bundle.read(inner[0])), mode="r:*") as archive:
                extract(archive)
    else:
        with tarfile.open(package, "r:*") as archive:
            extract(archive)


def read_sources(recipe_dir):
    """The `source` entries of the rendered recipe: [{urls, sha256, patches, folder}].  Stops when one is not
    a URL with a sha256 (a git source, a local path, or a checksum that is not sha256)."""
    import yaml

    meta = recipe_dir / "meta.yaml"
    if not meta.is_file():
        raise Stop("no info/recipe/meta.yaml in the package (a recipe of another kind?)")
    data = yaml.safe_load(meta.read_text(encoding="utf-8"))
    sources = (data or {}).get("source")
    if isinstance(sources, dict):
        sources = [sources]
    if not sources:
        raise Stop("the recipe has no source")
    out = []
    for item in sources:
        urls = item.get("url")
        if isinstance(urls, str):
            urls = [urls]
        if not urls or "sha256" not in item:
            raise Stop("a source of the recipe is not a URL with a sha256: %r" % (item,))
        patches = item.get("patches") or []
        for patch in patches:
            if not any((recipe_dir / base / patch).is_file() for base in (".", "parent")):
                raise Stop("the patch %s of the recipe is not in the package" % patch)
        out.append({"urls": urls, "sha256": str(item["sha256"]).lower(), "patches": list(patches),
                    "folder": item.get("folder")})
    return out, data


def build_part(package, record, work, stage):
    """Extract the recipe of `package`, fetch its sources into stage/<package-dir>/; returns a description."""
    label = "%s-%s-%s" % (record["name"], record["version"], record["build"])
    print("%s: the recipe and the sources" % label, flush=True)
    package_file = fetch_package(record, work)
    target = stage / label
    target.mkdir(parents=True)
    info = Path(work) / "info" / label
    shutil.rmtree(info, ignore_errors=True)
    info.mkdir(parents=True)
    extract_info(package_file, info)
    recipe = info / "info" / "recipe"
    sources, rendered = read_sources(recipe)
    shutil.copytree(recipe, target / "conda-recipe")
    for name in ("about.json", "index.json"):
        if (info / "info" / name).is_file():
            shutil.copy2(info / "info" / name, target / ("package-" + name))
    (target / "sources").mkdir()
    fetched = []
    for item in sources:
        filename = posixpath.basename(urllib.parse.urlsplit(item["urls"][0]).path)
        destination = target / "sources" / filename
        if destination.exists():
            raise Stop("two sources of %s have the file name %s" % (label, filename))
        used, mismatches = None, []
        for url in candidate_urls(item["urls"]):
            print("  %s" % url, flush=True)
            try:
                got = download(url, destination)
            except Stop as error:
                mismatches.append(str(error))
                continue
            if got == item["sha256"]:
                used = url
                break
            mismatches.append("%s has sha256 %s, the recipe says %s" % (url, got, item["sha256"]))
            destination.unlink()
        if used is None:
            raise Stop("no URL gives %s with the sha256 of the recipe (%s): %s"
                       % (filename, item["sha256"], "; ".join(mismatches)))
        fetched.append({"file": "sources/" + filename, "url": used, "sha256": item["sha256"],
                        "patches": item["patches"], "folder": item["folder"]})
    extra = (rendered or {}).get("extra") or {}
    return {"label": label, "record": record, "fetched": fetched,
            "feedstock": extra.get("remote_url"), "feedstock_sha": extra.get("sha"),
            "feedstock_name": extra.get("feedstock-name")}


# ---- the archive -------------------------------------------------------------------------------------

def readme(version, platform, parts, found):
    lines = [
        "takanawa %s, %s: source of the LGPL libraries of the folder takanawa_%s" % (version, platform, platform),
        "=" * 78,
        "",
        "The folder takanawa_%s contains the libraries below, which are under the GNU Lesser General" % platform,
        "Public License, version 2.1 (the license text is licenses/COPYING.LIB of the folder, and licenses/NOTICE.txt",
        "says where each library is). Each is a separate shared library file of the folder, so it can be replaced",
        "by another build of the same library of a compatible version: put the replacement in the same place.",
        "",
        "This archive has, for each conda-forge package that carries one of them, the complete source that the",
        "package was built from: the recipe of the package (conda-recipe/: the rendered meta.yaml with the source",
        "URLs and checksums, the patches and the build scripts), the upstream source archives (sources/), and the",
        "descriptions of the package (package-about.json, package-index.json).  Every source archive was",
        "downloaded and checked against the sha256 of the recipe when this archive was made.",
        "",
        "The library files of the folder are the files of these packages, as conda installed them (PyInstaller",
        "copied them into _internal/; on macOS it also rewrites the library search paths and signs them ad hoc).",
        "",
    ]
    for part in parts:
        record = part["record"]
        lines += [
            "Package %s %s, build %s" % (record["name"], record["version"], record["build"]),
            "-" * 78,
            "  conda-forge package: %s" % record["url"],
            "  package sha256:      %s" % record.get("sha256", "(not recorded)"),
            "  feedstock:           %s%s" % (part["feedstock"] or "(not stated in the recipe)",
                                             " at commit %s" % part["feedstock_sha"] if part["feedstock_sha"] else ""),
            "  library files in the folder:",
        ]
        for name, paths in sorted(found[record["name"]].items()):
            for path in paths:
                lines.append("    %s (%s)" % (path, name))
        lines.append("  source (in %s/):" % part["label"])
        for item in part["fetched"]:
            lines.append("    %s" % item["file"])
            lines.append("      url:    %s" % item["url"])
            lines.append("      sha256: %s" % item["sha256"])
            if item["folder"]:
                lines.append("      unpacked into the folder %s of the build tree" % item["folder"])
            for patch in item["patches"]:
                lines.append("      patch:  %s" % patch)
        lines.append("")
    lines += ["The patches are in conda-recipe/, or in conda-recipe/parent/ when the recipe is one output of a multi-output recipe (the paths above are relative to that folder)."]
    return "\n".join(lines) + "\n"


def write_archive(stage, name, output):
    def normalise(info):
        info.uid = info.gid = 0
        info.uname = info.gname = ""
        return info

    with tarfile.open(output, "w:gz", compresslevel=6) as archive:
        archive.add(stage, arcname=name, filter=normalise)


def run(folder, prefix, platform, version, output, work, expect):
    records = load_records(prefix)
    found = find_lgpl_parts(folder, records)
    print("LGPL parts in %s: %s" % (folder, "; ".join(
        "%s (%s)" % (package, ", ".join(sorted(parts))) for package, parts in sorted(found.items())) or "none"),
          flush=True)
    if expect is not None and set(found) != set(expect):
        raise Stop("the folder has LGPL parts from %s, but its NOTICE.txt names %s: change packaging/licenses/%s/"
                   "NOTICE.txt, or the expectation, after a look at the folder"
                   % (sorted(found) or "no package", sorted(expect) or "none", platform))
    if not found:
        return None
    name = "takanawa-%s-%s-lgpl-sources" % (version, platform)
    stage = Path(work) / "stage" / name
    shutil.rmtree(stage, ignore_errors=True)
    stage.mkdir(parents=True)
    parts = [build_part(package, records[package], work, stage) for package in sorted(found)]
    (stage / "README.txt").write_text(readme(version, platform, parts, found), encoding="utf-8", newline="\n")
    output = Path(output)
    output.parent.mkdir(parents=True, exist_ok=True)
    write_archive(stage, name, output)
    print("wrote %s (%d bytes, sha256 %s)" % (output, output.stat().st_size, sha256_of(output)), flush=True)
    return output


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("folder")
    parser.add_argument("--prefix", default=sys.prefix, help="the conda environment that built the folder")
    parser.add_argument("--platform", required=True)
    parser.add_argument("--version", required=True)
    parser.add_argument("--output", required=True, help="the .tar.gz to write (not written when there is no LGPL part)")
    parser.add_argument("--work", default="out/lgpl", help="working folder (default: out/lgpl)")
    parser.add_argument("--expect", help="the conda packages that the NOTICE.txt of the platform names, comma-separated, "
                        "or `none`")
    args = parser.parse_args(argv)
    expect = None
    if args.expect is not None:
        expect = [] if args.expect == "none" else [item for item in args.expect.split(",") if item]
    try:
        run(Path(args.folder), args.prefix, args.platform, args.version, args.output, Path(args.work), expect)
    except Stop as error:
        print("lgpl_sources.py: %s" % error, file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
