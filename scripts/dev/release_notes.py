"""The file names, the checksums and the text of the draft GitHub release (for .github/workflows/build.yml).

    release_notes.py assets VERSION                  the names of the files of the release, one per line
    release_notes.py checksums VERSION DIR           write DIR/SHA256SUMS.txt for the files of the release in DIR
    release_notes.py notes VERSION [--floor PLATFORM=X.Y ...] [--building] [--output FILE]

The names are fixed here once, so that the jobs that build, the job that adds the checksums and the
test agree on them: `takanawa-<version>-<platform>.tar.gz` (`.zip` for Windows), and for the platforms
whose executable has an LGPL library `takanawa-<version>-<platform>-lgpl-sources.tar.gz`.  An archive has one
file in it, the executable `takanawa` (`takanawa.exe`).

`notes` writes the English text of the release.  Without --floor it does not state the oldest macOS
and glibc; with --floor (as measured on the archives of the release, by macos_floor.py and
glibc_floor.py) it does.  --building gives the short text that the draft has until the build is done.

Standard library only: the jobs that use it run on the system python of the runner.
"""

from __future__ import annotations

import argparse
import hashlib
import sys
from pathlib import Path

# (platform, archive suffix, has an LGPL source archive, system and architecture as the notes name them)
PLATFORMS = (
    ("applesilicon", "tar.gz", True, "macOS on Apple Silicon (arm64)"),
    ("linux_x86_64", "tar.gz", True, "Linux x86_64"),
    ("linux_arm64", "tar.gz", False, "Linux arm64"),
    ("windows_x86_64", "zip", False, "Windows x86_64"),
)
CHECKSUMS = "SHA256SUMS.txt"


def archive_name(version, platform):
    suffix = {p: s for p, s, _, _ in PLATFORMS}[platform]
    return "takanawa-%s-%s.%s" % (version, platform, suffix)


def lgpl_name(version, platform):
    return "takanawa-%s-%s-lgpl-sources.tar.gz" % (version, platform)


def checked_files(version):
    """The names that SHA256SUMS.txt lists: the archives and the source archives."""
    names = []
    for platform, _, lgpl, _ in PLATFORMS:
        names.append(archive_name(version, platform))
        if lgpl:
            names.append(lgpl_name(version, platform))
    return names


def asset_names(version):
    return checked_files(version) + [CHECKSUMS]


def write_checksums(version, directory):
    """DIR/SHA256SUMS.txt in the form of `sha256sum -c`; stops when a file of the release is not there."""
    directory = Path(directory)
    names = checked_files(version)
    missing = [name for name in names if not (directory / name).is_file()]
    if missing:
        raise SystemExit("missing in %s: %s" % (directory, ", ".join(missing)))
    lines = []
    for name in sorted(names):
        digest = hashlib.sha256()
        with open(directory / name, "rb") as handle:
            for block in iter(lambda: handle.read(1 << 20), b""):
                digest.update(block)
        lines.append("%s  %s\n" % (digest.hexdigest(), name))
    (directory / CHECKSUMS).write_text("".join(lines), encoding="ascii", newline="\n")
    return lines


NOTES = """\
takanawa @VERSION@ is a refinement program for small-molecule crystal structures. It reads SHELXL `.ins` and `.hkl` files as they are, refines with cctbx/smtbx, and writes `.res`, `.lst` and `.fcf` the way SHELXL does, so ShelXle can call it in place of shelxl while a structure is being built. It does not replace shelxl: the final refinement and the CIF stay with shelxl (an `.ins` with ACTA is refined, with a warning that no CIF is written). What it does not do yet stops with an error line. See the README of the repository for the details.

@CHANGES@### Which file

@TABLE@

@TESTED@Each archive has one file in it: the program `takanawa` (`takanawa.exe` on Windows). Put it anywhere and give ShelXle its path in place of shelxl. Started without a name it says where its `README.txt` is. `SHA256SUMS.txt` has the checksum of each file.

The first start unpacks the program once into your cache folder (macOS `~/Library/Caches/takanawa`, Linux `~/.cache/takanawa`, Windows `%LOCALAPPDATA%\\takanawa`; the variable `TAKANAWA_UNPACK_DIR` names another place). That start and the first refinement can take half a minute each, while the system checks the new files; later ones start at once. You may delete that folder at any time (do so if the program no longer starts): the next start makes it again.

### Before the first run

The program is not signed, so the system asks about it once.

- macOS: run `xattr -d com.apple.quarantine takanawa` in Terminal in the folder of the file, once for each download; nothing more is asked. (Without it macOS refuses the first start; then allow it in System Settings, Privacy & Security, "Open Anyway".) A file that Terminal fetched has no mark and needs nothing:
  `curl -L https://github.com/nwada1994/takanawa/releases/download/v@VERSION@/takanawa-@VERSION@-applesilicon.tar.gz | tar xz`
- Windows: SmartScreen asks once ("More info", then "Run"). @VCREDIST@

### License

takanawa is under the BSD 3-Clause License. The program also contains Python, cctbx/smtbx and other parts under their own licenses; their texts are in `licenses/` in the folder that it unpacks (`THIRD_PARTY_LICENSES.txt`). On macOS and Linux x86_64 it contains libquadmath, a shared library under the LGPL-2.1 that is a separate, replaceable file in that folder (a file that you replace there stays as long as the folder does). The complete corresponding source of the conda-forge package that it came from is attached to this release as `takanawa-@VERSION@-<platform>-lgpl-sources.tar.gz` (the Linux arm64 and Windows programs have no LGPL library, so they have no such file).

takanawa is a personal project and is not affiliated with, or endorsed by, the authors of SHELX. To compare with shelxl you need your own licensed copy; takanawa itself runs without it.
"""

BUILDING = """\
takanawa @VERSION@: this draft is being built by the `build` workflow and is not complete. Do not publish it until the workflow has finished and this text has been replaced.
"""

FLOOR_NAME = {"applesilicon": "macOS", "linux_x86_64": "glibc", "linux_arm64": "glibc"}

# The same sentence is in README.md (Download), and packaging/readme/windows_x86_64.txt says the same in its own words.
VCREDIST = ("The Windows zip does not contain Microsoft's Visual C++ run-time: install the latest Microsoft "
            "Visual C++ Redistributable (x64) before the first run, even if an older one is installed.")

# What the oldest macOS and glibc of the table are.  The Mac folder is built and run on a macOS 15 runner
# (scripts/dev/ci_matrix.py: macos-15) and the Linux folders on Ubuntu 22.04 runners; nothing older was tried.
TESTED = ("The oldest macOS and glibc in the table are what the program files in each archive declare (read from "
          "the files when they were built). Each program has been tried only on the system it was built on "
          "(macOS 15 for Apple Silicon, Ubuntu 22.04 for Linux), not on the oldest one, so on an older "
          "system it may still not start.")


def table(version, floors):
    rows = ["| System | File |", "|---|---|"]
    for platform, _, _, system in PLATFORMS:
        floor = floors.get(platform)
        if floor:
            system += ", %s %s or later" % (FLOOR_NAME[platform], floor)
        rows.append("| %s | `%s` |" % (system, archive_name(version, platform)))
    return "\n".join(rows)


def changes(version):
    """The section "What is new" from packaging/changes.md; nothing for a version that has no text there."""
    path = Path(__file__).resolve().parents[2] / "packaging" / "changes.md"
    _, found, text = path.read_text(encoding="utf-8").partition("\n## %s\n" % version)
    return "### What is new\n\n%s\n\n" % text.partition("\n## ")[0].strip() if found else ""


def notes(version, floors=None, building=False):
    text = BUILDING if building else NOTES
    tested = TESTED + "\n\n" if floors else ""
    return (text.replace("@TABLE@", table(version, floors or {})).replace("@TESTED@", tested)
            .replace("@CHANGES@", changes(version))
            .replace("@VCREDIST@", VCREDIST).replace("@VERSION@", version))


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    commands = parser.add_subparsers(dest="command", required=True)
    commands.add_parser("assets").add_argument("version")
    checks = commands.add_parser("checksums")
    checks.add_argument("version")
    checks.add_argument("directory")
    text = commands.add_parser("notes")
    text.add_argument("version")
    text.add_argument("--floor", action="append", default=[], metavar="PLATFORM=X.Y")
    text.add_argument("--building", action="store_true")
    text.add_argument("--output")
    args = parser.parse_args(argv)
    if args.command == "assets":
        print("\n".join(asset_names(args.version)))
    elif args.command == "checksums":
        sys.stdout.write("".join(write_checksums(args.version, args.directory)))
    else:
        floors = {}
        for item in args.floor:
            platform, _, value = item.partition("=")
            if platform not in FLOOR_NAME or not value:
                parser.error("--floor wants PLATFORM=X.Y with PLATFORM one of %s" % ", ".join(FLOOR_NAME))
            floors[platform] = value
        out = notes(args.version, floors, args.building)
        if args.output:
            Path(args.output).write_text(out, encoding="utf-8", newline="\n")
        else:
            sys.stdout.write(out)
    return 0


if __name__ == "__main__":
    sys.exit(main())
