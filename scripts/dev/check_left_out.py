"""Check that the folder of PyInstaller is without the libraries that packaging/left_out.py leaves out (for
.github/workflows/build.yml, and by hand).

    python scripts/dev/check_left_out.py FOLDER [--exe FILE --max-mb N] [--no-dependencies] [--who NAME ...] [--system S]

Checked: no file of FOLDER has a name of packaging/left_out.py for this system (sys.platform: SQLite and ICU everywhere, and the
parts of Intel MKL that takanawa does not use on Windows); no shared library of FOLDER asks for one of those names (a library
that links ICU would stop at its first use, which the runs of the build may not reach: objdump on Linux, otool on macOS, pefile
on Windows, which PyInstaller brings, for the import table and the delay-load import table); a shared library that the tool
cannot read is a failure, named; a folder in which no shared library could be read is a failure too (not with
--no-dependencies); and, with --exe and --max-mb, the executable (the one file) is smaller than N MB.  A file that is not a
binary of the system is not read, whatever its name.  Not seen here: a library that opens another by its name at run time
(dlopen, LoadLibrary); the runs of the build show those.  The check shows the size of the folder, the largest files, and how many
MKL DLLs the folder has (Windows).  `--who NAME` (more than once) lists the shared libraries of the folder that ask for NAME,
whatever is left out.  The exit code is 1 when a check fails.
"""

from __future__ import annotations

import argparse
import re
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "packaging"))
import left_out  # noqa: E402

LIBRARY = re.compile(r"\.(so(\.[0-9.]+)?|dylib|dll|pyd)$", re.IGNORECASE)
ELF = b"\x7fELF"
MACH_O = (b"\xfe\xed\xfa\xce", b"\xfe\xed\xfa\xcf", b"\xce\xfa\xed\xfe", b"\xcf\xfa\xed\xfe", b"\xca\xfe\xba\xbe",
          b"\xbe\xba\xfe\xca")


class Unreadable(Exception):
    """A binary of the folder that its tool cannot read; the message says what the tool said."""


def read_with(tool, args):
    """The standard output of `tool args`; Unreadable when the tool cannot be run or exits with an error."""
    try:
        out = subprocess.run([tool, *args], capture_output=True, text=True, errors="replace")
    except OSError as error:
        raise Unreadable("%s cannot be run: %s" % (tool, error))
    if out.returncode:
        said = (out.stderr or out.stdout).strip().splitlines()
        raise Unreadable("%s exits %d%s" % (tool, out.returncode, (": " + said[-1]) if said else ""))
    return out.stdout


def needed_names(path, system):
    """The names of the libraries that the shared library `path` asks for, read with the tool of `system`.

    None when `path` is not a binary of that system (it is not read). Unreadable when it is one and its tool cannot read it.
    """
    with open(path, "rb") as handle:
        head = handle.read(4)
    if system == "win32":
        if head[:2] != b"MZ":
            return None
        import pefile
        try:
            pe = pefile.PE(str(path), fast_load=True)
            pe.parse_data_directories(directories=[pefile.DIRECTORY_ENTRY["IMAGE_DIRECTORY_ENTRY_IMPORT"],
                                                   pefile.DIRECTORY_ENTRY["IMAGE_DIRECTORY_ENTRY_DELAY_IMPORT"]])
        except (pefile.PEFormatError, OSError) as error:
            raise Unreadable("pefile cannot read it: %s" % error)
        names = [entry.dll.decode("latin-1") for attribute in ("DIRECTORY_ENTRY_IMPORT", "DIRECTORY_ENTRY_DELAY_IMPORT")
                 for entry in getattr(pe, attribute, [])]
        pe.close()
        return names
    if system == "darwin":
        if head not in MACH_O:
            return None
        # the dependencies are the indented lines; the others name the file (or the architecture of a fat file)
        lines = read_with("otool", ["-L", str(path)]).splitlines()
        names = [line.split()[0] for line in lines if line.startswith("\t")]
        if not names:   # a library lists at least its own name (install name) or libSystem: none is a broken file
            raise Unreadable("otool -L lists no library at all")
        return names
    if head != ELF:
        return None
    lines = read_with("objdump", ["-p", str(path)]).splitlines()
    return [line.split()[1] for line in lines if line.strip().startswith("NEEDED")]


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("folder")
    parser.add_argument("--exe", help="the one file")
    parser.add_argument("--max-mb", type=float, help="the executable must be smaller than this (MB of 1e6 bytes)")
    parser.add_argument("--no-dependencies", action="store_true", help="do not read what the libraries ask for")
    parser.add_argument("--who", action="append", default=[], metavar="NAME", help="list the libraries that ask for NAME")
    parser.add_argument("--system", default=sys.platform, help="the system of the folder (default: this one)")
    args = parser.parse_args(argv)
    folder, system = Path(args.folder), args.system
    failed = []

    files = sorted(p for p in folder.rglob("*") if p.is_file() or p.is_symlink())
    real = [p for p in files if not p.is_symlink()]
    print("%s: %d files and links, %.1f MB; left out by name: %s" % (
        folder, len(files), sum(p.stat().st_size for p in real) / 1e6, " ".join(left_out.patterns(system))))
    kept = [p for p in files if left_out.is_left_out(p.name, system)]
    for p in kept:
        failed.append("%s is in the folder; packaging/left_out.py leaves it out" % p.relative_to(folder))

    if not args.no_dependencies or args.who:
        asked = 0
        for p in files:
            if p.is_symlink() or not LIBRARY.search(p.name):
                continue
            try:
                names = needed_names(p, system)
            except Unreadable as error:
                failed.append("%s is a shared library and cannot be read: %s" % (p.relative_to(folder), error))
                continue
            if names is None:
                continue
            asked += 1
            for wanted in args.who:
                if any(re.split(r"[\\/]", name)[-1].lower() == wanted.lower() for name in names):
                    print("%s asks for %s" % (p.relative_to(folder), wanted))
            if args.no_dependencies:
                continue
            for name in names:
                if left_out.is_left_out(name, system):
                    failed.append("%s asks for %s, which is left out" % (p.relative_to(folder), name))
        print("read what %d shared libraries ask for" % asked)
        if asked == 0 and not args.no_dependencies:
            failed.append("no shared library of the folder could be read, so nothing shows what the folder asks for")

    biggest = sorted(real, key=lambda p: -p.stat().st_size)[:8]
    print("largest: " + ", ".join("%s %.1f MB" % (p.name, p.stat().st_size / 1e6) for p in biggest))
    if system == "win32":
        mkl = sorted(p.name for p in files if p.name.lower().startswith(("mkl_", "libiomp")))
        print("MKL files in the folder (%d): %s" % (len(mkl), " ".join(mkl)))

    if args.exe:
        size = Path(args.exe).stat().st_size / 1e6
        print("%s: %.1f MB%s" % (args.exe, size, "" if args.max_mb is None else " (limit %.1f)" % args.max_mb))
        if args.max_mb is not None and size >= args.max_mb:
            failed.append("%s is %.1f MB, not less than %.1f MB: has something that was left out come back, or something new?" %
                          (args.exe, size, args.max_mb))
    for text in failed:
        print("check_left_out.py: " + text)
    print("ok: nothing that is left out is in the folder" if not failed else "%d problems" % len(failed))
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
