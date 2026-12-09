"""The oldest macOS that a folder of Mach-O files runs on.

    python scripts/dev/macos_floor.py FOLDER [--summary] [--top N]

Reads every Mach-O file under FOLDER (the executable, the shared libraries and the Python extension
modules of a PyInstaller folder) and takes the minimum macOS version that each declares in its load
commands: `minos` of LC_BUILD_VERSION (platform macOS) or the version of LC_VERSION_MIN_MACOSX.  The
highest of them is the macOS that the folder needs.  A universal ("fat") file is read slice by slice.
Only this python is used (no otool); `otool -l FILE` lists the same numbers under "LC_BUILD_VERSION",
which the CI log of .github/workflows/build.yml also shows for the file that asks for the highest one.
It runs on any OS, so the folder of a Mac build can be looked at on Linux.

Without --summary the files that ask for the highest versions are listed (--top N, default 10).
With --summary only the highest version is printed (for example `11.0`).
"""

from __future__ import annotations

import argparse
import os
import struct
import sys

LC_VERSION_MIN_MACOSX = 0x24
LC_BUILD_VERSION = 0x32
PLATFORM_MACOS = 1

# the first four bytes of a Mach-O file: 64-bit and 32-bit, as written by a little-endian CPU
MACHO_MAGICS = {b"\xcf\xfa\xed\xfe": 32, b"\xce\xfa\xed\xfe": 28}   # magic -> size of the header
FAT_MAGICS = {b"\xca\xfe\xba\xbe": 20, b"\xca\xfe\xba\xbf": 32}      # magic -> size of one fat_arch


def decode(packed):
    """(major, minor, patch) of a version packed as xxxx.yy.zz in one 32-bit number."""
    return (packed >> 16, (packed >> 8) & 0xFF, packed & 0xFF)


def text(version):
    """`11.0`, or `11.0.1` when there is a patch number."""
    return ".".join(str(v) for v in (version if version[2] else version[:2]))


def slice_versions(handle, start):
    """The macOS versions declared by the Mach-O header at `start` of `handle` (a list of tuples)."""
    handle.seek(start)
    head = handle.read(8)
    size = MACHO_MAGICS.get(head[:4])
    if size is None or len(head) < 8:
        return []
    handle.seek(start)
    header = handle.read(size)
    if len(header) < size:
        return []
    ncmds, sizeofcmds = struct.unpack("<II", header[16:24])
    commands = handle.read(sizeofcmds)
    versions, offset = [], 0
    for _ in range(ncmds):
        if offset + 8 > len(commands):
            break
        cmd, cmdsize = struct.unpack("<II", commands[offset:offset + 8])
        body = commands[offset + 8:offset + cmdsize]
        if cmd == LC_BUILD_VERSION and len(body) >= 8:
            platform, minos = struct.unpack("<II", body[:8])
            if platform == PLATFORM_MACOS:
                versions.append(decode(minos))
        elif cmd == LC_VERSION_MIN_MACOSX and len(body) >= 4:
            versions.append(decode(struct.unpack("<I", body[:4])[0]))
        if cmdsize < 8:
            break
        offset += cmdsize
    return versions


def file_versions(path):
    """The macOS versions that the Mach-O file (or the slices of a universal file) declares; [] if it is none."""
    with open(path, "rb") as handle:
        magic = handle.read(4)
        if magic in MACHO_MAGICS:
            return slice_versions(handle, 0)
        if magic in FAT_MAGICS:
            # a fat header is big-endian; a Java class file starts with the same four bytes, so a count that
            # is not small is not a universal file
            count_bytes = handle.read(4)
            if len(count_bytes) < 4:
                return []
            count = struct.unpack(">I", count_bytes)[0]
            if not 0 < count < 30:
                return []
            entry = FAT_MAGICS[magic]
            table = handle.read(entry * count)
            versions = []
            for i in range(count):
                row = table[entry * i:entry * (i + 1)]
                if len(row) < entry:
                    break
                # fat_arch: cputype, cpusubtype, offset, size, align (fat_arch_64: offset and size are 64-bit)
                offset = struct.unpack(">I", row[8:12])[0] if entry == 20 else struct.unpack(">Q", row[8:16])[0]
                versions.extend(slice_versions(handle, offset))
            return versions
    return []


def scan(folder):
    """{path: highest macOS version that the file declares} for the Mach-O files under `folder`."""
    found = {}
    for root, _, names in os.walk(folder):
        for name in names:
            path = os.path.join(root, name)
            if os.path.islink(path):
                continue
            versions = file_versions(path)
            if versions:
                found[path] = max(versions)
    return found


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("folder")
    parser.add_argument("--summary", action="store_true", help="print only the highest version")
    parser.add_argument("--top", type=int, default=10)
    args = parser.parse_args(argv)
    found = scan(args.folder)
    if not found:
        print("no Mach-O file with a macOS version under %s" % args.folder, file=sys.stderr)
        return 1
    ranked = sorted(found.items(), key=lambda item: (item[1], item[0]), reverse=True)
    if args.summary:
        print(text(ranked[0][1]))
        return 0
    print("%d Mach-O files with a macOS version; the highest version each asks for:" % len(found))
    for path, version in ranked[:args.top]:
        print("  macOS %-8s %s" % (text(version), os.path.relpath(path, args.folder)))
    print("macOS needed: %s" % text(ranked[0][1]))
    return 0


if __name__ == "__main__":
    sys.exit(main())
