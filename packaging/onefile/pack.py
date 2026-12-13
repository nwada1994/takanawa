"""One executable file from the folder of PyInstaller (launcher.c says what it does when it is started).

    python packaging/onefile/pack.py build FOLDER EXE --version 0.2.0 [--work DIR] [--cc COMMAND]
    python packaging/onefile/pack.py list EXE                     # its name and files (of any system's EXE)
    python packaging/onefile/pack.py unpack EXE FOLDER            # the folder again, without running EXE

`build` packs every file, folder and symbolic link of FOLDER, compiles launcher.c with the packed data inside it and, on a
Mac, signs the file ad hoc (Apple Silicon runs nothing without a signature; this one names nobody).

The packed data (integers little-endian):

    "TKPACK1\\0"   8 bytes
    entries        4 bytes
    name           <version>-<the first 12 hex digits of the SHA-256 of the contents>, 0
    entries times  kind (1 byte: d folder, f file, x executable file, l symbolic link), size (8), packed size (8),
                   offset from the start of the packed data (8), CRC-32 of the unpacked bytes (4), path (UTF-8, '/'), 0
    data           of each file, and of a link the path it points to, as a deflate stream

Standard library only.
"""

from __future__ import annotations

import argparse
import hashlib
import os
import re
import shlex
import stat
import struct
import subprocess
import sys
import zlib
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

MAGIC = b"TKPACK1\0"
HERE = Path(__file__).resolve().parent
RECORD = struct.Struct("<cQQQI")


def contents(folder):
    """[(kind, path, bytes)] of everything under `folder`, the folders before what is in them."""
    found = []
    folder = Path(folder)
    for root, folders, files in os.walk(folder):
        folders.sort()
        for name in sorted(folders + files):
            path = Path(root) / name
            relative = path.relative_to(folder).as_posix()
            if path.is_symlink():
                if sys.platform == "win32":
                    raise SystemExit("%s is a symbolic link, which the Windows program cannot make" % path)
                target = os.readlink(path)
                if os.path.isabs(target) or ".." in Path(target).parts:
                    raise SystemExit("%s points out of its folder (%s)" % (path, target))
                found.append((b"l", relative, target.encode()))
            elif path.is_dir():
                found.append((b"d", relative, b""))
            else:
                data = path.read_bytes()
                executable = sys.platform != "win32" and path.stat().st_mode & stat.S_IXUSR
                found.append((b"x" if executable else b"f", relative, data))
    return found


def deflate(data):
    packer = zlib.compressobj(9, zlib.DEFLATED, -15)
    return packer.compress(data) + packer.flush()


def pack(folder, version):
    """(name, packed data) of `folder`."""
    items = contents(folder)
    digest = hashlib.sha256()
    for kind, path, data in items:
        digest.update(b"%s %d %s\0" % (kind, len(data), path.encode()))
        digest.update(data)
    name = "%s-%s" % (version, digest.hexdigest()[:12])
    with ThreadPoolExecutor() as threads:
        packed = list(threads.map(lambda item: b"" if item[0] == b"d" else deflate(item[2]), items))
    head = MAGIC + struct.pack("<I", len(items)) + name.encode() + b"\0"
    offset = len(head) + sum(RECORD.size + len(path.encode()) + 1 for _, path, _ in items)
    index = []
    for (kind, path, data), blob in zip(items, packed):
        index.append(RECORD.pack(kind, len(data), len(blob), offset, zlib.crc32(data)) + path.encode() + b"\0")
        offset += len(blob)
    return name, b"".join([head, *index, *packed])


def read(exe):
    """(name, [(kind, path, size, packed bytes, crc)]) of the packed data in `exe`."""
    data = Path(exe).read_bytes()
    # the name after the magic and the count tells the packed data from any other mention of the magic
    found = [m for m in re.finditer(re.escape(MAGIC) + rb"[\s\S]{4}(\d[\w.+-]*-[0-9a-f]{12})\0", data)]
    if len(found) != 1:
        raise SystemExit("%s has %d packed folders, not one" % (exe, len(found)))
    start, at = found[0].start(), found[0].end()
    out = []
    for _ in range(struct.unpack_from("<I", data, start + 8)[0]):
        kind, size, packed, offset, crc = RECORD.unpack_from(data, at)
        at += RECORD.size
        end = data.index(b"\0", at)
        out.append((kind, data[at:end].decode(), size, data[start + offset:start + offset + packed], crc))
        at = end + 1
    return found[0].group(1).decode(), out


def unpack(exe, folder):
    folder = Path(folder)
    folder.mkdir(parents=True)
    name, items = read(exe)
    for kind, path, size, packed, crc in items:
        target = folder / path
        if kind == b"d":
            target.mkdir()
            continue
        data = zlib.decompress(packed, -15)
        if len(data) != size or zlib.crc32(data) != crc:
            raise SystemExit("%s in %s is damaged" % (path, exe))
        if kind == b"l":
            os.symlink(data.decode(), target)
        else:
            target.write_bytes(data)
            target.chmod(0o755 if kind == b"x" else 0o644)
    return name


def compile_command(cc, exe):
    """The compiler call; it runs in the folder that has packed.bin."""
    command = [*cc, "-std=gnu11", "-O2", "-Wall", "-Wextra", "-Werror", '-DTK_PACKED="packed.bin"', str(HERE / "launcher.c"), "-o", str(exe)]
    if sys.platform == "win32":
        # nothing of MinGW goes in: no start-up code, no libgcc; memcpy, memset and strlen are those of msvcrt.dll
        return command + ["-s", "-nostdlib", "-Wl,--entry,tk_start", "-Wl,--subsystem,console", "-lkernel32", "-lmsvcrt-os"]
    if sys.platform == "darwin":
        return command
    return command + ["-s", "-D_FILE_OFFSET_BITS=64", "-U_FORTIFY_SOURCE", "-fPIE", "-pie", "-nostartfiles", "-Wl,-z,relro,-z,now"]


def build(folder, exe, version, work, cc):
    exe, work = Path(exe).resolve(), Path(work).resolve()
    program = "takanawa.exe" if sys.platform == "win32" else "takanawa"
    if not (Path(folder) / program).is_file():
        raise SystemExit("%s has no %s" % (folder, program))
    name, data = pack(folder, version)
    work.mkdir(parents=True, exist_ok=True)
    exe.parent.mkdir(parents=True, exist_ok=True)
    (work / "packed.bin").write_bytes(data)
    environment = dict(os.environ)
    if sys.platform == "darwin":
        environment.setdefault("MACOSX_DEPLOYMENT_TARGET", "11.0")      # as scripts/build_native.sh
    subprocess.run(compile_command(cc, exe), cwd=work, env=environment, check=True)
    if sys.platform == "darwin":
        subprocess.run(["codesign", "--force", "--sign", "-", "--identifier", "takanawa", str(exe)], check=True)
    (work / "packed.bin").unlink()
    if read(exe)[0] != name:
        raise SystemExit("%s does not have the packed folder %s" % (exe, name))
    return name


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    commands = parser.add_subparsers(dest="command", required=True)
    make = commands.add_parser("build")
    make.add_argument("folder")
    make.add_argument("exe")
    make.add_argument("--version", required=True)
    make.add_argument("--work", default="out/onefile")
    make.add_argument("--cc", default=os.environ.get("CC") or ("gcc" if sys.platform == "win32" else "cc"))
    show = commands.add_parser("list")
    show.add_argument("exe")
    back = commands.add_parser("unpack")
    back.add_argument("exe")
    back.add_argument("folder")
    args = parser.parse_args(argv)
    if args.command == "build":
        name = build(args.folder, args.exe, args.version, args.work, shlex.split(args.cc))
        print("%s: %s, %.1f MB" % (args.exe, name, os.path.getsize(args.exe) / 1e6))
    elif args.command == "list":
        name, items = read(args.exe)
        print(name)
        for kind, path, size, packed, _ in items:
            print("%s %10d %10d  %s" % (kind.decode(), size, len(packed), path))
    else:
        print(unpack(args.exe, args.folder))
    return 0


if __name__ == "__main__":
    sys.exit(main())
