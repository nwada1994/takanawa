"""The macOS version that a folder of Mach-O files needs (scripts/dev/macos_floor.py): the minimum
version that the load commands declare, read from synthetic Mach-O headers (no Mac needed)."""
import struct
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts/dev"))
import macos_floor  # noqa: E402

MH_MAGIC_64 = b"\xcf\xfa\xed\xfe"


def pack(major, minor=0, patch=0):
    return (major << 16) | (minor << 8) | patch


def build_version(platform, major, minor=0, patch=0):
    """LC_BUILD_VERSION: platform, minos, sdk, ntools (no tools)."""
    body = struct.pack("<IIII", platform, pack(major, minor, patch), pack(15), 0)
    return struct.pack("<II", macos_floor.LC_BUILD_VERSION, 8 + len(body)) + body


def version_min(major, minor=0):
    body = struct.pack("<II", pack(major, minor), pack(10, 15))
    return struct.pack("<II", macos_floor.LC_VERSION_MIN_MACOSX, 8 + len(body)) + body


def filler(size=24):
    """A load command that the reader must skip (LC_SEGMENT-like, any other command number)."""
    return struct.pack("<II", 0x19, size) + b"\0" * (size - 8)


def macho(*commands):
    body = b"".join(commands)
    # magic, cputype (arm64), cpusubtype, filetype (dylib), ncmds, sizeofcmds, flags, reserved
    header = MH_MAGIC_64 + struct.pack("<IIIIIII", 0x0100000C, 0, 6, len(commands), len(body), 0, 0)
    return header + body


def fat(*slices):
    """A big-endian fat header followed by the slices, each at an offset of 4096 bytes."""
    table, offset, data = b"", 4096, b""
    for item in slices:
        table += struct.pack(">IIIII", 0x0100000C, 0, offset, len(item), 12)
        data += item.ljust(4096, b"\0")
        offset += 4096
    return b"\xca\xfe\xba\xbe" + struct.pack(">I", len(slices)) + table.ljust(4096 - 8, b"\0") + data


def write(tmp_path, name, data):
    path = tmp_path / name
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(data)
    return path


def test_the_minos_of_the_build_version_command_is_read():
    assert macos_floor.text((11, 0, 0)) == "11.0"
    assert macos_floor.text((10, 13, 2)) == "10.13.2"


def test_a_build_version_command_gives_its_minos(tmp_path):
    path = write(tmp_path, "a.dylib", macho(filler(), build_version(1, 12, 3), filler(32)))
    assert macos_floor.file_versions(path) == [(12, 3, 0)]


def test_a_command_for_another_platform_is_not_a_macos_version(tmp_path):
    path = write(tmp_path, "a.dylib", macho(build_version(2, 17), build_version(1, 11)))
    assert macos_floor.file_versions(path) == [(11, 0, 0)]


def test_an_older_version_min_command_is_read(tmp_path):
    path = write(tmp_path, "a.so", macho(version_min(10, 13)))
    assert macos_floor.file_versions(path) == [(10, 13, 0)]


def test_a_universal_file_is_read_slice_by_slice(tmp_path):
    path = write(tmp_path, "u.dylib", fat(macho(build_version(1, 10, 15)), macho(build_version(1, 11))))
    assert sorted(macos_floor.file_versions(path)) == [(10, 15, 0), (11, 0, 0)]


@pytest.mark.parametrize("data", [
    b"", b"\xcf\xfa", b"hello world, not a Mach-O file\n",
    b"\x7fELF\x02\x01\x01" + b"\0" * 64,
    b"\xca\xfe\xba\xbe\x00\x00\x00\x00\x00\x00\x00\x37" + b"\0" * 64,   # a Java class file: the count is not small
    MH_MAGIC_64 + b"\0" * 10,                                         # a header cut short
])
def test_other_files_are_not_mach_o(tmp_path, data):
    assert macos_floor.file_versions(write(tmp_path, "x", data)) == []


def test_a_load_command_table_cut_short_does_not_fail(tmp_path):
    data = macho(filler(), build_version(1, 14))
    assert macos_floor.file_versions(write(tmp_path, "x", data[:-18])) == []


def test_the_folder_needs_the_highest_version_and_symlinks_are_skipped(tmp_path):
    write(tmp_path, "takanawa", macho(build_version(1, 11)))
    write(tmp_path, "_internal/liba.dylib", macho(build_version(1, 13, 1)))
    write(tmp_path, "_internal/ext.so", macho(build_version(1, 12)))
    write(tmp_path, "_internal/data.txt", b"text")
    try:
        (tmp_path / "_internal" / "liba.1.dylib").symlink_to("liba.dylib")
    except OSError:      # no right to make links (Windows)
        pass
    found = macos_floor.scan(tmp_path)
    assert sorted(path.name for path in map(Path, found)) == ["ext.so", "liba.dylib", "takanawa"]
    assert max(found.values()) == (13, 1, 0)


def test_the_summary_and_the_listing(tmp_path, capsys):
    write(tmp_path, "takanawa", macho(build_version(1, 11)))
    write(tmp_path, "_internal/liba.dylib", macho(build_version(1, 13)))
    assert macos_floor.main([str(tmp_path), "--summary"]) == 0
    assert capsys.readouterr().out.strip() == "13.0"
    assert macos_floor.main([str(tmp_path), "--top", "1"]) == 0
    out = capsys.readouterr().out
    assert "macOS 13.0" in out and "liba.dylib" in out and "macOS needed: 13.0" in out


def test_a_folder_without_mach_o_files_fails(tmp_path, capsys):
    write(tmp_path, "x.txt", b"text")
    assert macos_floor.main([str(tmp_path), "--summary"]) == 1
