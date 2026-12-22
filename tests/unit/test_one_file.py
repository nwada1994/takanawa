"""The one-file executable (packaging/onefile): a small program of its own stands for takanawa in the packed folder, and the launcher
is compiled around it with the system's compiler, as scripts/build_binary.sh does with the real folder."""
import os
import random
import shutil
import subprocess
import sys
import time
import zlib
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "packaging/onefile"))
import pack  # noqa: E402

WINDOWS = sys.platform == "win32"
CC = os.environ.get("CC") or ("gcc" if WINDOWS else "cc")
PROGRAM = "takanawa.exe" if WINDOWS else "takanawa"
pytestmark = pytest.mark.skipif(shutil.which(CC.split()[0]) is None, reason="no C compiler")

INNER = r"""
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
int main(int argc, char **argv)
{
    int i, c;
    for (i = 1; i < argc; i++) printf("[%s]", argv[i]);
    if (argc > 1 && !strcmp(argv[1], "launcher")) printf("{%s}", getenv("TAKANAWA_LAUNCHER") ? getenv("TAKANAWA_LAUNCHER") : "none");
    if (argc > 1 && !strcmp(argv[1], "environment")) {
        const char *names[] = {"PYTHONHOME", "PYTHONPATH", "LIBTBX_BUILD", "LD_LIBRARY_PATH", "DYLD_LIBRARY_PATH", "TAKANAWA_KEPT",
                               "DYLD_FALLBACK_LIBRARY_PATH"};
        for (i = 0; i < 7; i++) printf("{%s=%s}", names[i], getenv(names[i]) ? getenv(names[i]) : "none");
    }
    if (argc > 1 && !strcmp(argv[1], "cat")) while ((c = getchar()) != EOF) putchar(c);
    printf("\n");
    return argc > 2 && !strcmp(argv[1], "exit") ? atoi(argv[2]) : 0;
}
"""


def text_of(size, seed=1):
    """Lines of words: a deflate stream of them has blocks with tables of their own."""
    rng = random.Random(seed)
    words = ["".join(rng.choice("etaoinshrdlu") for _ in range(rng.randint(1, 9))) for _ in range(300)]
    out = []
    while sum(map(len, out)) < size:
        out.append(" ".join(rng.choice(words) for _ in range(12)) + "\n")
    return "".join(out).encode()


@pytest.fixture(scope="module")
def made(tmp_path_factory):
    """(the folder, the one file of it, its name)"""
    base = tmp_path_factory.mktemp("one file")
    folder = base / "folder"
    (folder / "_internal/深い 場所").mkdir(parents=True)
    (folder / "_internal/an empty folder").mkdir()
    (base / "inner.c").write_text(INNER)
    subprocess.run([*CC.split(), str(base / "inner.c"), "-o", str(folder / PROGRAM)], check=True)
    rng = random.Random(3)
    files = {"README.txt": b"read me\n",                                     # a block with the fixed codes
             "_internal/empty": b"",
             "_internal/random.bin": rng.randbytes(200000),                  # stored blocks
             "_internal/zeros.bin": bytes(3000000),                          # the longest matches at the distance 1
             "_internal/text.txt": text_of(400000),                          # blocks with tables of their own
             "_internal/far.bin": (b := rng.randbytes(32768)) + b + b[::-1] + b,      # matches at the longest distance
             "_internal/深い 場所/é.txt": text_of(5000, 2)}
    for name, data in files.items():
        (folder / name).write_bytes(data)
    if not WINDOWS:
        os.symlink("text.txt", folder / "_internal/link.txt")
    exe = base / "bin" / PROGRAM
    name = pack.build(folder, exe, "9.8.7", base / "work", CC.split())
    return folder, exe, name


def start(exe, cache, *arguments, **keywords):
    env = {k: v for k, v in os.environ.items() if k not in ("HOME", "XDG_CACHE_HOME", "LOCALAPPDATA")}
    env.update(keywords.pop("env", {"TAKANAWA_UNPACK_DIR": str(cache)}))
    return subprocess.run([str(exe), *arguments], env=env, capture_output=True, timeout=120, **keywords)


def tree(folder):
    """{path: the contents, or the target of a link, or None for a folder}, without the .used of the launcher."""
    out = {}
    for path in sorted(Path(folder).rglob("*")):
        if path.name != ".used":
            out[path.relative_to(folder).as_posix()] = (os.readlink(path) if path.is_symlink() else None if path.is_dir()
                                                        else path.read_bytes())
    return out


def output(result):
    """The output of the program inside; what the launcher says at the first start ends with an empty line."""
    assert result.returncode == 0, result
    return result.stdout.decode().replace("\r\n", "\n").rpartition("\n\n")[2]


def test_the_packed_folder_can_be_read_back(made, tmp_path):
    folder, exe, name = made
    assert name.startswith("9.8.7-") and len(name) == len("9.8.7-") + 12
    assert pack.unpack(exe, tmp_path / "back") == name
    assert tree(tmp_path / "back") == tree(folder)
    # the name is that of the contents
    assert pack.pack(folder, "9.8.7")[0] == name


def test_the_first_start_unpacks_and_the_next_ones_run_in_place(made, tmp_path):
    folder, exe, name = made
    cache = tmp_path / "結晶 cache" / "deep" / "takanawa"
    first = start(exe, cache, "one", "two words", "-t4")
    assert b"first start" in first.stdout and output(first) == "[one][two words][-t4]\n"
    assert [p.name for p in cache.iterdir()] == [name]
    assert tree(cache / name) == tree(folder)
    if not WINDOWS:
        assert os.access(cache / name / PROGRAM, os.X_OK) and not os.access(cache / name / "README.txt", os.X_OK)
    before = {p: p.stat().st_mtime_ns for p in (cache / name).rglob("*") if p.is_file() and p.name != ".used"}
    second = start(exe, cache, "one")
    assert second.stdout.decode().split() == ["[one]"] and second.stderr == b""
    assert before == {p: p.stat().st_mtime_ns for p in (cache / name).rglob("*") if p.is_file() and p.name != ".used"}


def test_the_program_is_told_where_the_one_file_is_and_not_where_it_unpacked(made, tmp_path):
    """`takanawa.exe --setup-olex2` registers this path in Olex2: the file the user put somewhere, whatever folder of the cache
    holds the program of the day (TAKANAWA_LAUNCHER)."""
    _, exe, name = made
    cache = tmp_path / "cache"
    for place in (exe, tmp_path / "a copy elsewhere" / PROGRAM):
        place.parent.mkdir(parents=True, exist_ok=True)
        if place != exe:
            shutil.copy2(exe, place)
        told = output(start(place, cache, "launcher")).split("{")[1].split("}")[0]
        assert Path(told).resolve() == place.resolve() and Path(told).name == PROGRAM
        assert name not in told
    # and the program of the cache, started by hand, is told nothing (the variable is the launcher's)
    result = subprocess.run([str(cache / name / PROGRAM), "launcher"], capture_output=True, timeout=60,
                            env={k: v for k, v in os.environ.items() if k != "TAKANAWA_LAUNCHER"})
    assert b"{none}" in result.stdout


def test_the_environment_that_olex2_gives_is_not_the_programs(made, tmp_path):
    """Olex2 starts a program with PYTHONHOME, LIBTBX_BUILD and LD_LIBRARY_PATH (macOS: DYLD_LIBRARY_PATH) set to folders of its
    own; libtbx would stop at the libtbx_env of Olex2's Python, and a library of the name of one that the unpacked folder has
    would be taken in its place.  The program inside does not get them (Windows: the library paths stay); the rest of the environment it gets as it is,
    DYLD_FALLBACK_LIBRARY_PATH too (Olex2 does not set it, and a user who has set it means it)."""
    _, exe, _ = made
    gone = ["PYTHONHOME", "PYTHONPATH", "LIBTBX_BUILD"] + ([] if WINDOWS else ["LD_LIBRARY_PATH", "DYLD_LIBRARY_PATH"])
    kept = ["TAKANAWA_KEPT", "DYLD_FALLBACK_LIBRARY_PATH"] + (["LD_LIBRARY_PATH", "DYLD_LIBRARY_PATH"] if WINDOWS else [])
    given = {name: str(tmp_path / "olex2" / name) for name in gone + kept}
    given["TAKANAWA_KEPT"] = "kept"
    environment = {"TAKANAWA_UNPACK_DIR": str(tmp_path / "cache"), **given}
    told = output(start(exe, tmp_path / "cache", "environment", env=environment))
    assert all("{%s=none}" % name in told for name in gone)
    assert all("{%s=%s}" % (name, given[name]) in told for name in kept)
    # started again, now that it is unpacked: the same
    assert output(start(exe, tmp_path / "cache", "environment", env=environment)) == told


def test_the_exit_code_and_the_standard_input_are_those_of_the_program(made, tmp_path):
    _, exe, _ = made
    assert start(exe, tmp_path, "exit", "7").returncode == 7
    assert b"from a pipe" in start(exe, tmp_path, "cat", input=b"from a pipe").stdout


def test_a_missing_file_is_put_back_and_a_replaced_one_stays(made, tmp_path):
    folder, exe, name = made
    start(exe, tmp_path)
    mine = tmp_path / name / "_internal/random.bin"
    mine.write_bytes(b"my own build of this library")
    assert b"first start" not in start(exe, tmp_path).stdout
    expected = dict(tree(folder), **{"_internal/random.bin": b"my own build of this library"})
    text = tmp_path / name / "_internal/text.txt"
    for lose in (lambda: text.unlink(), lambda: text.write_bytes(b""),           # (a disk that was full leaves an empty file)
                 lambda: shutil.rmtree(tmp_path / name / "_internal/深い 場所"), lambda: (tmp_path / name / PROGRAM).unlink()):
        lose()
        again = start(exe, tmp_path, "x")
        assert b"first start" in again.stdout and output(again) == "[x]\n"
        assert tree(tmp_path / name) == expected
        assert [p.name for p in tmp_path.iterdir()] == [name]
    if not WINDOWS:
        (tmp_path / name / "_internal/link.txt").unlink()
        assert output(start(exe, tmp_path, "x")) == "[x]\n" and tree(tmp_path / name) == expected


def test_several_first_starts_at_once(made, tmp_path):
    folder, exe, name = made
    with ThreadPoolExecutor(6) as threads:
        results = list(threads.map(lambda i: start(exe, tmp_path, "n%d" % i), range(6)))
    assert [output(r).split()[-1] for r in results] == ["[n%d]" % i for i in range(6)]
    assert [p.name for p in tmp_path.iterdir()] == [name]
    assert tree(tmp_path / name) == tree(folder)


def test_folders_of_versions_that_nobody_starts_are_removed(made, tmp_path):
    _, exe, name = made
    day = 86400

    def folder_of(title, used):
        (tmp_path / title / "_internal").mkdir(parents=True)
        (tmp_path / title / "_internal/file").write_bytes(b"x")
        if used is not None:
            (tmp_path / title / ".used").write_text("%d" % used)

    now = time.time()
    folder_of("0.1.0-0123456789ab", now - 31 * day)
    folder_of("0.2.0-0123456789ab", now - 29 * day)
    folder_of("0.2.0-0123456789ab~new77", now - 2 * day)
    folder_of("0.2.0-0123456789ab~new78", now - 60)
    others = {"3.0 is not ours": None, "mine": now - 99 * day, "2024-07": now - 99 * day, "0.1.0-ABCDEF678901": now - 99 * day,
              "0.1.0-0123456789ac": None, "0.1.0-0123456789ab~old1": now - 99 * day, "0.1.0-0123456789ab~new": now - 99 * day,
              "v0.1.0-0123456789ab": now - 99 * day, "-0123456789ab": now - 99 * day}
    for title, used in others.items():
        folder_of(title, used)
    start(exe, tmp_path)
    assert {p.name for p in tmp_path.iterdir()} == {name, "0.2.0-0123456789ab", "0.2.0-0123456789ab~new78", *others}


@pytest.mark.skipif(WINDOWS, reason="links and permissions of POSIX")
def test_the_removal_follows_no_link_and_gives_up_on_what_it_cannot_remove(made, tmp_path):
    _, exe, name = made
    outside = tmp_path / "outside"
    (outside / "folder").mkdir(parents=True)
    (outside / "file").write_bytes(b"keep")
    cache = tmp_path / "cache"
    old = cache / "0.1.0-0123456789ab"
    deep = old / "a/b/c/d/e/f/g/h"
    deep.mkdir(parents=True)
    (old / ".used").write_text("1000")
    os.symlink(outside, old / "link")
    os.symlink(outside, cache / "0.1.0-0123456789ac")          # a link in place of a folder of ours
    (outside / ".used").write_text("1000")
    (deep / "file").write_bytes(b"x")
    stuck = cache / "0.1.1-0123456789ab"
    (stuck / "in").mkdir(parents=True)
    (stuck / ".used").write_text("1000")
    os.symlink(outside, stuck / "in/link")
    for path in (stuck / "in", deep):
        path.chmod(0o555)
    try:
        began = time.perf_counter()
        assert output(start(exe, cache, "x")) == "[x]\n"
        assert time.perf_counter() - began < 20
        assert tree(outside) == {"file": b"keep", "folder": None} and (outside / ".used").exists()
        if os.geteuid():
            # what cannot be removed stays known as ours
            assert (deep / "file").exists() and (old / ".used").exists() and not (old / "link").is_symlink()
            assert (stuck / "in/link").is_symlink() and (stuck / ".used").exists()
    finally:
        for path in (stuck / "in", deep):
            if path.exists():
                path.chmod(0o755)


@pytest.mark.parametrize("place", ["cache", "./cache", "~/cache"])
def test_a_relative_place_is_refused(made, tmp_path, place):
    _, exe, _ = made
    result = start(exe, place, cwd=tmp_path)
    assert result.returncode == 1 and b"TAKANAWA_UNPACK_DIR is not an absolute path" in result.stdout
    assert list(tmp_path.iterdir()) == []


@pytest.mark.skipif(not WINDOWS, reason="paths of Windows")
def test_a_place_with_forward_slashes(made, tmp_path):
    _, exe, name = made
    assert output(start(exe, (tmp_path / "a/b").as_posix(), "x")) == "[x]\n"
    assert (tmp_path / "a/b" / name).is_dir()


@pytest.mark.skipif(WINDOWS or not hasattr(os, "geteuid") or os.geteuid() != 0, reason="needs root")
def test_a_folder_of_another_user_is_not_run(made, tmp_path):
    _, exe, name = made
    start(exe, tmp_path)
    os.chown(tmp_path / name, 12345, 12345)
    result = start(exe, tmp_path)
    assert result.returncode == 1 and b"belongs to another user" in result.stdout


def test_the_default_folder(made, tmp_path):
    _, exe, name = made
    if WINDOWS:
        assert start(exe, None, env={"LOCALAPPDATA": str(tmp_path)}).returncode == 0
        assert (tmp_path / "takanawa" / name).is_dir()
        return
    assert start(exe, None, env={"HOME": str(tmp_path)}).returncode == 0
    assert (tmp_path / ("Library/Caches" if sys.platform == "darwin" else ".cache") / "takanawa" / name).is_dir()
    if sys.platform != "darwin":
        assert start(exe, None, env={"HOME": str(tmp_path), "XDG_CACHE_HOME": str(tmp_path / "xdg")}).returncode == 0
        assert (tmp_path / "xdg/takanawa" / name).is_dir()


def test_a_folder_that_cannot_be_made_is_named(made, tmp_path):
    _, exe, _ = made
    (tmp_path / "file").write_bytes(b"not a folder")
    result = start(exe, tmp_path / "file" / "takanawa")
    assert result.returncode == 1
    text = result.stdout.decode()
    assert " ** takanawa cannot start: cannot make the folder" in text and str(tmp_path / "file") in text and "TAKANAWA_UNPACK_DIR" in text
    nowhere = start(exe, None, env={})
    assert nowhere.returncode == 1 and b"no home folder" in nowhere.stdout


def test_a_damaged_program_file_is_not_run(made, tmp_path):
    _, exe, _ = made
    data = bytearray(exe.read_bytes())
    _, items = pack.read(exe)
    blob = next(packed for _, path, _, packed, _ in items if path.endswith("text.txt"))
    at = data.index(blob) + len(blob) // 2
    data[at] ^= 0x40
    broken = tmp_path / PROGRAM
    broken.write_bytes(data)
    broken.chmod(0o755)
    if sys.platform == "darwin":           # the system stops a file that differs from its signature; sign this one to see our own check
        subprocess.run(["codesign", "--force", "--sign", "-", str(broken)], check=True, capture_output=True)
    result = start(broken, tmp_path / "cache")
    assert result.returncode == 1 and b"this program file is damaged: download it again" in result.stdout
    assert list((tmp_path / "cache").iterdir()) == []


@pytest.mark.parametrize("level", [0, 1, 6, 9])
@pytest.mark.parametrize("strategy", [zlib.Z_DEFAULT_STRATEGY, zlib.Z_FIXED, zlib.Z_HUFFMAN_ONLY, zlib.Z_RLE])
def test_every_kind_of_deflate_stream_is_read(made, tmp_path, monkeypatch, level, strategy):
    def deflate(data):
        packer = zlib.compressobj(level, zlib.DEFLATED, -15, 9, strategy)
        half = len(data) // 2
        return packer.compress(data[:half]) + packer.flush(zlib.Z_FULL_FLUSH) + packer.compress(data[half:]) + packer.flush()

    folder, _, _ = made
    monkeypatch.setattr(pack, "deflate", deflate)
    exe = tmp_path / "bin" / PROGRAM
    name = pack.build(folder, exe, "1.0", tmp_path / "work", CC.split())
    assert output(start(exe, tmp_path / "cache", "x")) == "[x]\n"
    assert tree(tmp_path / "cache" / name) == tree(folder)
