"""Try the one-file executable as a user has it (for .github/workflows/build.yml, and by hand).

    python scripts/dev/check_one_file.py EXE FOLDER [--version X.Y.Z] [--work DIR]

EXE is started without arguments, in an environment without the conda env that built it, with a cache folder of its own whose name
has a space and Japanese letters.  Checked: what it unpacks is FOLDER (the folder of PyInstaller), byte for byte; the usage text has
the version and names the folder with README.txt and the licenses; the next starts unpack nothing and take about the time of
FOLDER's own executable; a second cache, for two first starts at once.

On a Mac also the mark of a downloaded file (com.apple.quarantine, here one that the user has allowed): nothing that the executable
unpacks has it, so macOS asks about the one file and not about each library in it.
"""

from __future__ import annotations

import argparse
import os
import subprocess
import sys
import time
from pathlib import Path

from compare_binary import executable_environment

QUARANTINE = "com.apple.quarantine"


def started(exe, cache, stop=True):
    env = dict(executable_environment(), TAKANAWA_UNPACK_DIR=str(cache))
    begin = time.perf_counter()
    result = subprocess.run([str(exe)], env=env, capture_output=True)
    seconds = time.perf_counter() - begin
    if stop and result.returncode:
        raise SystemExit("%s stopped (exit %d): %s%s" % (exe, result.returncode, result.stdout.decode("utf-8", "replace"),
                                                       result.stderr.decode("utf-8", "replace")))
    return result.stdout.decode("utf-8", "replace"), seconds


def files(folder):
    out = {}
    for path in sorted(Path(folder).rglob("*")):
        if path.name != ".used":
            out[path.relative_to(folder).as_posix()] = (os.readlink(path) if path.is_symlink() else None if path.is_dir()
                                                        else path.read_bytes())
    return out


def need(condition, text):
    if not condition:
        raise SystemExit("check_one_file.py: " + text)
    print("ok: " + text)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("exe")
    parser.add_argument("folder")
    parser.add_argument("--version")
    parser.add_argument("--work", default="out/one_file")
    args = parser.parse_args(argv)
    if hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(errors="replace")
    exe, folder, work = Path(args.exe).resolve(), Path(args.folder).resolve(), Path(args.work).resolve()
    cache = work / "結晶 cache" / "takanawa"
    need(not work.exists(), "the working folder %s is new" % work)
    if sys.platform == "darwin":
        # the flags of a file that a browser downloaded and the user allowed
        subprocess.run(["xattr", "-w", QUARANTINE, "01c1;%08x;Safari;" % int(time.time()), str(exe)], check=True)
    text, first = started(exe, cache)
    need("first start" in text, "the first start says that it unpacks")
    made = list(cache.iterdir())
    need(len(made) == 1, "one folder in the cache: %s" % [p.name for p in made])
    need(files(made[0]) == files(folder), "the unpacked folder is the folder that was packed")
    need((made[0].name in text) and "README.txt" in text, "the usage text names the folder with README.txt")
    if args.version:
        need(" takanawa %s - " % args.version in text, "the usage text has the version %s" % args.version)
        need("takanawa %s (" % args.version in (made[0] / "README.txt").read_text(encoding="utf-8"), "README.txt has the version")
    need((made[0] / "licenses/THIRD_PARTY_LICENSES.txt").is_file(), "the license texts are there")
    if sys.platform == "darwin":
        marked = subprocess.run(["xattr", "-r", str(cache)], capture_output=True, text=True).stdout
        need(QUARANTINE not in marked, "no unpacked file has the mark of a downloaded file")
        subprocess.run(["xattr", "-d", QUARANTINE, str(exe)], check=True)
    inner = folder / exe.name
    next_starts = [started(exe, cache) for _ in range(5)]
    need(not any("first start" in text for text, _ in next_starts), "the next starts unpack nothing")
    started(inner, cache)
    own = [started(inner, cache)[1] for _ in range(5)]
    print("seconds: first start %.2f; next starts %s; the folder's executable %s" % (
        first, " ".join("%.3f" % s for _, s in next_starts), " ".join("%.3f" % s for s in own)))
    need(min(s for _, s in next_starts) < min(own) + 0.5, "a start costs no more than half a second over the folder's")
    env = dict(executable_environment(), TAKANAWA_UNPACK_DIR=str(work / "two"))
    both = [subprocess.Popen([str(exe)], env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT) for _ in range(2)]
    texts = [p.communicate()[0] for p in both]
    need(all(p.returncode == 0 for p in both) and all(b"usage" in t for t in texts), "two first starts at once both run")
    need([p.name for p in (work / "two").iterdir()] == [made[0].name], "and leave one folder")
    return 0


if __name__ == "__main__":
    sys.exit(main())
