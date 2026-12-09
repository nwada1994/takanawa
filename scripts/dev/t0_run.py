"""Run shelxl on an input set in out/t0/exp/<group>/<name>/ and read what it wrote (step T-0)."""

from __future__ import annotations

import re
import shutil
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

from takanawa.dev import shelxl                 # noqa: E402

ROOT = Path(__file__).resolve().parents[2] / "out" / "t0" / "exp"


def run(group, name, ins, hkl, fab=None, flags=("-t1",), extra=None, fresh=True):
    """Write name.ins, name.hkl (and name.fab, and other files of `extra`: {suffix: text}) and run shelxl.
    Returns the directory; its files are the output."""
    d = ROOT / group / name
    if fresh and d.exists():
        shutil.rmtree(d)
    d.mkdir(parents=True, exist_ok=True)
    (d / (name + ".ins")).write_text(ins if isinstance(ins, str) else "\n".join(ins) + "\n")
    (d / (name + ".hkl")).write_text(hkl if isinstance(hkl, str) else "\n".join(hkl) + "\n")
    if fab is not None:
        (d / (name + ".fab")).write_text(fab if isinstance(fab, str) else "\n".join(fab) + "\n")
    for suffix, text in (extra or {}).items():
        (d / (name + suffix)).write_text(text)
    proc = shelxl.run(d, name, flags=flags, mem="2g", timeout=1800)
    (d / "stdout.txt").write_text(proc.stdout)
    (d / "returncode").write_text(str(proc.returncode))
    return d


def text(d, suffix, name=None):
    name = name or d.name
    p = d / (name + suffix)
    return p.read_text(errors="replace") if p.exists() else ""


def grep(d, patterns, suffix=".lst", context=0, name=None):
    """Lines of the file that match any of the patterns (regex), with `context` lines after."""
    lines = text(d, suffix, name).splitlines()
    out = []
    for i, line in enumerate(lines):
        if any(re.search(p, line) for p in patterns):
            out.extend(lines[i:i + 1 + context])
    return out


KEYS = [r"R1 =", r"wR2 =", r"Data:", r"R\(int\)", r"R\(sigma\)", r"Unique reflections", r"Reflections read",
        r"parameters", r"Systematic", r"unique reflections", r"TWST", r"twin component", r"\*\*",
        r"BASF", r"Flack", r"Friedel", r"Rint", r"Mean shift"]


def summary(d, patterns=None, suffix=".lst", context=0):
    return "\n".join(grep(d, patterns or KEYS, suffix, context))
