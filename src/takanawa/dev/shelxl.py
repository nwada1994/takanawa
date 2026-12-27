"""Run shelxl and read what it writes (development tool, spec §10).

shelxl is found as $TAKANAWA_SHELXL or `shelxl` on the PATH.  On the
development Mac it is a launcher that starts a virtual machine per run
(/usr/local/bin/shelxl); at most LOCK_SLOTS runs go at once, one per lock
file.  The VM's memory limit (SHELXL_MEM, 12g by default) is a ceiling, not
what the Mac hands over: a run touches 0.2-0.8 GB
(docs/findings/shelxl-memory.md).

Nothing here analyses the shelxl binary: only its output files are read.
"""

from __future__ import annotations

import os
import platform
import re
import shutil
import subprocess
import time
from contextlib import contextmanager
from dataclasses import dataclass, field
from pathlib import Path

from ..shelx import insfile, lexer
from . import cifref

LOCK_DIR = Path.home() / ".cache" / "takanawa"
# one shelxl run per worker on the Mac, where a run is a virtual machine; TAKANAWA_SHELXL_SLOTS=6 on a machine that runs
# shelxl itself (scripts/dev/full_tests.sh)
LOCK_SLOTS = max(1, int(os.environ.get("TAKANAWA_SHELXL_SLOTS") or 2))


def lock_paths():
    """shelxl.lock (the single lock of old, still slot 0), shelxl.lock.1, ..."""
    return [LOCK_DIR / ("shelxl.lock" if i == 0 else "shelxl.lock.%d" % i)
            for i in range(LOCK_SLOTS)]


def find():
    return os.environ.get("TAKANAWA_SHELXL") or shutil.which("shelxl")


@contextmanager
def _lock(poll=0.5):
    """Hold one of the LOCK_SLOTS lock files, waiting while all are taken."""
    try:
        import fcntl
    except ImportError:             # Windows: no shelxl runs there
        yield
        return
    LOCK_DIR.mkdir(parents=True, exist_ok=True)
    while True:
        for path in lock_paths():
            f = open(path, "w")
            try:
                fcntl.flock(f, fcntl.LOCK_EX | fcntl.LOCK_NB)
            except BlockingIOError:
                f.close()
                continue
            try:
                yield
            finally:
                fcntl.flock(f, fcntl.LOCK_UN)
                f.close()
            return
        time.sleep(poll)


def run(directory, name, flags=(), mem=None, timeout=None):
    """shelxl name [flags] in `directory`; returns the CompletedProcess."""
    exe = find()
    if exe is None:
        raise FileNotFoundError("shelxl not found")
    env = dict(os.environ)
    if mem:
        env["SHELXL_MEM"] = mem
    with _lock():
        return subprocess.run([exe, name, *flags], cwd=directory, env=env,
                              stdin=subprocess.DEVNULL, capture_output=True,
                              text=True, timeout=timeout)


def x86():
    """Is the shelxl of this machine the x86_64 SHELXL 2025/1 of a Linux machine (platform.machine())?  On the Mac it is the arm64 one, in
    a virtual machine.  On the same input the two give the same .res to the last digit or nearly (1e-5; a CH3 that turns on a flat
    minimum 1e-4), but the last digit of a statistic, the count of a tie at 2 sigma, the sign of a zero eigenvalue, a grid point of the
    search of a weight and the exit code of a crash are now and then another (docs/findings/shelxl-x86.md); a test that must allow for
    the one only asks this."""
    return platform.machine().lower() in ("x86_64", "amd64")


# exit codes of a shelxl that crashed: 139 is 128 + SIGSEGV, what the launcher on the Mac gives; the x86_64 SHELXL 2025/1 of a Linux machine
# ends with 174, the code of the Fortran runtime's `forrtl: severe (174): SIGSEGV, segmentation fault occurred`; a run killed by the signal
# itself has a negative code in Python
SEGV_EXIT_CODES = (139, 174)


def crashed(process):
    """Did shelxl end with a segmentation fault (a CompletedProcess of `run`)?  The code is not the same on the two kinds of SHELXL
    (SEGV_EXIT_CODES), so a test that expects a crash looks at this, not at one code."""
    return process.returncode < 0 or process.returncode in SEGV_EXIT_CODES


class ShelxlStopped(RuntimeError):
    """shelxl stopped (a ' ** ... **' error, a crash) before it wrote the statistics of a run that went through: what it left is not what a
    comparison with takanawa is about, and a test that looked at some of it only would pass on nothing."""


def finished(lst_text):
    """Did the run go through?  name.lst has the final structure factor calculation (its statistics, `wR2 = ... for all data`; a number too
    large for its field prints as stars and has no value for read_listing, but the heading is there).  A stop leaves the listing before it."""
    return "Final Structure Factor Calculation" in lst_text or read_listing(lst_text).wr2 is not None


def require_finished(lst_text, what="shelxl", process=None):
    """Raise ShelxlStopped unless `finished(lst_text)`; the message has the ' ** ... **' lines of the listing and the exit code."""
    if finished(lst_text):
        return
    listing = read_listing(lst_text)
    detail = "; ".join(listing.errors) or "no ' ** ' line in the listing"
    code = "" if process is None else " (exit code %s)" % process.returncode
    raise ShelxlStopped("%s stopped before the final statistics%s: %s" % (what, code, detail))


def run_finished(directory, name, flags=(), mem=None, timeout=None):
    """`run`, then ShelxlStopped unless the run went through (for a run whose output is taken as it is, to start another from)."""
    process = run(directory, name, flags=flags, mem=mem, timeout=timeout)
    lst = Path(directory) / (name + ".lst")
    require_finished(lst.read_text(encoding="latin-1") if lst.exists() else "", "shelxl on %s" % name, process)
    return process


# ---------------------------------------------------------------- .lst

@dataclass
class AtomTableEntry:
    name: str
    values: list[float]                 # x y z sof U11 [U22 U33 U23 U13 U12 Ueq]
    su: list[float | None]              # aligned with values; None where blank


@dataclass
class Listing:
    r1_gt: float | None = None
    n_gt: int | None = None
    r1_all: float | None = None
    n_all: int | None = None
    r1_merged: float | None = None      # `R1 = ... for n unique reflections after merging for Fourier`
    n_merged: int | None = None
    wr2: float | None = None
    goof: float | None = None
    restrained_goof: float | None = None
    n_restraints: int | None = None
    n_parameters: int | None = None
    max_shift_over_su: float | None = None    # of the last least-squares cycle
    parameters: dict[str, tuple[float, float]] = field(default_factory=dict)
    atoms: list[AtomTableEntry] = field(default_factory=list)
    errors: list[str] = field(default_factory=list)


_NUM = r"[-+]?\d*\.\d+|[-+]?\d+"


def _token_spans(line):
    return [(m.group(0), m.end()) for m in re.finditer(r"\S+", line)]


def _atom_table(lines, start):
    """Entries of the atom table whose header line is lines[start]."""
    entries = []
    i = start + 1
    while i < len(lines):
        line = lines[i]
        if "Final Structure Factor" in line or line.startswith(" ATOM "):
            break
        tokens = _token_spans(line)
        if tokens and not re.fullmatch(_NUM, tokens[0][0]) and len(tokens) >= 5:
            name = tokens[0][0]
            values = [(float(t), end) for t, end in tokens[1:]]
            su = [None] * len(values)
            next_tokens = _token_spans(lines[i + 1]) if i + 1 < len(lines) else []
            has_su = bool(next_tokens and re.fullmatch(_NUM, next_tokens[0][0]))
            if has_su:
                ends = {end: float(t) for t, end in next_tokens if re.fullmatch(_NUM, t)}
                su = [ends.get(end) for _, end in values]
            entries.append(AtomTableEntry(name, [v for v, _ in values], su))
            i += 2 if has_su else 1
            continue
        i += 1
    return entries


def read_listing(text):
    """Statistics, the final atom table and the parameter table of the last
    cycle from a shelxl .lst."""
    out = Listing()
    lines = text.splitlines()
    last_table = None
    for k, line in enumerate(lines):
        s = line.strip()
        if s.startswith("**") and s.endswith("**"):
            out.errors.append(s)
        m = re.search(r"wR2 =\s*(%s) before cycle\s+\d+ for\s+(\d+) data and\s+(\d+) /\s*(\d+) "
                      r"parameters" % _NUM, line)
        if m:
            out.n_parameters = int(m.group(4))
        m = re.search(r"Restrained GooF =\s*(%s) for\s+(\d+) restraints" % _NUM, line)
        if m:
            out.n_restraints = int(m.group(2))
        m = re.search(r"wR2 = (%s), GooF = S = (%s), Restrained GooF = (%s) for all data"
                      % (_NUM, _NUM, _NUM), line)
        if m:
            out.wr2, out.goof, out.restrained_goof = (float(g) for g in m.groups())
        m = re.search(r"R1 = (%s) for\s+(\d+) Fo > 4sig\(Fo\) and (%s) for all\s+(\d+) data"
                      % (_NUM, _NUM), line)
        if m:
            out.r1_gt, out.n_gt = float(m.group(1)), int(m.group(2))
            out.r1_all, out.n_all = float(m.group(3)), int(m.group(4))
        m = re.search(r"R1 =\s*(%s) for\s+(\d+) unique reflections after merging for Fourier" % _NUM, line)
        if m:
            out.r1_merged, out.n_merged = float(m.group(1)), int(m.group(2))
        m = re.search(r"Mean shift/esd =\s*(%s)\s+Maximum =\s*(%s)" % (_NUM, _NUM), line)
        if m:
            out.max_shift_over_su = abs(float(m.group(2)))
        if s.startswith("N      value        esd"):
            last_table = k
        if line.startswith(" ATOM           x"):
            out.atoms = _atom_table(lines, k)
    if last_table is not None:
        for line in lines[last_table + 1:]:
            m = re.match(r"\s+\d+\s+(%s)\s+(%s)\s+(%s)\s+(\S.*?)\s*$" % (_NUM, _NUM, _NUM), line)
            if m:
                out.parameters[" ".join(m.group(4).split())] = (
                    float(m.group(1)), float(m.group(2)))
            elif line.strip().startswith("Mean shift/esd"):
                break
    return out


def read_suggestion(res_text):
    """(a, b) of the WGHT that follows END in a .res shelxl wrote, or None."""
    after_end = False
    for line in res_text.splitlines():
        if line.startswith("END"):
            after_end = True
        elif after_end and line.startswith("WGHT"):
            values = [float(t) for t in line.split()[1:]]
            return (values[0], values[1] if len(values) > 1 else 0.0)
    return None


# ---------------------------------------------------------------- inputs

def dispersion_from_cif(text):
    """{element: (f', f'')} from a CIF shelxl wrote with ACTA."""
    import iotbx.cif
    model = iotbx.cif.reader(input_string=text).model()
    block = model[list(model.keys())[0]]
    return cifref._dispersion(block)


def with_disp(ins_text, disp):
    """The .ins with DISP $El f' f'' 0 for every SFAC element without one,
    inserted before UNIT.  An element of a long SFAC line has its own f', f''
    and mu (a DISP line would go over them)."""
    ins = insfile.read(ins_text)
    have = {k.upper() for k in ins.disp} | {e.label.upper() for e in ins.sfac_long.values()}
    by_upper = {k.upper(): v for k, v in disp.items()}
    lines = ["DISP $%s %.4f %.4f 0" % (el, *by_upper[el.upper()]) for el in ins.sfac
             if el.upper() not in have and el.upper() in by_upper]
    out, done = [], False
    # split on LF only, as the lexer does (not on form feeds and the like)
    for line in ins_text.split("\n"):
        if not done and line[:4].upper() == "UNIT":
            out.extend(lines)
            done = True
        out.append(line)
    return "\n".join(out)


def edited(ins_text, drop=(), ls_cycles=None, add=()):
    """The .ins without the instructions in `drop` (with their continuation
    lines), with L.S. n set if `ls_cycles` is given, and with the lines in
    `add` put before FVAR."""
    out = []
    for record in lexer.lex(ins_text):
        kw = record.keyword if record.kind == lexer.INSTRUCTION else None
        if kw in drop:
            continue
        if kw in ("L.S.", "CGLS") and ls_cycles is not None:
            out.append("L.S. %d" % ls_cycles)
            continue
        if kw == "FVAR" and add:
            out.extend(add)
            add = ()
        out.extend(record.lines)
    return "\n".join(out) + "\n"
