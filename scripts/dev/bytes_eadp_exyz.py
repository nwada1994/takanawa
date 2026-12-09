"""Inputs without EADP and EXYZ: do the branch and main write the same bytes? (step 21)

    PYTHONPATH=src:scripts/dev:tests/shelxl env/bin/python scripts/dev/bytes_eadp_exyz.py [MAIN_SRC]

Runs `python -m takanawa name -t1` on each input once with the sources of main (MAIN_SRC,
default ~/claude/takanawa/src) and once with this worktree's, in two directories
under out/eadp-exyz/bytes/<name>/{main,branch}, and compares the .res, the .lst and the
standard output, leaving out the lines that carry the date, the clock time or the elapsed
time.  Nothing here writes into the main checkout (no byte code is written either).
"""

from __future__ import annotations

import os
import re
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts" / "dev"))
sys.path.insert(0, str(ROOT / "tests" / "shelxl"))

OUT = ROOT / "out" / "eadp-exyz" / "bytes"
PYTHON = str(Path.home()) + "/claude/takanawa/env/bin/python"
TIME = re.compile(r"(started at|finished at|created by takanawa|Total elapsed time)")
CLOCK = re.compile(r"\s+at \d\d:\d\d:\d\d\s*$")


def inputs():
    import compare_eadp_exyz as C
    import eadp_synth as S
    cases = {}

    def add(name, ins, hkl):
        cases[name] = (ins, hkl)

    P21C = C.P21C
    ins, _ = S.ins(P21C, 1, ls=4)
    add("plain_aniso", ins, S.hkl(ins))
    ins, _ = S.ins(P21C, 1, ls=4, aniso=False)
    add("plain_iso", ins, S.hkl(ins))
    ins, _ = S.ins(P21C, 3, n=8, chain=True, ls=4, extra=[
        "DFIX 1.5 .02 {1} {2}", "SADI {2} {4} {3} {4}", "DELU {2} > {7}", "SIMU {2} > {7}",
        "RIGU {2} > {7}", "ISOR {5}"])
    add("restraints", ins, S.hkl(ins))
    ins, _ = S.ins(P21C, 3, n=6, chain=True, ls=4, elements=("C", "N", "O", "H"),
                   pool=("C", "C", "C", "N", "O"), extra=["HFIX 23 {2} {3} {4}", "HFIX 137 {1}"])
    add("riding", ins, S.hkl(ins))
    text, _ = C._coded_case(C.coded_at(1, u11="21.0"), [], seed=1)
    add("coded_u", text, S.hkl(text))
    text, _ = C._disorder(P21C, 3, [], fvar="1.0 0.6")
    add("disorder", text, S.hkl(text))
    # the one intended difference: SHELXL writes WGHT and FVAR just before the first atom
    text, _ = S.ins(P21C, 1, ls=2, instructions=["DFIX 1.5 .02 {1} {2}", "REM a note"])
    add("fvar_before_other_instructions", text, S.hkl(text))
    return cases


def cod_inputs(names=("1566848",)):
    from takanawa.dev import cifref, shelxl
    cases = {}
    for n in names:
        d = cifref.read_deposit(ROOT / "tests" / "data" / "cod" / (n + ".cif"))
        cases["cod_" + n] = (shelxl.edited(d.res_text, drop={"ACTA"}, ls_cycles=3), d.hkl_text)
    return cases


def normalise(text):
    out = []
    for line in text.splitlines():
        if TIME.search(line):
            continue
        out.append(CLOCK.sub("", line))
    return "\n".join(out) + "\n"


def run(src, directory, ins, hkl):
    directory.mkdir(parents=True, exist_ok=True)
    for f in directory.iterdir():
        f.unlink()
    (directory / "t.ins").write_text(ins, encoding="latin-1")
    (directory / "t.hkl").write_text(hkl, encoding="latin-1")
    env = dict(os.environ, PYTHONPATH=str(src), PYTHONDONTWRITEBYTECODE="1",
               OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")
    done = subprocess.run([PYTHON, "-m", "takanawa", "t", "-t1"], cwd=directory, env=env,
                          capture_output=True, text=True)
    (directory / "stdout.txt").write_text(done.stdout + done.stderr)
    return {name: normalise((directory / name).read_text(encoding="latin-1"))
            if (directory / name).exists() else None
            for name in ("t.res", "t.lst", "stdout.txt")}, done.returncode


def main(argv):
    main_src = Path(argv[0]) if argv else Path(str(Path.home()) + "/claude/takanawa/src")
    cases = inputs()
    cases.update(cod_inputs())
    differences = 0
    for name, (ins, hkl) in cases.items():
        a, code_a = run(main_src, OUT / name / "main", ins, hkl)
        b, code_b = run(ROOT / "src", OUT / name / "branch", ins, hkl)
        same = {k: a[k] == b[k] for k in a}
        status = "identical" if all(same.values()) and code_a == code_b else \
            "DIFFERENT: " + ", ".join(k for k, v in same.items() if not v) + \
            ("" if code_a == code_b else " (exit codes %d, %d)" % (code_a, code_b))
        sizes = ", ".join("%s %d" % (k, len(v or "")) for k, v in a.items())
        print("%-32s %s (%s)" % (name, status, sizes), flush=True)
        differences += status != "identical"
    return 1 if differences else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
