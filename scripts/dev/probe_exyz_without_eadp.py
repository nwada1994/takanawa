"""EXYZ without EADP: what shelxl does with the U of the atoms of an EXYZ group (step 29, R31).

    PYTHONPATH=src env/bin/python scripts/dev/probe_exyz_without_eadp.py [--shelxl] [--list] [case ...]

Every case is a small synthetic .ins of the micro family of probe_silent_input_3.py (P-1, four free
carbon atoms and a shared site of C5 and O6 or more) with a few lines changed.  The data are made
from the input model itself (3 % noise, d > 1.2 A), so the input U values are the true ones.
takanawa runs first; with --shelxl the same input goes to shelxl through the project's lock (-t1,
2g, 120 s limit: the container is killed when shelxl does not come back).  Inputs and results stay
in the git-ignored out/exyz29/ (one directory per case: result.json, takanawa/, shelxl/); every
shelxl run is counted in out/exyz29/shelxl_runs.txt.  The experiment table is in
docs/findings/exyz-without-eadp.md; the table was committed before shelxl was run.
"""

from __future__ import annotations

import argparse
import json
import os
from pathlib import Path
import signal
import subprocess
import sys

for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ[key] = "1"

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "tests/shelxl"))
sys.path.insert(0, str(Path(__file__).resolve().parent))

from takanawa.dev import shelxl                              # noqa: E402

import probe_silent_input as first                           # noqa: E402
import probe_silent_input_3 as p3                            # noqa: E402

OUT = ROOT / "out/exyz29"
RUNS = OUT / "shelxl_runs.txt"
p3.OUT = OUT
p3.RUNS = RUNS


def run_shelxl(directory, text, hkl):
    """probe_silent_input_3.run_shelxl with a 120 s limit that also stops the container."""
    d = directory / "shelxl"
    d.mkdir(parents=True, exist_ok=True)
    for path in d.glob("t.*"):
        path.unlink()
    (d / "t.ins").write_text(text, encoding="latin-1")
    (d / "t.hkl").write_text(hkl, encoding="latin-1")
    env = dict(os.environ, SHELXL_MEM="2g")
    timed_out = False
    with shelxl._lock():
        process = subprocess.Popen([shelxl.find(), "t", "-t1"], cwd=d.resolve(), env=env,
                                   stdin=subprocess.DEVNULL, stdout=subprocess.PIPE,
                                   stderr=subprocess.STDOUT, text=True, start_new_session=True)
        try:
            stdout, _ = process.communicate(timeout=120)
        except subprocess.TimeoutExpired:
            timed_out = True
            os.killpg(process.pid, signal.SIGKILL)
            subprocess.run(["pkill", "-f", "container run.*%s" % d.resolve()])
            process.communicate()
            stdout = "TIMEOUT after 120 s\n"
    (d / "stdout.txt").write_text(stdout)
    with open(RUNS, "a") as f:
        f.write(directory.name + (" TIMEOUT" if timed_out else "") + "\n")
    row = first.summarize(d, stdout)
    row["returncode"] = process.returncode
    row["timed_out"] = timed_out
    row["finished"] = "Total elapsed time:" in stdout
    row["outcome"] = ("refinement" if row["res_nonempty"] and row["goof"] is not None
                      else "rejected_or_incomplete")
    return row


p3.run_shelxl = run_shelxl


# ----------------------------------------------------------------------------------------------
# inputs

SITE = p3.micro_atoms()[4]["xyz"]            # C5 (O6 is moved onto it)
O6_U = ["0.040000", "0.045000", "0.035000", "0.007000", "-0.002000", "0.004000"]
N7_U = ["0.042000", "0.047000", "0.033000", "0.003000", "0.001000", "0.002000"]


def micro_n():
    """The micro family with a third element, N (SFAC C O N H)."""
    fam = p3.family("micro")
    return p3.Family("micro_n", fam.header, fam.atoms)


def atoms_shared(sof_c="10.5", sof_o="10.5", extra=(), order=("C5", "O6"), iso=(), parts=False):
    """The micro atoms with O6 on the site of C5 (and `extra` more atoms there, dicts), the
    two atoms in the file order `order`.  `iso` names the atoms that get one isotropic U."""
    atoms = p3.micro_atoms()
    by_name = {a["name"]: a for a in atoms}
    by_name["O6"] = dict(by_name["O6"], xyz=SITE, sof=sof_o)
    by_name["C5"] = dict(by_name["C5"], sof=sof_c)
    for a in extra:
        by_name[a["name"]] = a
    for name, u in dict(iso).items():
        by_name[name] = dict(by_name[name], u=[u])
    first4 = [by_name[n] for n in ("C1", "C2", "C3", "C4")]
    shared = [by_name[n] for n in (*order, *[a["name"] for a in extra])]
    if parts:
        shared = ["PART 1", shared[0], "PART 2", *shared[1:], "PART 0"]
    return first4 + shared


def n7(sof="10.33"):
    return dict(name="N7", sfac=3, xyz=SITE, sof=sof, u=N7_U)


N_REPLACE = [("SFAC C O H", "SFAC C O N H"), ("UNIT 10 2 0", "UNIT 10 2 1 0"),
             ("DISP O 0 0 0", "DISP O 0 0 0\nDISP N 0 0 0")]


def cases():
    out = {}

    def add(name, note, predict, family="micro", atoms=None, extra=(), fvar=None, replace=(),
            ls=8):
        fam = p3.family(family)
        atoms = atoms if atoms is not None else atoms_shared()
        kw = dict(atoms=atoms, fvar=fvar, replace=list(replace))
        text = fam.text(extra=list(extra), ls=ls, **kw)
        hkl = first.probe.hkl_text(fam.text(ls=0, **kw), d_min=1.2, seed=17)
        out[name] = dict(family=family, text=text, hkl=hkl, note=note, expect=predict)

    p3.FAMILIES["micro_n"] = micro_n
    # H1: which atom keeps its U
    add("e_cmd_rev", "EXYZ O6 C5 (command order reversed), file order C5, O6",
        "O6 U unchanged (same as x_exyz_fix)", extra=["EXYZ O6 C5"])
    add("e_file_rev", "file order O6 then C5, EXYZ C5 O6",
        "C5 U unchanged, O6 U refined", extra=["EXYZ C5 O6"],
        atoms=atoms_shared(order=("O6", "C5")))
    add("e_three", "EXYZ C5 O6 N7 (three atoms on the site)",
        "O6 and N7 U unchanged, C5 refined, 59 parameters", family="micro_n",
        extra=["EXYZ C5 O6 N7"], replace=N_REPLACE,
        atoms=atoms_shared("10.34", "10.33", extra=[n7()]))
    # H2: the interplay with EADP
    add("e_eadp_partial", "EXYZ C5 O6 N7 and EADP C5 O6 (N7 not in the EADP group)",
        "O6 follows C5 (both refined), N7 unchanged, 53 parameters", family="micro_n",
        extra=["EXYZ C5 O6 N7", "EADP C5 O6"], replace=N_REPLACE,
        atoms=atoms_shared("10.34", "10.33", extra=[n7()]))
    add("e_eadp_later", "EXYZ C5 O6 and EADP C4 O6 (O6 shares its U with another atom)",
        "no U frozen: C4 and O6 refined as an EADP group", extra=["EXYZ C5 O6", "EADP C4 O6"])
    # H3: kinds of U
    add("e_iso", "C5 and O6 isotropic (0.030, 0.045), EXYZ C5 O6",
        "O6 Uiso unchanged, C5 Uiso refined", extra=["EXYZ C5 O6"],
        atoms=atoms_shared(iso={"C5": "0.030000", "O6": "0.045000"}))
    add("e_mixed_kind", "C5 anisotropic, O6 isotropic (0.045), EXYZ C5 O6",
        "O6 Uiso unchanged", extra=["EXYZ C5 O6"], atoms=atoms_shared(iso={"O6": "0.045000"}))
    # H4: occupancy, PART, restraints
    add("e_part_fv", "PART 1 and PART 2 with the free-variable occupancies 21 and -21",
        "O6 U unchanged, FVAR 2 refined", extra=["EXYZ C5 O6"], fvar=".8 .5",
        atoms=atoms_shared("21", "-21", parts=True))
    add("e_sof_own", "C5 fixed 10.6, O6 on its own free variable 21 (FVAR 2 = .4)",
        "O6 U unchanged, FVAR 2 refined", extra=["EXYZ C5 O6"], fvar=".8 .4",
        atoms=atoms_shared("10.6", "21"))
    add("e_isor_later", "EXYZ C5 O6 and ISOR .01 .02 O6 (a restraint on the atom that keeps its U)",
        "O6 U unchanged; C5 U differs from x_exyz_fix", extra=["EXYZ C5 O6", "ISOR 0.01 0.02 O6"])
    add("e_simu_later", "EXYZ C5 O6 and SIMU .04 .08 1.7 O6 C3",
        "O6 U unchanged", extra=["EXYZ C5 O6", "SIMU 0.04 0.08 1.7 O6 C3"])
    add("e_isor_first", "EXYZ C5 O6 and ISOR .01 .02 C5",
        "O6 U unchanged; C5 U near its input", extra=["EXYZ C5 O6", "ISOR 0.01 0.02 C5"])
    # H1': where do the dropped shifts go? the atoms after the later atom in the file
    add("e_middle", "file order C1 C5 O6 C2 C3 C4 (the shared pair is in the middle of the atom list)",
        "O6 U unchanged; C2 C3 C4 refined as usual (no disturbance of the atoms after O6)",
        extra=["EXYZ C5 O6"], atoms=atoms_middle())
    return out


def atoms_middle():
    atoms = atoms_shared()
    by_name = {a["name"]: a for a in atoms}
    return [by_name[n] for n in ("C1", "C5", "O6", "C2", "C3", "C4")]


def synth_hang(last=False):
    """The form of docs/findings/eadp-exyz.md line 77: a mixed site of C and N (occupancies 21 and
    -21 of FVAR 2) of a P 1 21/c 1 chain from eadp_synth, EXYZ only."""
    import compare_eadp_exyz as C
    text, hkl = C._same_site(C.P21C, 2, ["EXYZ {1} N99"])
    if last:
        # N99 (its two lines) after the last atom, before HKLF
        lines = text.split("\n")
        i = next(k for k, l in enumerate(lines) if l.startswith("N99"))
        block = lines[i:i + 2]
        del lines[i:i + 2]
        j = next(k for k, l in enumerate(lines) if l.startswith("HKLF"))
        lines[j:j] = block
        text = "\n".join(lines)
        return dict(family="micro", text=text, hkl=hkl,
                    note="the same as e_synth_mixed with N99 moved after the last atom",
                    expect="converges, N99 U unchanged")
    return dict(family="micro", text=text, hkl=hkl, note="mixed site C/N of a P21/c chain, EXYZ only",
                expect="N99 U unchanged, or shelxl does not come back")


def build_cases():
    out = cases()
    out["e_synth_mixed"] = synth_hang()
    out["e_synth_last"] = synth_hang(last=True)
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("names", nargs="*")
    parser.add_argument("--shelxl", action="store_true")
    parser.add_argument("--list", action="store_true")
    args = parser.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    built = build_cases()
    if args.list:
        for name, c in built.items():
            print(name, "|", c["note"], "|", c["expect"])
        return
    names = args.names or list(built)
    for name in names:
        try:
            row = p3.run_case(name, built[name], args.shelxl)
            print(p3.one_line(row), flush=True)
        except Exception as e:                      # noqa: BLE001
            print("%-24s EXCEPTION %s: %s" % (name, type(e).__name__, e), flush=True)


if __name__ == "__main__":
    main()
