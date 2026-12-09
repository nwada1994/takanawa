"""The outputs of inputs without SWAT, this branch against main (step 27b): .res, .lst and .fcf
byte for byte, except the lines that change with every run (the clock, the memory).

    PYTHONPATH=src env/bin/python scripts/dev/probe_swat_main_bytes.py MAIN_SRC_DIR

MAIN_SRC_DIR is the src directory of main's checkout.  Inputs: the micro model in P-1 and in
P2(1)2(1)2(1) with an anomalous scatterer (L.S. 3, LIST 4 or 6, FMAP 2, a restraint), three
COD deposits (L.S. 2, EXTI dropped), and, added after the review of step 27b (R4), the inputs of
the other corrections that the changes touch: EXTI (the synthetic frame of tests/shelxl/test_exti.py
with LIST 4 and LIST 6 + FMAP 2, and COD 2023023 with its EXTI) and the inversion twin (TWIN/BASF,
probe_twin_synth.case, LIST 4 and LIST 6 + FMAP 2), and, after the second review of step 27b, a
negative PART (an isotropic atom 0.075 A from a twofold axis, step 22b's form), which the checks
of EXTI and SWAT now look at.
"""
import os
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[1] / "tests" / "shelxl"))
import probe_swat as ps                                         # noqa: E402
import probe_twin_synth                                         # noqa: E402
from takanawa.dev import cifref, shelxl                        # noqa: E402

MAIN = Path(sys.argv[1]).resolve()
ROOT = Path("out/swat/bytes").resolve()
UNSTABLE = (b"Memory required", b"memory for data reduction", b"Peak memory", b"CPU time",
            b"elapsed time", b"started at", b"finished at", b"threads on", b"Memory used",
            b"created by takanawa")


def inputs():
    for kind, seed in (("p-1", 14), ("p212121", 79)):
        spec = dict(kind=kind, seed=seed, g=0, u=1, start="0 1", ls=3)
        ins, hkl, _ = ps.synthetic(spec)
        ins = shelxl.edited(ins, drop={"SWAT"}).replace("FVAR", "LIST 4\nDFIX 1.45 .02 C1 C2\nFVAR", 1)
        yield kind + "-list4", ins, hkl
        yield kind + "-list6", ins.replace("LIST 4", "LIST 6\nFMAP 2\nPLAN 10"), hkl
    root = Path(str(Path.home()) + "/claude/takanawa/tests/data/cod")
    for number in ("stage4/2023023", "2243923", "2022811"):
        d = cifref.read_deposit(root / (number + ".cif"))
        ins = shelxl.with_disp(shelxl.edited(d.res_text, drop={"ACTA", "EXTI"}, ls_cycles=2),
                               d.reference.dispersion)
        yield "cod-" + number.split("/")[-1], ins, d.hkl_text


def corrections():
    """The inputs with EXTI and with the inversion twin."""
    sys.path.insert(0, str(HERE.parents[1] / "tests" / "shelxl"))
    import test_exti
    base = ps.survey.micro().replace("L.S. 1", "L.S. 6")
    hkl = test_exti.extinguished_hkl(base)
    ins = base.replace("FVAR .8", "DFIX 1.45 .02 C1 C2\nEXTI .02\nFVAR .8")
    yield "exti-list4", ins.replace("FVAR .8", "LIST 4\nFVAR .8"), hkl
    yield "exti-list6", ins.replace("FVAR .8", "LIST 6\nFMAP 2\nPLAN 10\nFVAR .8"), hkl
    root = Path(str(Path.home()) + "/claude/takanawa/tests/data/cod")
    d = cifref.read_deposit(root / "stage4" / "2023023.cif")
    yield "cod-2023023-exti", shelxl.with_disp(
        shelxl.edited(d.res_text, drop={"ACTA"}, ls_cycles=2), d.reference.dispersion), d.hkl_text
    twin_ins, twin_hkl = probe_twin_synth.case(79, .3, cycles=6)
    yield "twin-list4", twin_ins.replace("FVAR 1.0", "LIST 4\nFVAR 1.0"), twin_hkl
    yield "twin-list6", twin_ins.replace("FVAR 1.0", "LIST 6\nFMAP 2\nPLAN 10\nFVAR 1.0"), twin_hkl


def negative_part():
    """A negative PART, without EXTI or SWAT (the build.py check for SWAT looks at it)."""
    import probe_negative_part_compare as npc
    ins, hkl = npc.case("axis", 3, False, distance=.075)
    yield "negative-part-axis", ins, hkl


def stable(path):
    return b"\n".join(line for line in path.read_bytes().splitlines()
                      if not any(x in line for x in UNSTABLE))


for name, ins, hkl in [*inputs(), *corrections(), *negative_part()]:
    outputs = {}
    for revision, src in (("branch", Path("src").resolve()), ("main", MAIN)):
        d = ROOT / name / revision
        d.mkdir(parents=True, exist_ok=True)
        (d / "t.ins").write_text(ins, encoding="latin-1")
        (d / "t.hkl").write_text(hkl, encoding="latin-1")
        env = os.environ | {"PYTHONPATH": str(src), "OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1"}
        with (d / "stdout").open("w") as out:
            subprocess.run([sys.executable, "-c", "from takanawa import job; job.run('t', threads=1)"],
                           cwd=d, env=env, stdout=out, stderr=subprocess.STDOUT, check=True)
    for ext in ("res", "lst", "fcf"):
        a, b = (stable(ROOT / name / r / ("t." + ext)) for r in ("main", "branch"))
        print(name, ext, "equal" if a == b else "DIFFERENT", len(a), flush=True)
