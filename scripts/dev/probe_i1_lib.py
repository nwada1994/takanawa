"""Helpers for the I-1 probes (docs/findings/i1-final-statistics.md): run shelxl on an edited
.ins and read the statistics of every cycle and of the final structure-factor calculation
from the .lst.

    PYTHONPATH=src env/bin/python scripts/dev/probe_i1_controls.py ...

shelxl goes only through takanawa.dev.shelxl.run (the lock files, -t1, 2g).  Outputs under
out/i1/ (not in git).
"""

from __future__ import annotations

import re
import sys
from dataclasses import dataclass
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))

from takanawa.dev import cifref, compare, shelxl  # noqa: E402

OUT = ROOT / "out" / "i1"
COD = ROOT / "tests" / "data" / "cod"


def cod_cif(stem):
    for d in (COD, COD / "extra"):
        p = d / (stem + ".cif")
        if p.exists():
            return p
    raise FileNotFoundError(stem)


def inputs(stem, ls_cycles=10):
    """(ins, hkl) of a COD structure as test_cod.py makes them (ACTA out, L.S. n), with the
    DISP of shelxl's own CIF added where the .ins has none (cached under out/i1/inputs)."""
    cache = OUT / "inputs" / stem
    cache.mkdir(parents=True, exist_ok=True)
    d = cifref.read_deposit(cod_cif(stem))
    ins = shelxl.edited(d.res_text, drop={"ACTA"}, ls_cycles=ls_cycles)
    hkl = d.hkl_text
    from takanawa.shelx import insfile
    have = {k.upper() for k in insfile.read(ins).disp}
    if any(el.upper() not in have for el in insfile.read(ins).sfac):
        disp_file = cache / "disp.txt"
        if disp_file.exists():
            disp = {}
            for line in disp_file.read_text().splitlines():
                el, a, b = line.split()
                disp[el] = (float(a), float(b))
        else:
            disp = compare.learn_disp(ins, hkl, cache / "disp", stem, mem="2g")
            disp_file.write_text("".join("%s %r %r\n" % (k, *v) for k, v in disp.items()))
        ins = shelxl.with_disp(ins, disp)
    return ins, hkl


@dataclass
class Block:
    cycle: int
    wr2: float
    n: int
    p_refined: int
    p: int
    goof: float
    restrained: float
    n_restraints: int


@dataclass
class Result:
    blocks: list            # one per cycle plus the final calculation (the last one)
    final_wr2: float | None
    final_goof: float | None
    final_restrained: float | None
    r1_gt: float | None
    n_gt: int | None
    r1_all: float | None
    n_all: int | None
    text: str

    @property
    def last_cycle(self):
        return self.blocks[-2] if len(self.blocks) >= 2 else None

    @property
    def final_block(self):
        return self.blocks[-1] if self.blocks else None


_WR2 = re.compile(r"wR2 =\s*([\d.]+) before cycle\s+(\d+) for\s+(\d+) data and\s+(\d+) /\s+(\d+) parameters")
_GOOF = re.compile(r"GooF = S =\s*([\d.]+);\s+Restrained GooF =\s*([\d.]+) for\s+(\d+) restraints")
_FINAL = re.compile(r"wR2 = ([\d.]+), GooF = S = ([\d.]+), Restrained GooF = ([\d.]+) for all data")
_R1 = re.compile(r"R1 = ([\d.]+) for\s+(\d+) Fo > 4sig\(Fo\) and ([\d.]+) for all\s+(\d+) data")


def read_lst(text):
    blocks = []
    cur = None
    for line in text.splitlines():
        m = _WR2.search(line)
        if m:
            cur = [int(m.group(2)), float(m.group(1)), int(m.group(3)), int(m.group(4)),
                   int(m.group(5))]
            continue
        m = _GOOF.search(line)
        if m and cur is not None:
            blocks.append(Block(*cur, float(m.group(1)), float(m.group(2)), int(m.group(3))))
            cur = None
    f = None
    for line in text.splitlines():
        m = _FINAL.search(line)
        if m:
            f = m
    r1 = None
    for line in text.splitlines():
        m = _R1.search(line)
        if m:
            r1 = m
    return Result(
        blocks=blocks,
        final_wr2=float(f.group(1)) if f else None,
        final_goof=float(f.group(2)) if f else None,
        final_restrained=float(f.group(3)) if f else None,
        r1_gt=float(r1.group(1)) if r1 else None, n_gt=int(r1.group(2)) if r1 else None,
        r1_all=float(r1.group(3)) if r1 else None, n_all=int(r1.group(4)) if r1 else None,
        text=text)


def read_groups(lst_text):
    """The two 'Analysis of variance' tables of the final structure-factor calculation: the groups of
    Fc/Fc(max) and the groups of resolution.  Returns {name: (counts, goofs, ks)} (lists), in the order they
    are printed ('fc', 'res'); empty if the .lst has no such table.  The group GooF is printed with three
    decimals and is normalised so that the reflection-weighted mean of its square is the overall
    GooF^2 = sum w D^2 / (n - p) (weighting.py: G^2 = n/(n - p) <w D^2>)."""
    lines = lst_text.splitlines()
    start = None
    for i, line in enumerate(lines):
        if line.strip().startswith("Analysis of variance for reflections employed in refinement"):
            start = i                       # the last one is the final calculation's
    out = {}
    if start is None:
        return out
    name = None
    cur = {}
    for line in lines[start + 1:start + 30]:
        t = line.strip()
        if t.startswith("Fc/Fc(max)"):
            name, cur = "fc", {}
        elif t.startswith("Resolution(A)"):
            name, cur = "res", {}
        elif name and t.startswith("Number in group"):
            cur["counts"] = [int(float(x.rstrip("."))) for x in t.split()[3:]]
        elif name and t.startswith("GooF"):
            cur["goof"] = [float(x) for x in t.split()[1:]]
        elif name and t.startswith("K "):
            cur["k"] = [float(x) for x in t.split()[1:]]
            if len(cur) == 3:
                out[name] = (cur["counts"], cur["goof"], cur["k"])
        elif t.startswith("Recommended weighting"):
            break
    return out


def groups_ss_interval(counts, goofs, n, p, delta=0.0005):
    """The overall ss = GooF^2 (n - p) the groups imply, with every group GooF taken as printed (centre)
    and as the lowest and highest values that print so (+-delta, worst case, rounding not assumed
    independent): (ss, lo, hi).  The denominator is the number of reflections in the groups."""
    c = np.array(counts, float)
    g = np.array(goofs, float)
    N = c.sum()
    mid = (c * g * g).sum() / N * (n - p)
    lo = (c * np.maximum(g - delta, 0.0) ** 2).sum() / N * (n - p)
    hi = (c * (g + delta) ** 2).sum() / N * (n - p)
    return mid, lo, hi


def merged_hkl(ins, hkl):
    """The reflection file with each unique reflection once, as takanawa merges and clips
    them (Fo^2 and sigma to two decimals).  shelxl merges nothing of it again, and a scale
    change of the file leaves sigma alone, which the merging of repeated measurements does
    not (sigma comes from the scatter of Fo^2)."""
    from takanawa import reflections
    from takanawa.shelx import build
    model = build.build(ins)
    raw = reflections.read_hklf4(hkl, build.crystal_symmetry(model.ins))
    fo_sq, _ = reflections.prepare(raw, model.wavelength, reflections.options_for(model))
    lines = []
    for (h, k, l), fo, sg in zip(fo_sq.indices(), fo_sq.data(), fo_sq.sigmas()):
        lines.append("%4d%4d%4d%8.2f%8.2f" % (h, k, l, fo, sg))
    lines.append("   0   0   0    0.00    0.00")
    return "\n".join(lines) + "\n"


def amplified(ins, hkl, f=10):
    """The same problem with Fo^2 f times larger and sigma as it was: D = Fo^2 - K Fc^2 is f
    times larger, so GooF is f times larger (one more printed digit) while wR2 and the weights
    are as before.  For that the weights keep their value: WGHT a/f, b/f**2 (P is f times
    larger, and b multiplies K P), and the osf is sqrt(f) times larger.  R1 is as before.
    Nothing is done to the reflections but the Fo^2 digits (F8.2 keeps them); a negative Fo^2
    would be clipped differently, so the structure should have none below -sigma.  A WGHT
    with c, d, e or f is not handled."""
    out = []
    for line in hkl.split("\n"):
        if len(line) >= 28 and line.strip():
            h, k, l = line[0:4], line[4:8], line[8:12]
            fo, sg = float(line[12:20]), float(line[20:28])
            rest = line[28:]
            if (h, k, l) != ("   0", "   0", "   0"):
                fo = round(fo * f, 2)
                assert abs(fo) < 99999, line
            line = "%s%s%s%8.2f%8.2f%s" % (h, k, l, fo, sg, rest)
        out.append(line)
    hkl2 = "\n".join(out)
    lines = []
    for line in ins.split("\n"):
        u = line.upper()
        if u.startswith("WGHT"):
            parts = line.split()
            a = float(parts[1])
            b = float(parts[2]) if len(parts) > 2 else 0.0
            assert len(parts) <= 3, line
            line = "WGHT %.8f %.10f" % (a / f, b / f ** 2)
        elif u.startswith("FVAR"):
            parts = line.split()
            parts[1] = "%.8f" % (float(parts[1]) * f ** 0.5)
            line = " ".join(parts)
        lines.append(line)
    return "\n".join(lines), hkl2


def rescaled(ins, f):
    """The same problem with Fo^2 and sigma f times larger (the caller writes the reflections) and the osf
    sqrt(f) times larger (K = osf^2 is f times larger).  On the scale of Fc^2, where shelxl's weight is made
    (sigma^2 / K^2 + (a P)^2 + b P with P = (max(Fo^2, 0) + 2 K Fc^2) / (3 K)), nothing changes, so WGHT is as
    it was, and ss = sum w D^2, A, wR2 and GooF are as before; the 0.01 steps of the F8.2 digits of Fo^2 and
    sigma count f^2 times less.  (probe_i1_lib.amplified, in contrast, keeps sigma and makes ss f^2 times
    larger.)  Fc^2 printed by LIST 4 to 0.005 in the units of Fc^2 stays what it is."""
    lines = []
    for line in ins.split("\n"):
        if line.upper().startswith("FVAR"):
            parts = line.split()
            parts[1] = "%.8f" % (float(parts[1]) * f ** 0.5)
            line = " ".join(parts)
        lines.append(line)
    return "\n".join(lines)


def run_shelxl(directory, name, ins, hkl, mem="2g", extra_flags=()):
    d = Path(directory)
    d.mkdir(parents=True, exist_ok=True)
    for suffix in (".res", ".lst", ".fcf", ".cif", ".pdb"):
        (d / (name + suffix)).unlink(missing_ok=True)
    (d / (name + ".ins")).write_text(ins, encoding="latin-1")
    (d / (name + ".hkl")).write_text(hkl, encoding="latin-1")
    shelxl.run(d, name, flags=("-t1", *extra_flags), mem=mem)
    lst = d / (name + ".lst")
    return read_lst(lst.read_text(encoding="latin-1")) if lst.exists() else None


def run_takanawa(directory, name, ins, hkl):
    """takanawa's refine_files on the same input; returns the JobResult."""
    from takanawa import job
    d = Path(directory)
    d.mkdir(parents=True, exist_ok=True)
    (d / (name + ".ins")).write_text(ins, encoding="latin-1")
    (d / (name + ".hkl")).write_text(hkl, encoding="latin-1")
    return job.refine_files(d / (name + ".ins"), strict=False)


def format_result(label, r):
    if r is None:
        return "%-34s (no .lst)" % label
    cyc = r.last_cycle
    fin = r.final_block
    return ("%-34s cycle %2d: wR2 %.4f GooF %.3f (n %d p %d) | final: wR2 %s GooF %s R1 %s/%s" % (
        label, cyc.cycle if cyc else -1, cyc.wr2 if cyc else float("nan"),
        cyc.goof if cyc else float("nan"), cyc.n if cyc else 0, cyc.p if cyc else 0,
        r.final_wr2, r.final_goof, r.r1_gt, r.r1_all))
