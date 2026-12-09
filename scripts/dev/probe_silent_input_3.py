"""Audit of the silent-input paths of stages 3 and 4 (step 29, third audit).

Inputs and results stay in the git-ignored out/silent-input-audit-3.  Run with PYTHONPATH=src and the
main checkout's Python.  No product file changes.

    probe_silent_input_3.py [--shelxl] [--list] [case ...]

Every case is a small synthetic .ins (one of a few structure families) with a few lines added or
replaced.  takanawa runs first (fast); with --shelxl the same input also goes to shelxl through the
project's lock (-t1, 2g).  A case with an `expect` of "error" is a form that spec section 1.2 or 5
says is still refused; the script reports when takanawa accepts it.  shelxl runs are counted in
out/silent-input-audit-3/shelxl_runs.txt.
"""

from __future__ import annotations

import argparse
import io
import json
import os
from pathlib import Path
import re
import sys

for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ[key] = "1"

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "tests/shelxl"))
sys.path.insert(0, str(Path(__file__).resolve().parent))

from takanawa import job                                    # noqa: E402
from takanawa.dev import shelxl                              # noqa: E402
from takanawa.shelx import insfile, policy                   # noqa: E402

import probe_silent_input as first                           # noqa: E402
import probe_twin_synth                                      # noqa: E402

OUT = ROOT / "out/silent-input-audit-3"
RUNS = OUT / "shelxl_runs.txt"


# ----------------------------------------------------------------------------------------------
# structure families

def atom(name, sfac, xyz, sof="11", u=None):
    """An atom line; u is one number (isotropic) or six (U11 U22 U33 U23 U13 U12) as text."""
    u = u if u is not None else ["0.03"]
    if not isinstance(u, (list, tuple)):
        u = [u]
    fields = ["%s %d %s %s %s" % (name, sfac, *[("%.6f" % v) if not isinstance(v, str) else v
                                                for v in xyz]), sof]
    if len(u) == 1:
        return " ".join(fields + list(u))
    return " ".join(fields + list(u[:2])) + " =\n " + " ".join(u[2:])


def aniso(i):
    """The six Uij of the i-th atom of the micro family."""
    return ["%.6f" % v for v in (.025 + i*.003, .035 + i*.002, .045 - i*.002,
                                 .002 + i*.001, .003 - i*.001, -.001 + i*.001)]


MICRO_SITES = [(2, 2, 2), (3.45, 2, 2), (4.25, 3.2, 2.18),
               (5.5, 3.1, 2), (4.25, 4.6, 2.5), (6, 5, 5)]


def micro_atoms(sof="11", special=None):
    out = []
    for i, site in enumerate(MICRO_SITES):
        frac = tuple(v/d for v, d in zip(site, (14, 15, 16)))
        out.append(dict(name=("C" if i < 5 else "O") + str(i + 1), sfac=1 if i < 5 else 2,
                        xyz=frac, sof=sof, u=aniso(i)))
    return out


def swat_hkl(fam, g=0.3, u=3.0):
    """The family's data with the intensities multiplied by A^2 of SWAT g U (shelxl's form, d limited
    to 6.5 A for the cycle), so that a refinement with SWAT has a g to find."""
    key = (fam.name, g, u)
    if key in _swat_cache:
        return _swat_cache[key]
    from takanawa import swat as swat_module
    from takanawa.shelx import build
    uc = build.build(fam.text(ls=0)).xray_structure.unit_cell()
    rows, indices = [], []
    for line in fam.hkl().splitlines():
        parts = line.split()
        if len(parts) >= 5 and tuple(parts[:3]) != ("0", "0", "0"):
            rows.append((tuple(int(x) for x in parts[:3]), float(parts[3]), float(parts[4])))
            indices.append(rows[-1][0])
    s_sq = swat_module.s_squared(uc, indices, True)
    a, _, _ = swat_module.multipliers(s_sq, g, u)
    out = ["%4d%4d%4d%8.2f%8.2f" % (*h, i * k * k, sg * k * k) for (h, i, sg), k in zip(rows, a)]
    out.append("   0   0   0    0.00    0.00")
    _swat_cache[key] = "\n".join(out) + "\n"
    return _swat_cache[key]


_swat_cache = {}
_data_cache = {}


def twin_hkl(fam, fraction=0.3, replace=(), d_min=1.2, seed=5):
    """Intensities (1 - x) I(h) + x I(-h) of the family's model (with the `replace` edits, e.g. an
    anomalous DISP), with 3 % noise: data of an inversion twin."""
    import random
    from cctbx import miller
    from cctbx.array_family import flex
    from takanawa.shelx import build
    key = ("twin", fam.name, fraction, tuple(replace), d_min, seed)
    if key in _data_cache:
        return _data_cache[key]
    text = fam.text(ls=0, replace=list(replace))
    xs = build.build(text).xray_structure
    indices = xs.build_miller_set(anomalous_flag=True, d_min=d_min).indices()
    both = flex.miller_index(list(indices) + [tuple(-v for v in h) for h in indices])
    ms = miller.set(xs.crystal_symmetry(), both, anomalous_flag=True)
    fc = ms.structure_factors_from_scatterers(xs, algorithm="direct").f_calc().norm().data()
    n = len(indices)
    inten = [(1 - fraction) * fc[i] + fraction * fc[n + i] for i in range(n)]
    scale = 3000.0 / max(inten)
    rng = random.Random(seed)
    lines = []
    for h, value in zip(indices, inten):
        value *= scale
        sigma = .03 * abs(value) + 2
        lines.append("%4d%4d%4d%8.2f%8.2f" % (*h, value + rng.gauss(0, sigma), sigma))
    lines.append("   0   0   0    0.00    0.00")
    _data_cache[key] = "\n".join(lines) + "\n"
    return _data_cache[key]


def exti_hkl(fam, x=0.05, replace=(), d_min=1.2, seed=7):
    """Data of the family's model with SHELXL's extinction (1 + 0.001 x Fc^2 lambda^3 / sin 2 theta)^-1/4
    on the amplitude, with 3 % noise (the model scale of the data is that of Fc^2 itself)."""
    import math
    import random
    from takanawa.shelx import build
    key = ("exti", fam.name, x, tuple(replace), d_min, seed)
    if key in _data_cache:
        return _data_cache[key]
    text = fam.text(ls=0, replace=list(replace))
    xs = build.build(text).xray_structure
    fc = xs.structure_factors(d_min=d_min, algorithm="direct").f_calc()
    inten = fc.as_intensity_array()
    uc = xs.unit_cell()
    lam = 0.71073
    k = 3000.0 / max(inten.data())
    rng = random.Random(seed)
    lines = []
    for h, v in zip(inten.indices(), inten.data()):
        sin_theta = lam / (2 * uc.d(h))
        sin2 = math.sin(2 * math.asin(sin_theta))
        m = (1 + 0.001 * x * v * lam ** 3 / max(sin2, 1e-6)) ** -0.5
        value = k * v * m
        sigma = .03 * abs(value) + 2
        lines.append("%4d%4d%4d%8.2f%8.2f" % (*h, value + rng.gauss(0, sigma), sigma))
    lines.append("   0   0   0    0.00    0.00")
    _data_cache[key] = "\n".join(lines) + "\n"
    return _data_cache[key]


def ring_atoms(n, d, sof="11", u=("0.04",), center=(3.0, 4.0, 5.0), tilt=(20, 30), noise=0.01, seed=3, prefix="C1"):
    """A regular n-ring of carbon atoms, tilted off the axes and with a little noise; the cell is that of
    the micro family (P-1).  The centre must not be a centre of symmetry: a ring centred on (7, 7.5, 8)
    overlaps its own inversion image (the first version of this audit made that mistake)."""
    import math
    import random
    rng = random.Random(seed)
    ax, ay = (math.radians(t) for t in tilt)
    r = d / (2 * math.sin(math.pi / n))
    out = []
    for k in range(n):
        a = 2 * math.pi * k / n
        x, y, z = r * math.cos(a), r * math.sin(a), 0.0
        y, z = y * math.cos(ax) - z * math.sin(ax), y * math.sin(ax) + z * math.cos(ax)
        x, z = x * math.cos(ay) + z * math.sin(ay), -x * math.sin(ay) + z * math.cos(ay)
        cart = [c + o + rng.uniform(-noise, noise) for c, o in zip(center, (x, y, z))]
        out.append(dict(name="%s%d" % (prefix, k + 1), sfac=1, sof=sof, u=list(u),
                        xyz=tuple(v / dd for v, dd in zip(cart, (14, 15, 16)))))
    return out


def patch(atoms, name, **kw):
    """The atom list with the atom `name` changed (dict keys: sfac, xyz, sof, u)."""
    out = []
    for a in atoms:
        if not isinstance(a, str) and a["name"] == name:
            a = dict(a, **kw)
        out.append(a)
    assert any(not isinstance(a, str) and a["name"] == name for a in atoms), name
    return out


class Family:
    """header lines, atom dicts, HKL for a structure; `make` builds the .ins text."""

    def __init__(self, name, header, atoms, tail=("HKLF 4", "END", "")):
        self.name, self.header, self.atoms, self.tail = name, list(header), atoms, list(tail)
        self._hkl = None

    def text(self, extra=(), atoms=None, replace=(), pre_atoms=(), fvar=None, ls=None, post=()):
        """The .ins: `extra` lines go before FVAR, `pre_atoms` between FVAR and the atoms,
        `post` before HKLF; `replace` is a list of (old, new) substring edits of the result."""
        lines = []
        for h in self.header:
            if h.startswith("FVAR") and fvar is not None:
                h = "FVAR " + fvar
            if h.startswith("L.S.") and ls is not None:
                h = "L.S. %d" % ls
            if h.startswith("FVAR"):
                lines.extend(extra)
            lines.append(h)
        lines.extend(pre_atoms)
        for a in (atoms if atoms is not None else self.atoms):
            if isinstance(a, str):
                lines.append(a)
            else:
                lines.append(atom(a["name"], a["sfac"], a["xyz"], a.get("sof", "11"), a["u"]))
        lines.extend(post)
        lines.extend(self.tail)
        text = "\n".join(lines)
        for old, new in replace:
            assert old in text, (old, text)
            text = text.replace(old, new)
        return text

    def hkl(self, d_min=1.2, seed=17):
        if self._hkl is None:
            self._hkl = first.probe.hkl_text(self.text(ls=0), d_min=d_min, seed=seed)
        return self._hkl


def micro_header(ls=6, latt=1, symm=(), sfac="C O H", unit="10 2 0", fvar=".8 .6", wght=True):
    h = ["TITL silent input audit 3", "CELL .71073 14 15 16 90 90 90",
         "ZERR 2 .001 .001 .001 0 0 0", "LATT %d" % latt, *symm, "SFAC " + sfac,
         "DISP C 0 0 0", "DISP O 0 0 0", "DISP H 0 0 0"]
    if "S" in sfac.split():
        h.append("DISP S 0 0 0")
    h += ["UNIT " + unit, "L.S. %d" % ls]
    if wght:
        h.append("WGHT .03 .5")
    h.append("FVAR " + fvar)
    return h


def fam_micro():
    return Family("micro", micro_header(), micro_atoms())


P2_SITES = [(0, 2, 0), (1.4, 2.2, .5), (2.6, 3.0, .9), (3.9, 3.4, 1.5), (5.0, 4.4, 1.7), (6.1, 5.0, 2.5)]


def p2_atoms(c1_special=True):
    """A chain with C1 on the two-fold axis (x = z = 0 of P2 with the unique axis b)."""
    out = micro_atoms()
    for i, (a, site) in enumerate(zip(out, P2_SITES)):
        a["xyz"] = tuple(v/d for v, d in zip(site, (14, 15, 16)))
    if c1_special:
        out[0]["sof"] = "10.5"
        out[0]["u"] = ["0.025", "0.035", "0.045", "0", "0.001", "0"]
    return out


def fam_p2():
    """P2 (unique axis b), LATT -1: C1 on the two-fold axis, the others general."""
    return Family("p2", micro_header(latt=-1, symm=["SYMM -X,Y,-Z"]), p2_atoms())


def fam_p2m():
    """P2/m: C1 at the origin (2/m), the others general."""
    atoms = p2_atoms()
    atoms[0]["xyz"] = (0, 0, 0)
    atoms[0]["sof"] = "10.25"
    atoms[0]["u"] = ["0.025", "0.035", "0.045", "0", "0.001", "0"]
    return Family("p2m", micro_header(latt=1, symm=["SYMM -X,Y,-Z"]), atoms)


def fam_p2_general():
    """The P2 chain with no atom on the axis (same cell and symmetry)."""
    atoms = p2_atoms(False)
    atoms[0]["xyz"] = (0.05, 2/15, 0.05)
    return Family("p2g", micro_header(latt=-1, symm=["SYMM -X,Y,-Z"]), atoms)


def fam_p2a():
    """P2 with the unique axis a: C1 on the axis (y = z = 0)."""
    atoms = p2_atoms()
    atoms[0]["xyz"] = (2/14, 0, 0)
    atoms[0]["u"] = ["0.025", "0.035", "0.045", "0.001", "0", "0"]
    return Family("p2a", micro_header(latt=-1, symm=["SYMM X,-Y,-Z"]), atoms)


def fam_pm():
    """Pm (mirror perpendicular to b): C1 on the mirror (y = 0)."""
    atoms = p2_atoms()
    atoms[0]["xyz"] = (0.1, 0, 0.1)
    atoms[0]["sof"] = "10.5"
    atoms[0]["u"] = ["0.025", "0.035", "0.045", "0", "0.001", "0"]
    return Family("pm", micro_header(latt=-1, symm=["SYMM X,-Y,Z"]), atoms)


def fam_p1_noncentric():
    return Family("p1nc", micro_header(latt=-1), micro_atoms())


def fam_twin():
    """P212121, S C O atoms, isotropic, anomalous S (probe_twin_synth); the BASF/TWIN lines are removed
    from the base and added by the cases."""
    ins, hkl = probe_twin_synth.case(79, .3, cycles=6)
    ins = ins.replace("TWIN\nBASF 0.2\n", "")
    lines = ins.split("\n")
    i = lines.index("FVAR 1.0")
    j = lines.index("HKLF 4")
    fam = Family("twin", lines[:i + 1], lines[i + 1:j])
    fam._hkl = hkl
    return fam


FAMILIES = {"micro": fam_micro, "p2": fam_p2, "p2m": fam_p2m, "p2g": fam_p2_general, "p2a": fam_p2a, "pm": fam_pm, "p1nc": fam_p1_noncentric, "twin": fam_twin}
_cache = {}


def family(name):
    if name not in _cache:
        _cache[name] = FAMILIES[name]()
    return _cache[name]


# ----------------------------------------------------------------------------------------------
# running

def digest(row):
    keys = ("outcome", "n_restraints", "res_count", "goof", "wr2", "n_data", "errors", "diagnostics")
    return {k: row.get(k) for k in keys if k in row}


def run_takanawa(directory, text, hkl):
    d = directory / "takanawa"
    d.mkdir(parents=True, exist_ok=True)
    for path in d.glob("t.*"):
        path.unlink()
    (d / "t.ins").write_text(text, encoding="latin-1")
    (d / "t.hkl").write_text(hkl, encoding="latin-1")
    stream = io.StringIO()
    code = job.run(str(d / "t"), threads=1, stream=stream)
    stdout = stream.getvalue()
    (d / "stdout.txt").write_text(stdout)
    row = first.summarize(d, stdout)
    row["returncode"] = code
    row["finished"] = "Total elapsed time:" in stdout
    row["outcome"] = ("refinement" if row["res_nonempty"] and row["goof"] is not None
                      else "rejected_or_incomplete")
    return row


def run_shelxl(directory, text, hkl):
    d = directory / "shelxl"
    d.mkdir(parents=True, exist_ok=True)
    for path in d.glob("t.*"):
        path.unlink()
    (d / "t.ins").write_text(text, encoding="latin-1")
    (d / "t.hkl").write_text(hkl, encoding="latin-1")
    result = shelxl.run(d.resolve(), "t", flags=("-t1",), mem="2g", timeout=300)
    stdout = result.stdout + result.stderr
    (d / "stdout.txt").write_text(stdout)
    with open(RUNS, "a") as f:
        f.write(directory.name + "\n")
    row = first.summarize(d, stdout)
    row["returncode"] = result.returncode
    row["finished"] = "Total elapsed time:" in stdout
    row["outcome"] = ("refinement" if row["res_nonempty"] and row["goof"] is not None
                      else "rejected_or_incomplete")
    return row


def run_case(name, case, with_shelxl):
    fam = family(case["family"])
    text = case["text"]
    if any(len(line) > 80 for line in text.splitlines()):
        raise ValueError("line over 80 characters in " + name)
    hkl = case.get("hkl") or fam.hkl()
    d = OUT / name
    d.mkdir(parents=True, exist_ok=True)
    result_path = d / "result.json"
    row = dict(case=name, family=case["family"], expect=case.get("expect"), note=case.get("note", ""))
    row["takanawa"] = run_takanawa(d, text, hkl)
    if with_shelxl:
        row["shelxl"] = run_shelxl(d, text, hkl)
    elif result_path.exists():
        old = json.loads(result_path.read_text())
        if "shelxl" in old:
            row["shelxl"] = old["shelxl"]
    result_path.write_text(json.dumps(row, indent=1) + "\n")
    return row


def one_line(row):
    t = row["takanawa"]
    s = row.get("shelxl")
    msg = "%-34s exp=%-7s tak=%-8s" % (row["case"], row.get("expect"), t["outcome"][:8])
    if t["outcome"] == "refinement":
        msg += " restr=%s goof=%s" % (t.get("n_restraints"), t.get("goof"))
    else:
        d = [x for x in t["diagnostics"] if "**" in x][:1]
        msg += " | %s" % (d[0].strip()[:110] if d else "")
    if s is not None:
        msg += "\n%-34s %-11s shx=%-8s" % ("", "", s["outcome"][:8])
        if s["outcome"] == "refinement":
            msg += " restr=%s goof=%s" % (s.get("n_restraints"), s.get("goof"))
        else:
            d = [x for x in s["errors"]][:1] or [x for x in s["diagnostics"]][:1]
            msg += " | %s" % (str(d[0]).strip()[:110] if d else "")
    return msg


# ----------------------------------------------------------------------------------------------
# cases

def cases_stage4_forms(add):
    """`expect` is "error" for a form the spec still refuses, "accept" for a verified form, "?" for
    a combination the spec does not name."""
    m = family("micro")

    # ---- stage 4: forms that stay errors (spec 1.2, 5) ----------------------------------------
    for name, line in [("s4_twst", "TWST"), ("s4_abin", "ABIN"), ("s4_list3", "LIST 3"),
                       ("s4_list1", "LIST 1"), ("s4_list5", "LIST 5"), ("s4_list_bare", "LIST"),
                       ("s4_merg0", "MERG 0"), ("s4_merg1", "MERG 1"), ("s4_merg4", "MERG 4"),
                       ("s4_merg5", "MERG 5"), ("s4_merg27", "MERG 2.7"),
                       ("s4_omit_s", "OMIT 3 180"), ("s4_omit_s1", "OMIT 1"), ("s4_omit_s_float", "OMIT .5 90"),
                       ("s4_omit_atom", "OMIT C1"), ("s4_omit_four", "OMIT 1 2 3 4"),
                       ("s4_wght_c", "WGHT .03 .5 .1"), ("s4_wght_d", "WGHT .03 .5 0 .1"),
                       ("s4_wght_e", "WGHT .03 .5 0 0 .1"), ("s4_wght_f", "WGHT .03 .5 0 0 0 .5"),
                       ("s4_wght_seven", "WGHT .03 .5 0 0 0 .3333 7"),
                       ("s4_sfac_long", "SFAC C 2.31 20.8 1.02 10.2 1.59 .568 .865 51.65 .2156 0 0 0 .77 12.011"),
                       ("s4_include", "+other.ins"), ("s4_include_mid", "REM x\n+other.ins")]:
        add(name, "micro", "error", extra=[line])
    add("s4_hklf5", "micro", "error", replace=[("HKLF 4", "HKLF 5")])
    add("s4_hklf3", "micro", "error", replace=[("HKLF 4", "HKLF 3")])
    add("s4_hklf_neg4", "micro", "error", replace=[("HKLF 4", "HKLF -4")])
    add("s4_hklf_4p5", "micro", "error", replace=[("HKLF 4", "HKLF 4.5")])
    add("s4_hklf_matrix_swap", "micro", "error", replace=[("HKLF 4", "HKLF 4 1 0 1 0 0 0 1 1 0 0")])
    add("s4_hklf_matrix_neg", "micro", "error", replace=[("HKLF 4", "HKLF 4 1 -1 0 0 0 1 0 0 0 1")])
    add("s4_hklf_matrix_scaled", "micro", "error", replace=[("HKLF 4", "HKLF 4 1 2 0 0 0 1 0 0 0 1")])
    add("s4_hklf_matrix_identity", "micro", "accept", replace=[("HKLF 4", "HKLF 4 1 1 0 0 0 1 0 0 0 1")])
    add("s4_hklf_matrix_id_sm", "micro", "?", note="identity matrix and sm", replace=[("HKLF 4", "HKLF 4 1 1 0 0 0 1 0 0 0 1 .5")])
    add("s4_hklf_matrix_id_sm_m", "micro", "error", replace=[("HKLF 4", "HKLF 4 1 1 0 0 0 1 0 0 0 1 .5 1")])
    add("s4_hklf_matrix_short", "micro", "error", replace=[("HKLF 4", "HKLF 4 1 1 0 0")])
    add("s4_hklf_s2", "micro", "accept", replace=[("HKLF 4", "HKLF 4 2")])
    add("s4_hklf_s0", "micro", "?", replace=[("HKLF 4", "HKLF 4 0")])
    add("s4_hklf_sneg", "micro", "?", replace=[("HKLF 4", "HKLF 4 -1")])
    add("s4_hklf_plain_float", "micro", "accept", replace=[("HKLF 4", "HKLF 4.0")])
    add("s4_wght_only_a", "micro", "?", note="WGHT with one number", replace=[("WGHT .03 .5", "WGHT .05")])
    add("s4_wght_f_tiny", "micro", "?", note="f within tolerance of 1/3",
        replace=[("WGHT .03 .5", "WGHT .03 .5 0 0 0 .33339")])
    add("s4_omit_neg", "micro", "accept", extra=["OMIT -3 180"])
    add("s4_omit_hkl", "micro", "accept", extra=["OMIT 1 0 0"])
    add("s4_omit_hkl_float", "micro", "?", note="OMIT with a non-integer h", extra=["OMIT 1.5 0 0"])
    add("s4_omit_zero", "micro", "accept", extra=["OMIT 0"])
    add("s4_merg3", "micro", "accept", extra=["MERG 3"])
    add("s4_list4", "micro", "accept", extra=["LIST 4"])
    add("s4_list6", "micro", "accept", extra=["LIST 6"])
    add("s4_list4_mult", "micro", "accept", extra=["LIST 4 5"])
    add("s4_list_float", "micro", "?", note="LIST 4.5", extra=["LIST 4.5"])


def cases_stage4_features(add):
    def addf(name, fam, expect, **kw):
        kw.setdefault("fvar", ".8")
        if name.startswith("sw_") and "hkl" not in kw:
            kw["hkl"] = swat_hkl(family(fam))
        if name.startswith("sw_") and name != "sw_base" and kw.get("extra", [""])[0] == "SWAT":
            kw["extra"] = ["SWAT .3 3", *kw["extra"][1:]]
        add(name, fam, expect, **kw)

    """TWIN/BASF, EXTI, SWAT: the boundaries of the verified forms and their pairs."""
    INV = "TWIN -1 0 0 0 -1 0 0 0 -1"
    anom = [("DISP C 0 0 0", "DISP C .0033 .0016 0"), ("DISP O 0 0 0", "DISP O .0106 .006 0")]

    # ---- inversion twin (family twin: P212121, isotropic, anomalous S) -----------------------
    add("tw_base", "twin", "accept", extra=["TWIN", "BASF 0.2"])
    add("tw_nobasf", "twin", "accept", extra=["TWIN"])
    add("tw_n2", "twin", "accept", extra=[INV + " 2", "BASF 0.2"])
    add("tw_matrix_only", "twin", "accept", extra=[INV, "BASF 0.2"])
    add("tw_n2_float", "twin", "?", extra=["TWIN -1.0 0.0 0.0 0.0 -1.0 0.0 0.0 0.0 -1.0 2.0", "BASF 0.2"])
    add("tw_centric", "twin", "error", extra=["TWIN", "BASF 0.2"], replace=[("LATT -1", "LATT 1")])
    add("tw_ls0", "twin", "error", extra=["TWIN", "BASF 0.2"], ls=0)
    add("tw_merg3", "twin", "error", extra=["TWIN", "BASF 0.2", "MERG 3"])
    add("tw_twice", "twin", "error", extra=["TWIN", "TWIN", "BASF 0.2"])
    add("tw_basf2", "twin", "error", extra=["TWIN", "BASF 0.2 0.1"])
    add("tw_basf_high", "twin", "error", extra=["TWIN", "BASF 1.2"])
    add("tw_basf_neg", "twin", "error", extra=["TWIN", "BASF -0.2"])
    add("tw_basf_lines", "twin", "error", extra=["TWIN", "BASF 0.2", "BASF 0.1"])
    add("tw_basf_only", "twin", "error", extra=["BASF 0.2"])
    add("tw_basf_word", "twin", "error", extra=["TWIN", "BASF X"])
    add("tw_n4", "twin", "error", extra=[INV + " 4", "BASF 0.2 0.1 0.1"])
    add("tw_axis", "twin", "error", extra=["TWIN 1 0 0 0 -1 0 0 0 -1", "BASF 0.2"])
    add("tw_short_matrix", "twin", "error", extra=["TWIN -1 0 0 0 -1", "BASF 0.2"])
    add("tw_exti", "twin", "accept", extra=["TWIN", "BASF 0.2", "EXTI 0.01"])
    add("tw_exti_nobasf", "twin", "error", extra=["TWIN", "EXTI 0.01"])
    add("tw_swat", "twin", "error", extra=["TWIN", "BASF 0.2", "SWAT"])
    add("tw_exyz", "twin", "error", extra=["TWIN", "BASF 0.2", "EXYZ O2 C3"])
    add("tw_same", "twin", "error", extra=["TWIN", "BASF 0.2", "SAME C3 > O7"])
    add("tw_chiv", "twin", "error", extra=["TWIN", "BASF 0.2", "CHIV 0 .1 C3"])
    add("tw_xnpd", "twin", "error", extra=["TWIN", "BASF 0.2", "XNPD .001"])
    add("tw_cgls", "twin", "error", extra=["TWIN", "BASF 0.2"], replace=[("L.S. 6", "CGLS 6")])
    add("tw_dfix", "twin", "accept", extra=["TWIN", "BASF 0.2", "DFIX 2.0 .05 S1 O2"])
    add("tw_dang", "twin", "accept", extra=["TWIN", "BASF 0.2", "DANG 2.0 .05 S1 O2"])
    add("tw_isor", "twin", "accept", extra=["TWIN", "BASF 0.2", "ISOR .1 .2 S1 O2"])
    add("tw_eadp", "twin", "accept", extra=["TWIN", "BASF 0.2", "EADP S1 S5"])
    add("tw_damp", "twin", "accept", extra=["TWIN", "BASF 0.2", "DAMP 5 10"])
    add("tw_fmap", "twin", "accept", extra=["TWIN", "BASF 0.2", "FMAP 2", "PLAN 5"])
    add("tw_fmap4", "twin", "error", extra=["TWIN", "BASF 0.2", "FMAP 4", "PLAN 5"])
    add("tw_plan_only", "twin", "?", extra=["TWIN", "BASF 0.2", "PLAN 5"])
    add("tw_list6", "twin", "accept", extra=["TWIN", "BASF 0.2", "LIST 6"])
    add("tw_site_fv", "twin", "error", extra=["TWIN", "BASF 0.2"], fvar="1.0 .6",
        replace=[("S1 3 0.02974 0.10990 0.72576", "S1 3 0.02974 0.10990 20.72576")])
    add("tw_u_fv", "twin", "error", extra=["TWIN", "BASF 0.2"], fvar="1.0 .6",
        replace=[("S1 3 0.02974 0.10990 0.72576 11.00000 0.03", "S1 3 0.02974 0.10990 0.72576 11.00000 20.03")])
    add("tw_occ_fv", "twin", "accept", extra=["TWIN", "BASF 0.2"], fvar="1.0 .9",
        replace=[("O7 2 0.46643 0.17585 0.03295 11.00000", "O7 2 0.46643 0.17585 0.03295 21.00000")])
    add("tw_sump", "twin", "accept", extra=["TWIN", "BASF 0.2", "SUMP 1 .01 1 2"])
    add("tw_sump_fvar", "twin", "error", extra=["TWIN", "BASF 0.2", "SUMP 1 .01 1 2"], fvar="1.0 .9")
    add("tw_sump_coef", "twin", "error", extra=["TWIN", "BASF 0.2", "SUMP 1 .01 2 2"])
    add("tw_part", "twin", "?", note="PART with an inversion twin",
        replace=[("O7 2 0.46643", "PART 1\nO7 2 0.46643")], extra=["TWIN", "BASF 0.2"])
    add("tw_conn", "twin", "?", extra=["TWIN", "BASF 0.2", "CONN 0 S1"])
    add("tw_bind", "twin", "?", extra=["TWIN", "BASF 0.2", "BIND S1 O2"])
    add("tw_omit", "twin", "?", extra=["TWIN", "BASF 0.2", "OMIT -3 100"])
    add("tw_shel", "twin", "?", extra=["TWIN", "BASF 0.2", "SHEL 10 1.2"])
    add("tw_hklf_s", "twin", "?", extra=["TWIN", "BASF 0.2"], replace=[("HKLF 4", "HKLF 4 .5")])
    add("tw_temp", "twin", "?", extra=["TWIN", "BASF 0.2", "TEMP -100"])
    add("tw_bond", "twin", "accept", extra=["TWIN", "BASF 0.2", "BOND"])
    add("tw_anis", "twin", "?", extra=["TWIN", "BASF 0.2", "ANIS S1"])
    add("tw_defs", "twin", "?", extra=["TWIN", "BASF 0.2", "DEFS .02 .04 .01 .04 1", "DFIX 2.0 S1 O2"])

    # ---- the same pairs with non-centrosymmetric P1 or P2 and anisotropic atoms ---------------
    p1 = family("p1nc")
    m = family("micro")
    add("tw_p1_aniso", "p1nc", "?", note="anisotropic atoms, P1", extra=["TWIN", "BASF 0.2"], replace=anom)
    add("tw_p2_special", "p2", "?", note="atom on the two-fold axis with an inversion twin",
        extra=["TWIN", "BASF 0.2"], replace=anom)
    add("tw_p2_special_dfix", "p2", "?", extra=["TWIN", "BASF 0.2", "DFIX 1.5 .02 C1 C2"], replace=anom)
    add("tw_p1_hfix23", "p1nc", "?", note="HFIX 23 with an inversion twin and aniso parent",
        extra=["TWIN", "BASF 0.2", "HFIX 23 C2"], replace=anom)
    add("tw_p1_eadp_aniso", "p1nc", "?", extra=["TWIN", "BASF 0.2", "EADP C1 C2"], replace=anom)
    add("tw_p1_partfix_u", "p1nc", "error", extra=["TWIN", "BASF 0.2"], replace=anom,
        atoms=patch(p1.atoms, "C1", u=["0.025", "0.035", "0.045", "10.002", "0.003", "-0.001"]))
    add("tw_p1_partfix_xyz", "p1nc", "error", extra=["TWIN", "BASF 0.2"], replace=anom,
        atoms=patch(p1.atoms, "C1", xyz=("10.142857", "0.133333", "0.125")))

    # ---- general twins (family twinA: P212121 pseudo-tetragonal; twinB: P-1 gamma 60) ---------
    # (cells and laws are set below through `replace`; data are those of the untwinned model)
    TWA = "TWIN 0 1 0 1 0 0 0 0 -1"
    cellA = ("CELL 0.71073 6.308 8.146 6.466 90.0 90.0 90.0", "CELL 0.71073 7.0 7.0 6.466 90.0 90.0 90.0")
    add("twa_base", "twin", "accept", extra=[TWA, "BASF 0.2"], replace=[cellA])
    add("twa_n_minus4", "twin", "accept", extra=[TWA + " -4", "BASF 0.2 0.1 0.1"], replace=[cellA])
    add("twa_no_basf", "twin", "accept", extra=[TWA], replace=[cellA])
    add("twa_a_ne_b", "twin", "error", extra=[TWA, "BASF 0.2"])
    add("twa_gamma", "twin", "error", extra=[TWA, "BASF 0.2"],
        replace=[("CELL 0.71073 6.308 8.146 6.466 90.0 90.0 90.0", "CELL 0.71073 7.0 7.0 6.466 90.0 90.0 91.0")])
    add("twa_swapped_symm", "twin", "error", extra=[TWA, "BASF 0.2"], replace=[cellA,
        ("SYMM X+1/2,-Y+1/2,-Z", "SYMM X,-Y,-Z")])
    add("twa_other_matrix", "twin", "error", extra=["TWIN 0 -1 0 -1 0 0 0 0 -1", "BASF 0.2"], replace=[cellA])
    add("twa_dfix", "twin", "error", extra=[TWA, "BASF 0.2", "DFIX 2.0 .05 S1 O2"], replace=[cellA])
    add("twa_exti", "twin", "accept", extra=[TWA, "BASF 0.2", "EXTI 0.01"], replace=[cellA])
    add("twa_swat", "twin", "error", extra=[TWA, "BASF 0.2", "SWAT"], replace=[cellA])
    add("twa_occ_fv", "twin", "error", extra=[TWA, "BASF 0.2"], fvar="1.0 .9",
        replace=[cellA, ("O7 2 0.46643 0.17585 0.03295 11.00000", "O7 2 0.46643 0.17585 0.03295 21.00000")])
    add("twa_sump3", "twin", "?", extra=[TWA + " 3", "BASF 0.2 0.1", "SUMP 1 .01 1 2 1 3"], replace=[cellA])
    add("twa_fmap", "twin", "error", extra=[TWA, "BASF 0.2", "FMAP 2", "PLAN 5"], replace=[cellA])
    add("twa_list6", "twin", "?", extra=[TWA, "BASF 0.2", "LIST 6"], replace=[cellA])
    add("twa_merg3", "twin", "error", extra=[TWA, "BASF 0.2", "MERG 3"], replace=[cellA])
    add("twa_ls0", "twin", "error", extra=[TWA, "BASF 0.2"], replace=[cellA], ls=0)
    add("twa_basf_sum_over1", "twin", "error", extra=[TWA + " 3", "BASF 0.7 0.7"], replace=[cellA])

    # ---- EXTI ---------------------------------------------------------------------------------
    addf("ex_base", "micro", "accept", extra=["EXTI 0.01"])
    addf("ex_empty", "micro", "accept", extra=["EXTI"])
    addf("ex_neg", "micro", "accept", extra=["EXTI -0.1"])
    addf("ex_exp", "micro", "?", note="exponent in EXTI", extra=["EXTI 1e-2"])
    addf("ex_two_numbers", "micro", "error", extra=["EXTI 0.1 0.2"])
    addf("ex_twice", "micro", "error", extra=["EXTI 0.1", "EXTI 0.2"])
    addf("ex_word", "micro", "error", extra=["EXTI x"])
    addf("ex_big", "micro", "?", extra=["EXTI 5"])
    addf("ex_ls0", "micro", "accept", extra=["EXTI 0.01"], ls=0)
    addf("ex_ls0_osf1", "micro", "error", extra=["EXTI 0.01"], ls=0, fvar="1.0")
    addf("ex_fvar", "micro", "error", fvar=".8 .6", extra=["EXTI 0.01"])
    addf("ex_p1nc", "p1nc", "accept", extra=["EXTI 0.01"], fvar=".8")
    addf("ex_sump", "micro", "error", fvar=".8 .6", extra=["EXTI 0.01", "SUMP 1 .01 1 2"])
    addf("ex_same", "micro", "error", extra=["EXTI 0.01", "SAME C1 C2"], fvar=".8")
    addf("ex_xnpd", "micro", "error", extra=["EXTI 0.01", "XNPD .001"], fvar=".8")
    addf("ex_exyz", "micro", "error", extra=["EXTI 0.01", "EXYZ C1 C2"], fvar=".8")
    addf("ex_cgls", "micro", "error", extra=["EXTI 0.01"], replace=[("L.S. 6", "CGLS 6")], fvar=".8")
    addf("ex_swat", "micro", "error", extra=["EXTI 0.01", "SWAT"], fvar=".8")
    addf("ex_dfix", "micro", "accept", extra=["EXTI 0.01", "DFIX 1.5 .02 C1 C2"], fvar=".8")
    addf("ex_eadp", "micro", "accept", extra=["EXTI 0.01", "EADP C1 C2"], fvar=".8")
    addf("ex_damp", "micro", "accept", extra=["EXTI 0.01", "DAMP 5 10"], fvar=".8")
    addf("ex_fmap", "micro", "accept", extra=["EXTI 0.01", "FMAP 2", "PLAN 5"], fvar=".8")
    addf("ex_fmap3", "micro", "error", extra=["EXTI 0.01", "FMAP 3", "PLAN 5"], fvar=".8")
    addf("ex_hfix23", "micro", "accept", extra=["EXTI 0.01", "HFIX 23 C2"], fvar=".8")
    addf("ex_hfix_more", "micro", "?", note="HFIX with two atoms", extra=["EXTI 0.01", "HFIX 23 C2 C3"], fvar=".8")
    addf("ex_hfix93", "micro", "error", extra=["EXTI 0.01", "HFIX 93 C2"], fvar=".8")
    addf("ex_part", "micro", "?", note="plain PART with EXTI", extra=["EXTI 0.01"], fvar=".8",
        replace=[("C3 1 ", "PART 1\nC3 1 "), ("C4 1 ", "PART 0\nC4 1 ")])
    addf("ex_special", "p2", "?", note="atom on the two-fold axis with EXTI", extra=["EXTI 0.01"], fvar=".8")
    addf("ex_special_dfix", "p2", "?", extra=["EXTI 0.01", "DFIX 1.5 .02 C1 C2"], fvar=".8")
    addf("ex_coded_u", "micro", "error", extra=["EXTI 0.01"], fvar=".8 .6",
        atoms=patch(m.atoms, "C2", u=["20.03", "20.03", "20.03", "10.0", "10.0", "10.0"]))
    addf("ex_partfix_u", "micro", "error", extra=["EXTI 0.01"], fvar=".8",
        atoms=patch(m.atoms, "C2", u=["0.028", "0.037", "0.043", "10.003", "0.002", "0"]))
    addf("ex_merg3", "micro", "?", extra=["EXTI 0.01", "MERG 3"], fvar=".8")
    addf("ex_anis", "micro", "?", extra=["EXTI 0.01", "ANIS"], fvar=".8")
    addf("ex_omit", "micro", "?", extra=["EXTI 0.01", "OMIT -3 60"], fvar=".8")
    addf("ex_shel", "micro", "?", extra=["EXTI 0.01", "SHEL 10 1.3"], fvar=".8")
    addf("ex_wght", "micro", "?", extra=["EXTI 0.01"], fvar=".8", replace=[("WGHT .03 .5", "WGHT .1 2")])
    addf("ex_hklf_s", "micro", "?", extra=["EXTI 0.01"], fvar=".8", replace=[("HKLF 4", "HKLF 4 .5")])
    addf("ex_list6", "micro", "accept", extra=["EXTI 0.01", "LIST 6"], fvar=".8")
    addf("ex_list4", "micro", "accept", extra=["EXTI 0.01", "LIST 4"], fvar=".8")
    addf("ex_bond", "micro", "accept", extra=["EXTI 0.01", "BOND"], fvar=".8")
    addf("ex_isor", "micro", "accept", extra=["EXTI 0.01", "ISOR .1 .2 C1 C2"], fvar=".8")
    addf("ex_riding_u", "micro", "?", note="riding U (-1.2) with EXTI", extra=["EXTI 0.01"], fvar=".8")

    # ---- SWAT ---------------------------------------------------------------------------------
    addf("sw_base", "micro", "accept", extra=["SWAT"], fvar=".8")
    addf("sw_g", "micro", "accept", extra=["SWAT 0.5"], fvar=".8")
    addf("sw_g_u", "micro", "accept", extra=["SWAT 0.5 3"], fvar=".8")
    addf("sw_g0", "micro", "?", extra=["SWAT 0"], fvar=".8")
    addf("sw_g1", "micro", "?", extra=["SWAT 1"], fvar=".8")
    addf("sw_g_neg", "micro", "error", extra=["SWAT -0.1"], fvar=".8")
    addf("sw_g_big", "micro", "error", extra=["SWAT 1.5"], fvar=".8")
    addf("sw_u0", "micro", "error", extra=["SWAT 0.5 0"], fvar=".8")
    addf("sw_u_neg", "micro", "error", extra=["SWAT 0.5 -2"], fvar=".8")
    addf("sw_three", "micro", "error", extra=["SWAT 0.5 3 1"], fvar=".8")
    addf("sw_exp", "micro", "error", extra=["SWAT 1e-1"], fvar=".8")
    addf("sw_twice", "micro", "error", extra=["SWAT", "SWAT"], fvar=".8")
    addf("sw_word", "micro", "error", extra=["SWAT X"], fvar=".8")
    addf("sw_ls0", "micro", "accept", extra=["SWAT"], fvar=".8", ls=0)
    addf("sw_ls0_osf1", "micro", "error", extra=["SWAT"], fvar="1.0", ls=0)
    addf("sw_fvar", "micro", "error", fvar=".8 .6", extra=["SWAT"])
    addf("sw_sump", "micro", "error", fvar=".8 .6", extra=["SWAT", "SUMP 1 .01 1 2"])
    addf("sw_same", "micro", "error", extra=["SWAT", "SAME C1 C2"], fvar=".8")
    addf("sw_exyz", "micro", "error", extra=["SWAT", "EXYZ C1 C2"], fvar=".8")
    addf("sw_xnpd", "micro", "error", extra=["SWAT", "XNPD .001"], fvar=".8")
    addf("sw_cgls", "micro", "error", extra=["SWAT"], replace=[("L.S. 6", "CGLS 6")], fvar=".8")
    addf("sw_dfix", "micro", "accept", extra=["SWAT", "DFIX 1.5 .02 C1 C2"], fvar=".8")
    addf("sw_eadp", "micro", "accept", extra=["SWAT", "EADP C1 C2"], fvar=".8")
    addf("sw_fmap", "micro", "accept", extra=["SWAT", "FMAP 2", "PLAN 5"], fvar=".8")
    addf("sw_fmap_other", "micro", "error", extra=["SWAT", "FMAP 3", "PLAN 5"], fvar=".8")
    addf("sw_special", "p2", "accept", extra=["SWAT"], fvar=".8")
    addf("sw_special_restraint", "p2", "?", extra=["SWAT", "DELU C1 C2"], fvar=".8")
    addf("sw_coded_u", "micro", "error", extra=["SWAT"], fvar=".8 .6",
        atoms=patch(m.atoms, "C2", u=["20.03", "20.03", "20.03", "10.0", "10.0", "10.0"]))
    addf("sw_merg3", "micro", "?", extra=["SWAT", "MERG 3"], fvar=".8")
    addf("sw_list6", "micro", "accept", extra=["SWAT", "LIST 6"], fvar=".8")
    addf("sw_hfix23", "micro", "accept", extra=["SWAT", "HFIX 23 C2"], fvar=".8")
    addf("sw_hfix_more", "micro", "?", extra=["SWAT", "HFIX 23 C2 C3"], fvar=".8")
    addf("sw_hfix93", "micro", "error", extra=["SWAT", "HFIX 93 C2"], fvar=".8")
    addf("sw_damp", "micro", "accept", extra=["SWAT", "DAMP 5 10"], fvar=".8")
    addf("sw_afix_cg", "micro", "?", extra=["SWAT"], fvar=".8", note="plain PART",
        replace=[("C3 1 ", "PART 1\nC3 1 "), ("C4 1 ", "PART 0\nC4 1 ")])
    addf("sw_anis_p1nc", "p1nc", "accept", extra=["SWAT"], fvar=".8")


def cases_stage3(add):
    """Stage 3: coded U, EADP/EXYZ, special-position restraints, negative PART near a special position,
    partly fixed coordinates, AFIX shape fits."""
    m = family("micro")
    p2 = family("p2")
    C = lambda *u: list(u)

    # ---- coded U (D-94): FVAR .8 .6 .7 ---------------------------------------------------------
    F2, F3 = ".8 .6", ".8 .6 .7"
    add("cu_iso", "micro", "accept", fvar=F2, atoms=patch(m.atoms, "C2", u=["20.04"]))
    add("cu_iso_neg", "micro", "accept", fvar=F2, atoms=patch(m.atoms, "C2", u=["-21"]))
    add("cu_aniso_all", "micro", "accept", fvar=F2,
        atoms=patch(m.atoms, "C1", u=C("20.03", "20.03", "20.03", "10", "10", "10")))
    add("cu_aniso_partfix", "micro", "accept", fvar=F2,
        atoms=patch(m.atoms, "C1", u=C("0.025", "0.035", "0.045", "10.002", "0.003", "-0.001")))
    add("cu_aniso_two_fv", "micro", "accept", fvar=F3,
        atoms=patch(m.atoms, "C1", u=C("20.03", "30.04", "20.03", "10", "10", "10")))
    add("cu_aniso_coded_off", "micro", "accept", fvar=F2,
        atoms=patch(m.atoms, "C1", u=C("20.03", "20.03", "20.03", "21", "10", "10")),
        note="U23 = fv2 itself (p = 1)")
    add("cu_occ_shared", "micro", "?", fvar=F2, note="fv2 in a U and in an occupancy",
        atoms=patch(patch(m.atoms, "C1", u=C("20.03", "20.03", "20.03", "10", "10", "10")),
                    "C3", sof="21"))
    add("cu_neg_occ_shared", "micro", "error", fvar=F2,
        atoms=patch(patch(m.atoms, "C2", u=["-21"]), "C3", sof="21"))
    add("cu_neg_pos_shared", "micro", "error", fvar=F2,
        atoms=patch(patch(m.atoms, "C2", u=["-21"]), "C3", u=["20.03"]))
    add("cu_neg_dfix", "micro", "error", fvar=F2, extra=["DFIX 21.5 .02 C1 C2"],
        atoms=patch(m.atoms, "C2", u=["-21"]))
    add("cu_special", "p2", "error", fvar=F2,
        atoms=patch(p2.atoms, "C1", u=C("20.03", "20.03", "20.03", "10", "10", "10")))
    add("cu_ls0", "micro", "accept", fvar=F2, ls=0, atoms=patch(m.atoms, "C2", u=["20.04"]))
    add("cu_riding", "micro", "?", note="riding H on a parent with coded U", fvar=F2, extra=["HFIX 23 C2"],
        atoms=patch(m.atoms, "C2", u=C("20.03", "20.03", "20.03", "10", "10", "10")))
    add("cu_riding_iso", "micro", "?", note="riding H on an isotropic parent with coded U", fvar=F2,
        extra=["HFIX 23 C2"], atoms=patch(m.atoms, "C2", u=["20.04"]))
    for kw in ("DFIX 1.5 .02 C1 C2", "DELU C1 C2", "RIGU C1 C2", "SIMU C1 C2", "ISOR C1 C2",
               "SADI .02 C1 C2 C2 C3", "FLAT C1 C2 C3 C4", "EADP C1 C2"):
        add("cu_with_" + kw.split()[0].lower(), "micro", "?", fvar=F2, extra=[kw],
            atoms=patch(m.atoms, "C1", u=C("20.03", "20.03", "20.03", "10", "10", "10")))
    add("cu_eadp_second", "micro", "?", fvar=F2, extra=["EADP C1 C2"],
        atoms=patch(m.atoms, "C2", u=C("20.03", "20.03", "20.03", "10", "10", "10")))
    add("cu_sump", "micro", "?", fvar=F2, extra=["SUMP 1 .01 1 2"],
        atoms=patch(m.atoms, "C1", u=C("20.03", "20.03", "20.03", "10", "10", "10")))
    add("cu_exti", "micro", "error", fvar=F2, extra=["EXTI 0.01"],
        atoms=patch(m.atoms, "C1", u=C("20.03", "20.03", "20.03", "10", "10", "10")))
    add("cu_fv_zero", "micro", "?", fvar=".8 0", atoms=patch(m.atoms, "C2", u=["20.04"]))
    add("cu_fv_neg", "micro", "?", fvar=".8 -.6", atoms=patch(m.atoms, "C2", u=["20.04"]))
    add("cu_fv_undefined", "micro", "error", fvar=".8", atoms=patch(m.atoms, "C2", u=["20.04"]))
    add("cu_damp", "micro", "?", fvar=F2, extra=["DAMP 5 10"], atoms=patch(m.atoms, "C2", u=["20.04"]))
    add("cu_part", "micro", "?", fvar=F2, atoms=patch(patch(m.atoms, "C2", u=["20.04"]), "C3", sof="21"),
        replace=[("C3 1 ", "PART 1\nC3 1 "), ("C4 1 ", "PART 0\nC4 1 ")])
    add("cu_list6", "micro", "?", fvar=F2, extra=["LIST 6", "FMAP 2", "PLAN 5"],
        atoms=patch(m.atoms, "C2", u=["20.04"]))
    add("cu_merg3", "micro", "?", fvar=F2, extra=["MERG 3"], atoms=patch(m.atoms, "C2", u=["20.04"]))
    add("cu_twin", "twin", "error", fvar="1.0 .6", extra=["TWIN", "BASF .2"],
        replace=[("S1 3 0.02974 0.10990 0.72576 11.00000 0.03", "S1 3 0.02974 0.10990 0.72576 11.00000 20.03")])
    add("cu_u_above_one", "micro", "?", fvar=".8 5", atoms=patch(m.atoms, "C2", u=["20.04"]))

    # ---- EADP / EXYZ (D-95) --------------------------------------------------------------------
    add("ee_eadp_basic", "micro", "accept", extra=["EADP C1 C2"])
    add("ee_eadp_mixed", "micro", "error", extra=["EADP C1 C2"], atoms=patch(m.atoms, "C2", u=["0.04"]))
    add("ee_eadp_single", "micro", "accept", extra=["EADP C1"])
    add("ee_eadp_noname", "micro", "accept", extra=["EADP"])
    add("ee_eadp_range", "micro", "accept", extra=["EADP C1 > C3"])
    add("ee_eadp_chain", "micro", "accept", extra=["EADP C1 C2", "EADP C2 C3"])
    add("ee_eadp_twice", "micro", "accept", extra=["EADP C1 C2", "EADP C1 C2"])
    add("ee_eadp_last", "micro", "error", extra=["EADP C1 > LAST"])
    add("ee_eadp_element", "micro", "error", extra=["EADP $C"])
    add("ee_eadp_number", "micro", "error", extra=["EADP 1 C1 C2"])
    add("ee_eadp_special", "p2", "error", extra=["EADP C1 C2"])
    add("ee_eadp_ls0", "micro", "accept", extra=["EADP C1 C2"], ls=0)
    add("ee_eadp_negfv", "micro", "error", extra=["EADP C1 C2"], fvar=".8 .6",
        atoms=patch(m.atoms, "C2", u=["-21"]))
    add("ee_eadp_riding", "micro", "error", extra=["EADP C1 H1"], atoms=m.atoms + [
        "H1 3 0.2 0.2 0.2 11 -1.2"])
    add("ee_eadp_afix_h", "micro", "error", extra=["EADP C3 H3"], atoms=m.atoms[:3] + [
        "AFIX 43", "H3 3 0 0 0 11 -1.2", "AFIX 0"] + m.atoms[3:])
    add("ee_eadp_iso_iso", "micro", "accept", extra=["EADP C1 C2"],
        atoms=patch(patch(m.atoms, "C1", u=["0.03"]), "C2", u=["0.04"]))
    add("ee_eadp_restr", "micro", "?", extra=["EADP C1 C2", "DELU C1 C2", "ISOR C1 C2"])
    add("ee_eadp_dfix", "micro", "?", extra=["EADP C1 C2", "DFIX 1.5 .02 C1 C2"])
    add("ee_eadp_simu", "micro", "?", extra=["EADP C1 C2", "SIMU C1 C2 C3"])
    add("ee_eadp_rigu", "micro", "?", extra=["EADP C1 C2", "RIGU C1 C2 C3"])
    add("ee_eadp_sump", "micro", "?", extra=["EADP C1 C2", "SUMP 1 .01 1 2"])
    add("ee_eadp_part", "micro", "?", extra=["EADP C3 C4"],
        replace=[("C3 1 ", "PART 1\nC3 1 "), ("C4 1 ", "PART 2\nC4 1 "), ("C5 1 ", "PART 0\nC5 1 ")])
    add("ee_eadp_exti", "micro", "accept", extra=["EADP C1 C2", "EXTI .01"], fvar=".8")
    add("ee_eadp_swat", "micro", "accept", extra=["EADP C1 C2", "SWAT .3 3"], fvar=".8", hkl=swat_hkl(m))
    add("ee_eadp_riding_h", "micro", "?", note="EADP of two parents that carry riding H",
        extra=["EADP C2 C3", "HFIX 23 C2 C3"])
    add("ee_eadp_two_groups_afix", "micro", "?", extra=["EADP C1 C2", "HFIX 43 C3"])
    # EXYZ: a shared site of C5 and O6 (P-1 fixes the origin)
    shared = patch(m.atoms, "O6", xyz=m.atoms[4]["xyz"])
    shared = patch(shared, "C5", sof="10.5")
    shared = patch(shared, "O6", sof="10.5")
    add("ee_exyz_basic", "micro", "accept", extra=["EXYZ C5 O6"], atoms=shared)
    add("ee_exyz_p1", "p1nc", "error", extra=["EXYZ C5 O6"],
        atoms=patch(patch(patch(family("p1nc").atoms, "O6", xyz=family("p1nc").atoms[4]["xyz"]), "C5", sof="10.5"),
                    "O6", sof="10.5"))
    add("ee_exyz_ls0", "micro", "error", extra=["EXYZ C5 O6"], atoms=shared, ls=0)
    add("ee_exyz_fixed", "micro", "error", extra=["EXYZ C5 O6"],
        atoms=patch(shared, "C5", xyz=("10.357143", "0.306667", "0.15625")))
    add("ee_exyz_dfix", "micro", "error", extra=["EXYZ C5 O6", "DFIX 1.0 .02 C5 O6"], atoms=shared)
    add("ee_exyz_same", "micro", "error", extra=["EXYZ C5 O6", "SAME C5 O6"], atoms=shared)
    add("ee_exyz_other_dfix", "micro", "?", extra=["EXYZ C5 O6", "DFIX 1.5 .02 C4 C5"], atoms=shared)
    add("ee_exyz_with_eadp", "micro", "accept", extra=["EXYZ C5 O6", "EADP C5 O6"],
        atoms=patch(patch(shared, "C5", u=["0.04"]), "O6", u=["0.04"]))
    add("ee_exyz_afix_parent", "micro", "error", extra=["EXYZ C5 O6"],
        atoms=shared[:5] + ["AFIX 23", "H5 3 0 0 0 11 -1.2", "AFIX 0"] + shared[5:])
    add("ee_exyz_sym", "micro", "error", extra=["EQIV $1 -x,-y,-z", "EXYZ C5 O6_$1"], atoms=shared)
    add("ee_exyz_special", "p2m", "error", extra=["EXYZ C1 C2"])
    add("ee_exyz_noname", "micro", "accept", extra=["EXYZ"])
    add("ee_exyz_single", "micro", "accept", extra=["EXYZ C5"])
    add("ee_exyz_restraint_other", "micro", "?", extra=["EXYZ C5 O6", "ISOR .1 .2 C5 O6"], atoms=shared)
    add("ee_exyz_exti", "micro", "error", extra=["EXYZ C5 O6", "EXTI .01"], atoms=shared, fvar=".8")
    add("ee_exyz_twin", "twin", "error", extra=["TWIN", "BASF .2", "EXYZ S1 O2"])
    add("ee_exyz_fv_occ", "micro", "?", extra=["EXYZ C5 O6"], fvar=".8 .5",
        atoms=patch(patch(shared, "C5", sof="21"), "O6", sof="-21"))

    # ---- special-position restraints (D-97) -----------------------------------------------------
    for fam in ("p2", "pm"):
        f = family(fam)
        for name, cmd in [("delu", "DELU C1 C2"), ("rigu", "RIGU C1 C2 C3"), ("simu", "SIMU C1 C2 C3"),
                          ("isor", "ISOR C1"), ("flat", "FLAT C1 C2 C3 C4"), ("flat2", "FLAT C2 C1 C3 C4"),
                          ("rigu_all", "RIGU"), ("simu_all", "SIMU"), ("isor_all", "ISOR"), ("delu_all", "DELU"),
                          ("dfix_image", "EQIV $1 -X,Y,-Z\nDFIX 1.5 .02 C1 C1_$1"),
                          ("chiv", "CHIV 0 .1 C1"), ("chiv_c2", "CHIV 0 .1 C2"),
                          ("sadi", "SADI .02 C1 C2 C2 C3"),
                          ("delu_all_sig", "DELU .02 .04"), ("isor_star", "ISOR .1 .2 C1 > O6")]:
            add("sp_%s_%s" % (fam, name), fam, "?" if fam == "p2" else "?", extra=[cmd])
    # the same on the other symmetry, which spec 6.2 lists as errors
    for fam in ("p2a", "p2m"):
        for name, cmd in [("delu", "DELU C1 C2"), ("rigu", "RIGU C1 C2 C3"), ("simu", "SIMU C1 C2 C3"),
                          ("isor", "ISOR C1"), ("flat", "FLAT C1 C2 C3 C4")]:
            add("sp_%s_%s" % (fam, name), fam, "error", extra=[cmd])
    # two special atoms bonded along the axis
    two = patch(p2.atoms, "C2", xyz=(0, 3.5/15, 0), sof="10.5", u=["0.025", "0.035", "0.045", "0", "0.001", "0"])
    two = patch(two, "C3", xyz=(1.2/14, 4.2/15, 0.7/16))
    for name, cmd in [("delu", "DELU C1 C2"), ("rigu", "RIGU C1 C2 C3"), ("simu", "SIMU C1 C2 C3"),
                      ("isor", "ISOR C1 C2"), ("flat", "FLAT C1 C2 C3 C4")]:
        add("sp2_%s" % name, "p2", "error", extra=[cmd], atoms=two)
    add("sp_same_valid", "p2", "?", atoms=p2.atoms[:3] + ["SAME .02 .04 C1 > C3"] + p2.atoms[3:])
    add("sp_delu_part", "p2", "error", extra=["DELU C1 C2"], atoms=patch(p2.atoms, "C1", sof="10.5"),
        replace=[("C1 1 ", "PART 1\nC1 1 "), ("C2 1 ", "PART 0\nC2 1 ")])
    add("sp_ls0", "p2", "?", extra=["DELU C1 C2"], ls=0)
    add("sp_riding", "p2", "?", extra=["HFIX 23 C1"])
    add("sp_riding_c2", "p2", "?", extra=["HFIX 23 C2"])
    add("sp_afix_h", "p2", "?", extra=["DELU C1 C2"])

    # ---- negative PART near a special position (D-99) ------------------------------------------
    near = lambda a, dx=0.05, dz=0.05: (dx/14, a["xyz"][1], dz/16)
    ct = family("p2").atoms
    add("np_iso_near", "p2", "?", atoms=patch(patch(ct, "C2", xyz=(0.05/14, 2.2/15, 0.05/16), u=["0.04"]), "C2", sof="11"),
        replace=[("C2 1 ", "PART -1\nC2 1 "), ("C3 1 ", "PART 0\nC3 1 ")])
    add("np_exact", "p2", "error", atoms=patch(ct, "C2", xyz=(0, 2.2/15, 0), u=["0.04"]),
        replace=[("C2 1 ", "PART -1\nC2 1 "), ("C3 1 ", "PART 0\nC3 1 ")])
    add("np_aniso_near", "p2", "error", atoms=patch(ct, "C2", xyz=(0.05/14, 2.2/15, 0.05/16)),
        replace=[("C2 1 ", "PART -1\nC2 1 "), ("C3 1 ", "PART 0\nC3 1 ")])
    add("np_free_occ", "p2", "error", fvar=".8 .6",
        atoms=patch(ct, "C2", xyz=(0.05/14, 2.2/15, 0.05/16), u=["0.04"], sof="21"),
        replace=[("C2 1 ", "PART -1\nC2 1 "), ("C3 1 ", "PART 0\nC3 1 ")])
    add("np_dfix", "p2", "?", extra=["DFIX 1.5 .02 C2 C3"],
        atoms=patch(ct, "C2", xyz=(0.05/14, 2.2/15, 0.05/16), u=["0.04"]),
        replace=[("C2 1 ", "PART -1\nC2 1 "), ("C3 1 ", "PART 0\nC3 1 ")])
    add("np_delu", "p2", "error", extra=["DELU C2 C3"],
        atoms=patch(ct, "C2", xyz=(0.05/14, 2.2/15, 0.05/16), u=["0.04"]),
        replace=[("C2 1 ", "PART -1\nC2 1 "), ("C3 1 ", "PART 0\nC3 1 ")])
    add("np_exti", "p2", "?", extra=["EXTI .01"], fvar=".8",
        atoms=patch(ct, "C2", xyz=(0.05/14, 2.2/15, 0.05/16), u=["0.04"]),
        replace=[("C2 1 ", "PART -1\nC2 1 "), ("C3 1 ", "PART 0\nC3 1 ")])
    add("np_swat", "p2", "?", extra=["SWAT .3 3"], fvar=".8", hkl=swat_hkl(p2),
        atoms=patch(ct, "C2", xyz=(0.05/14, 2.2/15, 0.05/16), u=["0.04"]),
        replace=[("C2 1 ", "PART -1\nC2 1 "), ("C3 1 ", "PART 0\nC3 1 ")])
    add("np_twin", "p2", "?", extra=["TWIN", "BASF .2"],
        atoms=patch(ct, "C2", xyz=(0.05/14, 2.2/15, 0.05/16), u=["0.04"]),
        replace=[("C2 1 ", "PART -1\nC2 1 "), ("C3 1 ", "PART 0\nC3 1 "),
                 ("DISP C 0 0 0", "DISP C .2 .6 0")])
    add("np_pm_iso", "pm", "?",
        atoms=patch(family("pm").atoms, "C2", xyz=(0.1/14, 0.05/15, .5/16), u=["0.04"]),
        replace=[("C2 1 ", "PART -1\nC2 1 "), ("C3 1 ", "PART 0\nC3 1 ")])

    # ---- partly fixed coordinates (D-101) ------------------------------------------------------
    c2 = m.atoms[1]["xyz"]
    for name, xyz in [("x", ("10.246429", "0.133333", "0.125")), ("xy", ("10.246429", "10.133333", "0.125")),
                      ("yz", ("0.246429", "10.133333", "10.125")), ("xz", ("10.246429", "0.133333", "10.125"))]:
        add("pf_" + name, "micro", "accept", atoms=patch(m.atoms, "C2", xyz=xyz))
    add("pf_two_atoms", "micro", "error",
        atoms=patch(patch(m.atoms, "C2", xyz=("10.246429", "0.133333", "0.125")), "C3",
                    xyz=("10.303571", "0.213333", "0.136")))
    add("pf_dfix_other", "micro", "error", extra=["DFIX 1.5 .02 C3 C4"],
        atoms=patch(m.atoms, "C2", xyz=("10.246429", "0.133333", "0.125")))
    add("pf_dfix", "micro", "accept", extra=["DFIX 1.5 .02 C2 C3"],
        atoms=patch(m.atoms, "C2", xyz=("10.246429", "0.133333", "0.125")))
    add("pf_two_restraints", "micro", "error", extra=["DFIX 1.5 .02 C2 C3", "DELU C2 C3"],
        atoms=patch(m.atoms, "C2", xyz=("10.246429", "0.133333", "0.125")))
    add("pf_dfix_dang", "micro", "error", extra=["DANG 2.0 .02 C2 C4"],
        atoms=patch(m.atoms, "C2", xyz=("10.246429", "0.133333", "0.125")))
    add("pf_hfix", "micro", "error", extra=["HFIX 23 C3"],
        atoms=patch(m.atoms, "C2", xyz=("10.246429", "0.133333", "0.125")))
    add("pf_sump", "micro", "error", extra=["SUMP 1 .01 1 2"],
        atoms=patch(m.atoms, "C2", xyz=("10.246429", "0.133333", "0.125")))
    add("pf_coded_u", "micro", "error", fvar=".8 .6",
        atoms=patch(patch(m.atoms, "C2", xyz=("10.246429", "0.133333", "0.125")), "C3", u=["20.04"]))
    add("pf_occ_fv", "micro", "error", fvar=".8 .6",
        atoms=patch(patch(m.atoms, "C2", xyz=("10.246429", "0.133333", "0.125")), "C3", sof="21"))
    add("pf_eadp3", "micro", "error", extra=["EADP C1 C2 C3"],
        atoms=patch(m.atoms, "C2", xyz=("10.246429", "0.133333", "0.125")))
    add("pf_eadp2", "micro", "accept", extra=["EADP C1 C2"],
        atoms=patch(m.atoms, "C2", xyz=("10.246429", "0.133333", "0.125")))
    add("pf_eadp_dfix", "micro", "error", extra=["EADP C1 C2", "DFIX 1.5 .02 C2 C3"],
        atoms=patch(m.atoms, "C2", xyz=("10.246429", "0.133333", "0.125")))
    add("pf_exti", "micro", "error", extra=["EXTI .01"], fvar=".8",
        atoms=patch(m.atoms, "C2", xyz=("10.246429", "0.133333", "0.125")))
    add("pf_swat", "micro", "error", extra=["SWAT .3 3"], fvar=".8", hkl=swat_hkl(m),
        atoms=patch(m.atoms, "C2", xyz=("10.246429", "0.133333", "0.125")))
    add("pf_ls0", "micro", "?", ls=0, atoms=patch(m.atoms, "C2", xyz=("10.246429", "0.133333", "0.125")))
    add("pf_special_axis", "p2", "accept", atoms=patch(p2.atoms, "C1", xyz=("10.0", "0.133333", "10.0")))
    add("pf_special_axis_off", "p2", "error", atoms=patch(p2.atoms, "C1", xyz=("10.01", "0.133333", "10.0")),
        note="fixed x inconsistent with the two-fold axis")
    add("pf_special_dfix", "p2", "?", extra=["DFIX 1.5 .02 C1 C2"],
        atoms=patch(p2.atoms, "C1", xyz=("10.0", "0.133333", "10.0")))
    add("pf_part_21", "micro", "accept", fvar=".8 .6", atoms=patch(m.atoms, "C2", xyz=("10.246429", "0.133333", "0.125"), sof="21"),
        replace=[("C2 1 ", "PART 1\nC2 1 "), ("C3 1 ", "PART 0\nC3 1 ")])
    add("pf_afix_h", "micro", "accept",
        atoms=patch(m.atoms, "C2", xyz=("10.246429", "0.133333", "0.125"))[:2] + [
            "AFIX 23", "H2A 3 0.3 0.2 0.2 11 -1.2", "H2B 3 0.2 0.3 0.2 11 -1.2", "AFIX 0"] + m.atoms[2:])
    add("pf_twin", "twin", "error", extra=["TWIN", "BASF .2"],
        replace=[("S1 3 0.02974 0.10990 0.72576", "S1 3 10.02974 0.10990 0.72576")])
    add("pf_negone", "micro", "error", atoms=patch(m.atoms, "C2", xyz=("-5.5", "0.133333", "0.125")),
        note="m = -1 coordinate")
    add("pf_fixed_all", "micro", "accept", atoms=patch(m.atoms, "C2", xyz=("10.246429", "10.133333", "10.125")))

    # ---- AFIX fits (D-98) -----------------------------------------------------------------------
    ring6, ring5 = ring_atoms(6, 1.39), ring_atoms(5, 1.42)
    fam6 = Family("ring6", micro_header(), ring6)
    fam5 = Family("ring5", micro_header(), ring5)
    cases_ring = {"ring6": fam6, "ring5": fam5}
    _cache["ring6"] = fam6
    _cache["ring5"] = fam5

    def grouped(atoms, code, extra_after=()):
        return ["AFIX %s" % code, *atoms, "AFIX 0", *extra_after]
    h_trailing = ["AFIX 43", "H16 3 0 0 0 11 -1.2", "AFIX 0"]
    add("af_66", "ring6", "accept", atoms=grouped(ring6, "66"))
    add("af_69", "ring6", "accept", atoms=grouped(ring6, "69"))
    add("af_69_d", "ring6", "accept", atoms=["AFIX 69 1.40", *ring6, "AFIX 0"])
    add("af_66_d", "ring6", "error", atoms=["AFIX 66 1.40", *ring6, "AFIX 0"])
    add("af_56", "ring5", "accept", atoms=grouped(ring5, "56"))
    add("af_59", "ring5", "accept", atoms=grouped(ring5, "59"))
    add("af_106", "ring6", "error", atoms=grouped(ring5, "106"))
    add("af_116", "ring6", "error", atoms=grouped(ring6, "116"))
    add("af_76", "ring6", "error", atoms=grouped(ring6, "76"))
    add("af_79", "ring6", "error", atoms=grouped(ring6, "79"))
    add("af_126", "ring6", "error", atoms=grouped(ring6, "126"))
    for code in ("55", "57", "58", "65", "67", "68", "105", "107", "108", "115", "117", "118"):
        add("af_%s" % code, "ring6" if code[0] == "6" else "ring5", "?",
            note="m n of a fit shape with n not 6 or 9",
            atoms=grouped(ring6 if code[0] == "6" else ring5, code))
    add("af_66_one_h", "ring6", "accept", atoms=["AFIX 66", *ring6, *h_trailing])
    add("af_66_dfix", "ring6", "error", extra=["DFIX 1.39 .02 C11 C12"], atoms=grouped(ring6, "66"))
    add("af_66_part", "ring6", "error", atoms=["AFIX 66", *ring6, "AFIX 0"],
        replace=[("C11 1 ", "PART 1\nC11 1 ")])
    add("af_66_aniso", "ring6", "error", atoms=grouped([dict(a, u=aniso(i)) for i, a in enumerate(ring6)], "66"))
    add("af_66_sof", "ring6", "error", fvar=".8 .6",
        atoms=grouped([dict(a, sof="21") for a in ring6], "66"))
    add("af_66_sof_half", "ring6", "error", atoms=grouped([dict(a, sof="10.5") for a in ring6], "66"))
    add("af_66_coded_u", "ring6", "error", fvar=".8 .6",
        atoms=grouped([dict(a, u=["20.04"]) for a in ring6], "66"))
    add("af_66_two_h", "ring6", "error", atoms=["AFIX 66", *ring6, "AFIX 43", "H16 3 0 0 0 11 -1.2",
                                                "H15 3 0 0 0 11 -1.2", "AFIX 0"])
    add("af_66_order", "ring6", "error", atoms=grouped([ring6[i] for i in (0, 2, 1, 3, 4, 5)], "66"))
    add("af_66_seven", "ring6", "error", atoms=grouped(ring6 + [dict(name="C17", sfac=1, xyz=(.1, .1, .1), sof="11",
                                                                    u=["0.04"])], "66"))
    add("af_66_five", "ring6", "error", atoms=grouped(ring6[:5], "66"))
    add("af_66_zero_xyz", "ring6", "error", atoms=grouped([dict(a, xyz=("0", "0", "0")) for a in ring6], "66"))
    add("af_66_exti", "ring6", "error", fvar=".8", extra=["EXTI .01"], atoms=grouped(ring6, "66"))
    add("af_66_swat", "ring6", "error", fvar=".8", extra=["SWAT .3 3"], atoms=grouped(ring6, "66"))
    add("af_66_eadp", "ring6", "error", extra=["EADP C11 C12"], atoms=grouped(ring6, "66"))
    add("af_66_ls0", "ring6", "?", atoms=grouped(ring6, "66"), ls=0)
    add("af_66_hfix", "ring6", "error", extra=["HFIX 43 C11"], atoms=grouped(ring6, "66"))
    add("af_66_conn", "ring6", "error", extra=["CONN 0 C11"], atoms=grouped(ring6, "66"))
    add("af_66_resi", "ring6", "?", atoms=grouped(ring6, "66"), replace=[("C11 1 ", "RESI 1\nC11 1 ")])
    add("af_66_special", "ring6", "?", note="ring atom with an exti-less symmetry",
        atoms=grouped(ring6, "66"))
    add("af_0_66_resume", "ring6", "?", atoms=["AFIX 66", *ring6[:3], "AFIX 0", "AFIX 36", *ring6[3:], "AFIX 0"])
    add("af_5_start", "ring6", "?", atoms=["AFIX 66", *ring6, "AFIX 0", "AFIX 66", "C17 1 0.1 0.1 0.1 11 .04", "AFIX 0"],
        note="a second AFIX 66 with one atom")


def cases_cross_checks(add):
    """Combinations that the guards accept and the spec does not name: the ones run against shelxl."""
    m = family("micro")
    p2 = family("p2")
    p1 = family("p1nc")
    anom = [("DISP C 0 0 0", "DISP C .0033 .0016 0"), ("DISP O 0 0 0", "DISP O .0106 .006 0")]
    anom_s = [("DISP C 0 0 0", "DISP C .2 .5 0"), ("DISP O 0 0 0", "DISP O .4 .9 0")]
    F2 = ".8 .6"
    C6 = lambda: ["20.03", "20.03", "20.03", "10", "10", "10"]
    # inversion twin with other kinds of atom
    add("x_tw_p2_special", "p2", "?", note="inversion twin, atom on the two-fold axis",
        extra=["TWIN", "BASF 0.3"], replace=anom_s, hkl=twin_hkl(p2, .3, anom_s), ls=8)
    add("x_tw_p2_general", "p2g", "?", note="control: inversion twin, no special position",
        extra=["TWIN", "BASF 0.3"], replace=anom_s, hkl=twin_hkl(family("p2g"), .3, anom_s), ls=8)
    add("x_tw_p1_aniso", "p1nc", "?", note="inversion twin, P1, anisotropic",
        extra=["TWIN", "BASF 0.3"], replace=anom_s, hkl=twin_hkl(p1, .3, anom_s), ls=8)
    add("x_tw_p2_hfix", "p2g", "?", note="inversion twin with HFIX 23 on an aniso parent, P2",
        extra=["TWIN", "BASF 0.3", "HFIX 23 C2"], replace=anom_s, hkl=twin_hkl(family("p2g"), .3, anom_s), ls=8)
    # EXTI with a special position
    add("x_ex_special", "p2", "?", note="EXTI, atom on the two-fold axis",
        extra=["EXTI 0.02"], fvar=".8", hkl=exti_hkl(p2, .05), ls=8)
    add("x_ex_general", "p2g", "?", note="control: EXTI, P2 without special position",
        extra=["EXTI 0.02"], fvar=".8", hkl=exti_hkl(family("p2g"), .05), ls=8)
    # coded U and riding H on the parent
    add("x_cu_riding", "micro", "?", note="HFIX 23 on a parent with coded aniso U", fvar=F2,
        extra=["HFIX 23 C2"], atoms=patch(m.atoms, "C2", u=C6()), ls=8)
    add("x_cu_riding_iso", "micro", "?", note="HFIX 23 on a parent with coded iso U", fvar=F2,
        extra=["HFIX 23 C2"], atoms=patch(m.atoms, "C2", u=["20.04"]), ls=8)
    add("x_cu_sump", "micro", "?", note="SUMP naming a free variable that only a U uses", fvar=F2,
        extra=["SUMP 1 .01 1 2"], atoms=patch(m.atoms, "C1", u=C6()), ls=8)
    add("x_cu_isor", "micro", "?", fvar=F2, extra=["ISOR .1 .2 C1 C2"], atoms=patch(m.atoms, "C1", u=C6()), ls=8)
    add("x_cu_delu", "micro", "?", fvar=F2, extra=["DELU C1 C2"], atoms=patch(m.atoms, "C1", u=C6()), ls=8)
    add("x_cu_simu", "micro", "?", fvar=F2, extra=["SIMU C1 C2 C3"], atoms=patch(m.atoms, "C1", u=C6()), ls=8)
    # EADP with restraints and riding H
    add("x_ee_restr", "micro", "?", note="EADP with DELU and ISOR on the same atoms",
        extra=["EADP C1 C2", "DELU C1 C2", "ISOR C1 C2"], ls=8)
    add("x_ee_riding", "micro", "?", note="EADP of two atoms, riding H on one", extra=["EADP C1 C2", "HFIX 23 C2"], ls=8)
    add("x_ee_riding_iso", "micro", "?", note="EADP iso atoms, riding H on one",
        extra=["EADP C1 C2", "HFIX 23 C2"], ls=8,
        atoms=patch(patch(m.atoms, "C1", u=["0.03"]), "C2", u=["0.04"]))
    shared = patch(patch(patch(m.atoms, "O6", xyz=m.atoms[4]["xyz"]), "C5", sof="21"), "O6", sof="-21")
    shared_hkl = first.probe.hkl_text(m.text(ls=0, fvar=".8 .5", atoms=shared), d_min=1.2, seed=17)
    add("x_exyz_fv", "micro", "?", note="EXYZ with free-variable occupancies",
        extra=["EXYZ C5 O6"], fvar=".8 .5", ls=8, atoms=shared, hkl=shared_hkl)
    # AFIX 66 with a fixed occupancy other than 1
    ring = ring_atoms(6, 1.39, sof="10.5")
    add("x_af66_sof", "ring6", "?", note="AFIX 66 ring with sof 10.5", atoms=["AFIX 66", *ring, "AFIX 0"], ls=12)
    # reading of non-integer integers and sm
    add("x_hklf_sm", "micro", "?", note="HKLF 4 s with identity matrix and sm .5",
        replace=[("HKLF 4", "HKLF 4 1 1 0 0 0 1 0 0 0 1 .5")])
    add("x_merg_27", "micro", "?", note="MERG 2.7", extra=["MERG 2.7"])
    add("x_hklf_45", "micro", "?", note="HKLF 4.5", replace=[("HKLF 4", "HKLF 4.5")])
    add("x_omit_15", "micro", "?", note="OMIT 1.5 0 0", extra=["OMIT 1.5 0 0"])
    add("x_wght_f_small", "micro", "?", note="WGHT f within 1e-4 of 1/3",
        replace=[("WGHT .03 .5", "WGHT .03 .5 0 0 0 .33339")])
    add("x_cu_dfix_fv", "micro", "?", note="free variable 2 is a U variable and a DFIX target",
        fvar=".8 1.0", extra=["DFIX 21.5 .02 C1 C2"], atoms=patch(m.atoms, "C1", u=C6()), ls=8)
    add("x_cu_occ", "micro", "?", note="free variable 2 is a U variable and an occupancy factor",
        fvar=".8 .9", atoms=patch(patch(m.atoms, "C1", u=C6()), "C3", sof="21"), ls=8)
    sh_fix = patch(patch(patch(m.atoms, "O6", xyz=m.atoms[4]["xyz"]), "C5", sof="10.5"), "O6", sof="10.5")
    sh_fix_hkl = first.probe.hkl_text(m.text(ls=0, atoms=sh_fix), d_min=1.2, seed=17)
    add("x_exyz_fix", "micro", "?", note="control: EXYZ, fixed occupancies .5 and .5, no EADP",
        extra=["EXYZ C5 O6"], ls=8, atoms=sh_fix, hkl=sh_fix_hkl)
    add("x_exyz_fix_eadp", "micro", "?", note="control: EXYZ and EADP, fixed occupancies",
        extra=["EXYZ C5 O6", "EADP C5 O6"], ls=8, atoms=sh_fix, hkl=sh_fix_hkl)
    add("x_exyz_fv_eadp", "micro", "?", note="EXYZ and EADP with free-variable occupancies",
        extra=["EXYZ C5 O6", "EADP C5 O6"], fvar=".8 .5", ls=8, atoms=shared, hkl=shared_hkl)


def cases_more_boundaries(add):
    """More boundaries found while reading the guards."""
    m = family("micro")
    p1 = family("p1nc")
    tw = family("twin")
    # ANIS with the stage 3 constraints
    add("an_cu", "micro", "?", note="ANIS on an atom with a coded isotropic U", fvar=".8 .6", extra=["ANIS C2"],
        atoms=patch(m.atoms, "C2", u=["20.04"]))
    add("an_cu_all", "micro", "?", fvar=".8 .6", extra=["ANIS"], atoms=patch(m.atoms, "C2", u=["20.04"]))
    add("an_eadp", "micro", "?", note="EADP of two isotropic atoms and ANIS on both", extra=["EADP C1 C2", "ANIS C1 C2"],
        atoms=patch(patch(m.atoms, "C1", u=["0.03"]), "C2", u=["0.04"]))
    add("an_eadp_one", "micro", "?", note="EADP of two isotropic atoms and ANIS on one", extra=["EADP C1 C2", "ANIS C1"],
        atoms=patch(patch(m.atoms, "C1", u=["0.03"]), "C2", u=["0.04"]))
    add("an_exti", "micro", "?", extra=["EXTI .01", "ANIS C2"], fvar=".8", atoms=patch(m.atoms, "C2", u=["0.04"]))
    add("an_twin", "twin", "?", extra=["TWIN", "BASF .2", "ANIS S1"])
    add("an_pf", "micro", "?", note="ANIS on an atom with partly fixed coordinates", extra=["ANIS C2"],
        atoms=patch(m.atoms, "C2", u=["0.04"], xyz=("10.246429", "0.133333", "0.125")))
    # twin: BASF limits and a centre of symmetry written as SYMM
    add("tw_basf0", "twin", "?", extra=["TWIN", "BASF 0"])
    add("tw_basf1", "twin", "?", extra=["TWIN", "BASF 1"])
    add("tw_basf_half", "twin", "?", extra=["TWIN", "BASF .5"])
    add("tw_symm_inversion", "twin", "error", extra=["TWIN", "BASF .2"],
        replace=[("SYMM X+1/2,-Y+1/2,-Z", "SYMM -X,-Y,-Z\nSYMM X+1/2,-Y+1/2,-Z")])
    add("tw_centric_symm_latt_neg", "p1nc", "error", extra=["TWIN", "BASF .2"],
        replace=[("LATT -1", "LATT -1\nSYMM -X,-Y,-Z")])
    # EXTI/SWAT in a centrosymmetric group written with SYMM
    add("ex_symm_inversion", "p1nc", "?", extra=["EXTI .01"], fvar=".8", replace=[("LATT -1", "LATT -1\nSYMM -X,-Y,-Z")])
    # MERG 3 with the stage 4 corrections
    add("ex_merg3_nc", "p1nc", "?", extra=["EXTI .01", "MERG 3"], fvar=".8")
    add("sw_merg3_nc", "p1nc", "?", extra=["SWAT .3 3", "MERG 3"], fvar=".8", hkl=swat_hkl(p1))
    # names-less restraints in the special positions that are listed as errors
    for fam in ("p2m", "p2a"):
        for name, cmd in [("rigu_all", "RIGU"), ("simu_all", "SIMU"), ("isor_all", "ISOR"), ("delu_all", "DELU")]:
            add("sp_%s_%s" % (fam, name), fam, "error", extra=[cmd])
    # the oscillation damping (D-110) with the corrections: unconverged runs, only a check that they run
    add("ex_ls2", "p1nc", "?", extra=["EXTI .01"], fvar=".8", ls=2)
    add("sw_ls3", "p1nc", "?", extra=["SWAT .3 3"], fvar=".8", ls=3, hkl=swat_hkl(p1))
    # DFIX on a coded-U atom with a free variable target that is not the U variable (no sharing)
    add("cu_dfix_other_fv", "micro", "?", fvar=".8 .6 1.0", extra=["DFIX 31.5 .02 C1 C2"],
        atoms=patch(m.atoms, "C1", u=["20.03", "20.03", "20.03", "10", "10", "10"]))
    # coded U on a riding group's parent with AFIX 3 etc.
    add("cu_riding_h_afix", "micro", "?", fvar=".8 .6", atoms=m.atoms[:2] + ["AFIX 23", "H2A 3 0 0 0 11 -1.2",
        "H2B 3 0 0 0 11 -1.2", "AFIX 0"] + m.atoms[2:], replace=[("C2 1 0.246429 0.133333 0.125000 11 0.028000 0.037000 =\n 0.043000 0.003000 0.002000 0.000000", "C2 1 0.246429 0.133333 0.125000 11 20.03 20.03 =\n 20.03 10.0 10.0 10.0")])
    for name, noise in (("02", 0.2), ("05", 0.5)):
        ring_n = ring_atoms(6, 1.39, noise=noise, seed=11)
        add("x_af66_noise" + name, "ring6", "?", note="AFIX 66 ring with %.1f A of noise on each atom" % noise,
            atoms=["AFIX 66", *ring_n, "AFIX 0"], ls=12)
    p2 = family("p2")
    for name, off in (("015", 0.15), ("008", 0.08)):
        add("x_sp_near" + name, "p2", "?", note="C1 %.2f A from the two-fold axis, written as a general atom" % off,
            atoms=patch(p2.atoms, "C1", xyz=(off / 14, 2 / 15, 0), sof="11", u=["0.025", "0.035", "0.045", "0", "0.001", "0"]),
            hkl=p2.hkl(), ls=8)
    anom_s = [("DISP C 0 0 0", "DISP C .2 .5 0"), ("DISP O 0 0 0", "DISP O .4 .9 0")]
    add("x_ex_special_delu", "p2", "?", note="EXTI with a special-position DELU", extra=["EXTI 0.02", "DELU C1 C2"],
        fvar=".8", hkl=exti_hkl(p2, .05), ls=8)
    add("x_sw_special_delu", "p2", "?", note="SWAT with a special-position DELU", extra=["SWAT .3 3", "DELU C1 C2"],
        fvar=".8", hkl=swat_hkl(p2), ls=8)
    add("x_tw_special_dfix", "p2", "?", note="inversion twin with a DFIX on the special-position atom",
        extra=["TWIN", "BASF 0.3", "DFIX 1.5 .02 C1 C2"], replace=anom_s, hkl=twin_hkl(p2, .3, anom_s), ls=8)
    # spellings of the instruction names (shelxl reads the first four letters)
    for name, line in [("spell_twst_long", "TWSTX"), ("spell_twst_lower", "twst"), ("spell_twst_sfx", "TWST_1"),
                       ("spell_abin_long", "ABINX"), ("spell_exti_long", "EXTINCTION 0.01"),
                       ("spell_exti_lower", "exti 0.01"), ("spell_exti_sfx", "EXTI_1 0.01"),
                       ("spell_swat_long", "SWATX .3 3"), ("spell_swat_lower", "swat .3 3"),
                       ("spell_twin_long", "TWINX"), ("spell_basf_long", "BASFX .2"),
                       ("spell_merg_long", "MERGE 4"), ("spell_omit_long", "OMITX 3 180"),
                       ("spell_wght_long", "WGHTX .03 .5 .1"), ("spell_list_long", "LISTX 3"),
                       ("spell_spec", "SPEC"), ("spell_move", "MOVE 0 0 0 1"), ("spell_bump", "BUMP"),
                       ("spell_eadp_long", "EADPX C1 C2"), ("spell_exyz_long", "EXYZX C1 C2")]:
        add(name, "micro", "?" if "eadp" in name or "exyz" in name or "exti" in name or "swat" in name else "error",
            extra=[line], fvar=".8")
    add("spell_sfac_long2", "micro", "error", replace=[("SFAC C O H", "SFAC C 2.31 20.8 1.02 10.2 1.59 .568 .865 51.65 .2156 0 0 0 .77 12.011\nSFAC O H")])
    add("spell_sfac_numeric_first", "micro", "?", replace=[("SFAC C O H", "SFAC C O H 1.0")])
    add("exti_after_hklf", "micro", "?", note="EXTI after HKLF is not read", replace=[("HKLF 4", "HKLF 4\nEXTI 0.01")])
    add("twin_after_hklf", "twin", "?", note="TWIN and BASF after HKLF are not read",
        replace=[("HKLF 4", "HKLF 4\nTWIN\nBASF .2")])
    add("swat_cont_line", "micro", "?", extra=["SWAT .3 =\n 3"], fvar=".8", hkl=swat_hkl(m))
    add("exti_in_resi", "micro", "?", extra=["RESI 1 X", "EXTI .01", "RESI 0"], fvar=".8")
    # the stage 3 forms that stay errors (spec 1.2)
    p2m = family("p2m")
    add("e3_fv_site", "micro", "error", fvar=".8 .6", atoms=patch(m.atoms, "C2", xyz=("20.246429", "0.133333", "0.125")))
    add("e3_fv_site_neg", "micro", "error", fvar=".8 .6", atoms=patch(m.atoms, "C2", xyz=("-20.246429", "0.133333", "0.125")))
    add("e3_fv_site_all", "micro", "error", fvar=".8 .6",
        atoms=patch(m.atoms, "C2", xyz=("20.246429", "20.133333", "20.125")))
    add("e3_special_u_fixed_field", "p2", "error", atoms=patch(p2.atoms, "C1", u=["0.025", "0.035", "10.045", "0", "0.001", "0"]))
    add("e3_special_u_fixed_all", "p2", "error", atoms=patch(p2.atoms, "C1", u=["10.025", "10.035", "10.045", "10", "10.001", "10"]))
    add("e3_special_u_fixed_iso", "p2m", "error", atoms=patch(p2m.atoms, "C1", u=["10.04"]))
    add("e3_special_u_fv", "p2", "error", fvar=".8 .6", atoms=patch(p2.atoms, "C1", u=["20.03", "20.03", "20.03", "10", "10", "10"]))
    add("e3_special_u_fv_iso", "p2m", "error", fvar=".8 .6", atoms=patch(p2m.atoms, "C1", u=["20.04"]))
    add("e3_fixed_off_site", "p2m", "error", atoms=patch(p2m.atoms, "C1", xyz=("10.001", "10.0", "10.0")))
    add("e3_afix12_hfix", "micro", "error", extra=["HFIX 123 C2"])
    add("e3_afix12", "micro", "error", atoms=m.atoms[:2] + ["AFIX 123", "H2A 3 0 0 0 11 -1.2", "AFIX 0"] + m.atoms[2:])
    add("e3_afix31_coords", "micro", "error", atoms=m.atoms[:2] + [
        "AFIX 33", "H2A 3 0.30 0.14 0.13 11 -1.5", "H2B 3 0.28 0.12 0.14 11 -1.5", "H2C 3 0.27 0.16 0.12 11 -1.5",
        "AFIX 0"] + m.atoms[2:])
    add("e3_afix131_coords", "micro", "error", atoms=m.atoms[:2] + [
        "AFIX 131", "H2A 3 0.30 0.14 0.13 11 -1.5", "H2B 3 0.28 0.12 0.14 11 -1.5", "H2C 3 0.27 0.16 0.12 11 -1.5",
        "AFIX 0"] + m.atoms[2:])
    add("e3_afix176", "micro", "error", atoms=["AFIX 176"] + m.atoms[:3] + ["AFIX 0"] + m.atoms[3:])
    add("e3_afix_frag", "micro", "error", extra=["FRAG 17 14 15 16 90 90 90"] + ["C1 1 0 0 0", "C2 1 1.5 0 0", "FEND"])
    add("e3_afix6_restraint", "ring6", "?", extra=["DFIX 1.39 .02 C11 C12"], atoms=["AFIX 6", *ring_atoms(6, 1.39), "AFIX 0"])
    add("e3_afix6_plain", "ring6", "?", atoms=["AFIX 6", *ring_atoms(6, 1.39), "AFIX 0"])
    add("e3_afix9_plain", "ring6", "?", atoms=["AFIX 9", *ring_atoms(6, 1.39), "AFIX 0"])
    add("e3_afix6_exti", "ring6", "error", extra=["EXTI .01"], fvar=".8", atoms=["AFIX 6", *ring_atoms(6, 1.39), "AFIX 0"])
    add("e3_afix6_twin", "twin", "?", extra=["TWIN", "BASF .2"])
    ring_c = ring_atoms(6, 1.39, noise=0.2, seed=11)
    add("x_af66_noise02_ls60", "ring6", "?", note="AFIX 66 ring with 0.2 A of noise, L.S. 60",
        atoms=["AFIX 66", *ring_c, "AFIX 0"], ls=60)
    # the re-ask of E31 and O31 (silent-input-audit-3.md, the section on the AFIX 66 re-ask): the ring
    # is off the symmetry centres (its atoms are 8 A or more from every symmetry image of the others)
    ring_i = ring_atoms(6, 1.39)
    add("x_af66_ideal_ls10", "ring6", "?", note="AFIX 66 ring with 0.01 A of noise, L.S. 10 (off the centres)",
        atoms=["AFIX 66", *ring_i, "AFIX 0"], ls=10)
    # the systems of the earlier audits (state now)
    add("k_r04_afix131", "micro", "error", note="R04: AFIX 131 with coordinates", atoms=m.atoms[:2] + [
        "AFIX 131", "H2A 3 0.30 0.14 0.13 11 -1.5", "H2B 3 0.28 0.12 0.14 11 -1.5", "H2C 3 0.27 0.16 0.12 11 -1.5",
        "AFIX 0"] + m.atoms[2:])
    add("k_r10_ls_neg", "micro", "error", note="R10: L.S. -6", replace=[("L.S. 6", "L.S. -6")])
    add("k_r10_cgls_neg", "micro", "error", note="R10: CGLS -6", replace=[("L.S. 6", "CGLS -6")])
    add("k_o01_list_mult", "micro", "?", note="O01: LIST 4 99", extra=["LIST 4 99"])
    add("k_o03_plan_neg", "micro", "?", note="O03: PLAN -3", extra=["FMAP 2", "PLAN -3"])
    add("k_o04_fmap_word", "micro", "error", note="O04: FMAP 2 garbage", extra=["FMAP 2 garbage", "PLAN 3"])
    add("k_o04_fmap_extra", "micro", "error", note="O04: FMAP 2 0 53 99", extra=["FMAP 2 0 53 99", "PLAN 3"])
    add("k_a01_dfix_negsig", "micro", "error", note="A01: DFIX 1.6 -.02", extra=["DFIX 1.6 -.02 C1 C2"])
    add("k_o21_dang_negsig", "micro", "error", note="O21: DANG 1.6 -.02", extra=["DANG 1.6 -.02 C1 C2"])
    add("k_r03_half", "micro", "?", note="R03: sof -25", fvar=".8 .6 1.1",
        atoms=patch(m.atoms, "C1", sof="-25"))
    add("k_r15_neg_sof", "micro", "error", note="R15: coded 15 with a negative occupancy", fvar=".8 .6",
        atoms=patch(m.atoms, "C1", sof="15"))
    add("k_r12_sadi_odd", "micro", "error", note="R12", extra=["SADI .02 C1 C2 C3 C4 C5"])
    add("k_r11_eqiv_undef", "micro", "error", note="R11", extra=["DFIX 1.6 .02 C1 C2_$1"])
    add("k_a02_rigu_dz", "micro", "?", note="A02: RIGU with delta Z 10", extra=["RIGU .004 .008 C1 O6"])


def cases_pairs(add):
    """Every pair of the stage 3 and 4 features on one structure (family micro, P-1): which pairs the guards
    accept.  `expect` is "?" for all; the table is read from result.json."""
    m = family("micro")
    C6 = ["20.03", "20.03", "20.03", "10", "10", "10"]
    features = {
        # name: (extra lines, {atom: changes}, fvar needs a second value, replace, ls)
        "cu": ([], {"C1": dict(u=C6)}, True, [], None),
        "cui": ([], {"C2": dict(u=["20.04"])}, True, [], None),
        "pfu": ([], {"C4": dict(u=["0.04", "0.037", "0.043", "10.003", "0.002", "0"])}, False, [], None),
        "pfx": ([], {"C5": dict(xyz=("10.303571", "0.306667", "0.15625"))}, False, [], None),
        "eadp": (["EADP C2 C3"], {}, False, [], None),
        "fvsof": ([], {"O6": dict(sof="21")}, True, [], None),
        "part": ([], {}, False, [("C3 1 ", "PART 1\nC3 1 "), ("C4 1 ", "PART 0\nC4 1 ")], None),
        "delu": (["DELU C1 C2"], {}, False, [], None),
        "dfix": (["DFIX 1.5 .02 C1 C2"], {}, False, [], None),
        "simu": (["SIMU C1 C2 C3"], {}, False, [], None),
        "isor": (["ISOR .1 .2 C1 C2"], {}, False, [], None),
        "sump": (["SUMP 1 .01 1 2"], {}, True, [], None),
        "hfix": (["HFIX 23 C2"], {}, False, [], None),
        "ls0": ([], {}, False, [], 0),
        "exti": (["EXTI .01"], {}, False, [], None),
        "swat": (["SWAT .3 3"], {}, False, [], None),
    }
    names = list(features)
    swat_data = swat_hkl(m)
    for i, a in enumerate(names):
        for b in names[i + 1:]:
            extra, patches, two_fv, replace, ls = [], {}, False, [], None
            for f in (a, b):
                e, p, tf, r, l = features[f]
                extra += e
                for k, v in p.items():
                    patches.setdefault(k, {}).update(v)
                two_fv = two_fv or tf
                replace += r
                ls = l if l is not None else ls
            atoms = m.atoms
            for k, v in patches.items():
                atoms = patch(atoms, k, **v)
            kw = dict(extra=extra, atoms=atoms, replace=replace, fvar=".8 .6" if two_fv else ".8")
            if ls is not None:
                kw["ls"] = ls
            if "swat" in (a, b):
                kw["hkl"] = swat_data
            add("pr_%s_%s" % (a, b), "micro", "?", **kw)



def define_cases(add):
    cases_stage4_forms(add)
    cases_stage4_features(add)
    cases_stage3(add)
    cases_cross_checks(add)
    cases_more_boundaries(add)
    cases_pairs(add)


def build_cases():
    cases = {}

    def add(name, fam, expect, note="", **kw):
        f = family(fam)
        text = kw.pop("text", None)
        kw_hkl = kw.pop("hkl", None)
        if text is None:
            text = f.text(**kw)
        hkl = kw_hkl
        cases[name] = dict(family=fam, text=text, expect=expect, note=note, hkl=hkl)

    define_cases(add)
    return cases


def compare_res(directory):
    """Differences between takanawa's and shelxl's t.res of one case: the largest differences of the
    atom fields (x y z, sof, U) and of FVAR, the EXTI, SWAT and BASF values, and the .fcf size."""
    out = {}
    res = {}
    for engine in ("takanawa", "shelxl"):
        path = directory / engine / "t.res"
        text = path.read_text(encoding="latin-1") if path.exists() else ""
        res[engine] = text
    if not (res["takanawa"].strip() and res["shelxl"].strip()):
        return {"res": "missing"}
    a, b = insfile.read(res["takanawa"]), insfile.read(res["shelxl"])
    ta = {x.label: x for x in a.atoms}
    tb = {x.label: x for x in b.atoms}
    if set(ta) != set(tb):
        out["atoms_only_in"] = sorted(set(ta) ^ set(tb))
    worst = (0.0, "")
    for label in sorted(set(ta) & set(tb)):
        for k, (ca, cb) in enumerate(zip(ta[label].site + (ta[label].sof,) + ta[label].u,
                                         tb[label].site + (tb[label].sof,) + tb[label].u)):
            d = abs(ca.written - cb.written)
            if d > worst[0]:
                worst = (d, "%s field %d" % (label, k))
    out["atom_max_diff"] = "%.6f (%s)" % worst
    out["fvar"] = [round(x - y, 6) for x, y in zip(a.fvar, b.fvar)]
    for key in ("EXTI", "SWAT", "BASF"):
        va = re.findall(r"^%s\s+(.*)$" % key, res["takanawa"], re.M)
        vb = re.findall(r"^%s\s+(.*)$" % key, res["shelxl"], re.M)
        if va or vb:
            out[key] = (va, vb)
    return out


def compare_stored(name):
    """The spec section 2 comparison (takanawa.dev.compare) of a case whose shelxl output is already stored:
    takanawa is run again, shelxl is not.  Returns the Comparison."""
    from takanawa.dev import compare
    d = OUT / name
    result = compare.Comparison(name)
    lst_text = (d / "shelxl" / "t.lst").read_text(encoding="latin-1")
    lst = shelxl.read_listing(lst_text)
    result.shelxl_errors = list(lst.errors)
    res_s = (d / "shelxl" / "t.res").read_text(encoding="latin-1")
    stream = io.StringIO()
    try:
        tk = job.refine_files(d / "takanawa" / "t.ins", strict=True)
    except Exception as e:                       # noqa: BLE001
        result.notes.append("takanawa: %s: %s" % (type(e).__name__, e))
        return result
    res_t = (d / "takanawa" / "t.res").read_text(encoding="latin-1")
    compare._statistics(result, lst, tk)
    compare._parameters(result, lst, insfile.read(res_s, apply_shared=False),
                        insfile.read(res_t, apply_shared=False), tk)
    return result


def report_section2(names):
    from takanawa.dev import compare
    for n in names:
        path = OUT / n / "result.json"
        if not path.exists() or "shelxl" not in json.loads(path.read_text()):
            continue
        row = json.loads(path.read_text())
        if row["takanawa"]["outcome"] != "refinement" or row["shelxl"]["outcome"] != "refinement":
            continue
        try:
            c = compare_stored(n)
        except Exception as e:                   # noqa: BLE001
            print("%s: %s: %s" % (n, type(e).__name__, e))
            continue
        bad = [r for r in c.rows if not r.ok and not getattr(r, "summary", False)]
        print("%-20s rows=%d fail=%d  %s" % (n, len(c.rows), len(bad),
                                              "; ".join("%s" % r.item for r in bad[:6])))


def report(names):
    for n in names:
        path = OUT / n / "result.json"
        if not path.exists():
            continue
        row = json.loads(path.read_text())
        if "shelxl" not in row:
            continue
        t, s = row["takanawa"], row["shelxl"]
        print("%s: tak %s / shx %s; restr %s/%s; wr2 %s/%s; goof %s/%s; data %s/%s" % (
            n, t["outcome"][:6], s["outcome"][:6], t.get("n_restraints"), s.get("n_restraints"),
            t.get("wr2"), s.get("wr2"), t.get("goof"), s.get("goof"), t.get("n_data"), s.get("n_data")))
        if t["outcome"] == "refinement" and s["outcome"] == "refinement":
            print("    ", compare_res(OUT / n))
        else:
            print("     tak diag:", [x.strip()[:100] for x in t.get("diagnostics", [])][:2],
                  "| shx err:", [str(x).strip()[:100] for x in s.get("errors", [])][:2],
                  [x.strip()[:100] for x in s.get("diagnostics", [])][:2])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--report", action="store_true")
    parser.add_argument("--section2", action="store_true")
    parser.add_argument("names", nargs="*")
    parser.add_argument("--shelxl", action="store_true")
    parser.add_argument("--list", action="store_true")
    parser.add_argument("--prefix", default=None)
    args = parser.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    cases = build_cases()
    if args.section2:
        report_section2(args.names or [p.parent.name for p in sorted(OUT.glob("*/result.json"))])
        return
    if args.report:
        report(args.names or [p.parent.name for p in sorted(OUT.glob("*/result.json"))])
        return
    if args.list:
        for n, c in cases.items():
            print(n, c["family"], c["expect"], c["note"])
        return
    names = args.names or [n for n in cases if not args.prefix or n.startswith(args.prefix)]
    unknown = set(names) - cases.keys()
    if unknown:
        parser.error("unknown cases: %s" % sorted(unknown))
    for n in names:
        try:
            row = run_case(n, cases[n], args.shelxl)
            print(one_line(row), flush=True)
        except Exception as e:                      # noqa: BLE001
            print("%-34s EXCEPTION %s: %s" % (n, type(e).__name__, e), flush=True)


if __name__ == "__main__":
    main()
