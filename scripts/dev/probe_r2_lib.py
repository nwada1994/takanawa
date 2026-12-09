"""Step R-2: shared pieces for the su experiments on a dumped state (docs/findings/su-2333601.md).

A state is dumped by probe_r2_cov.py (takanawa at SHELXL's converged structure): the normal matrix of the
data and the restraints without the origin-fixing rows (N0), the Jacobian to the independent parameters, the
names, and the constants of the su.  The experiments here are linear algebra on those files; nothing runs
takanawa or SHELXL.
"""
from __future__ import annotations

import json
import re
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "out" / "r2"
_U_CIF = {"U11": (0, 0), "U22": (1, 1), "U33": (2, 2), "U12": (0, 1), "U13": (0, 2), "U23": (1, 2)}
_ATOM_COLUMN = {"x": 0, "y": 1, "z": 2, "U": 4, "U11": 4, "U22": 5, "U33": 6, "U23": 7, "U13": 8, "U12": 9}
# "U" is an isotropic atom.  The first version of these probes did not read its su from the .lst (see
# docs/findings/su-2333601.md section 6): `shelxl_su(S, text, iso=False)` gives that version.

# the criteria of spec section 2 for a su, as src/takanawa/dev/compare.py applies them (_compare_value)
SU_RELATIVE = 0.01
SU_HALF_UNIT = 0.5e-5       # the .lst prints su to 5 decimals
SU_FLOOR = 2e-5             # shelxl never prints a coordinate su below this; a printed 0.00002 only says "at most"
HEAVY_Z = 17                # "heavy" atoms in the tables: Cl and heavier


def strip(name):
    return re.sub(r"\^.$", "", name)


def load(state):
    d = OUT / state
    S = dict(N0=np.load(d / "N0.npy"), names=(d / "names.txt").read_text().split("\n"),
             labels=(d / "labels.txt").read_text().split("\n"), Z=np.load(d / "Z.npy"),
             occ=np.load(d / "occ.npy"), Jt=np.load(d / "Jt.npy"), site=np.load(d / "site_offset.npy"),
             rows=np.load(d / "rows.npy"), c=json.loads((d / "consts.json").read_text()), state=state)
    S["k2"] = S["c"]["k2"]
    return S


def rows_for(S, a):
    """Origin-fixing rows for the per-scatterer weights a (one row per polar direction)."""
    rows = []
    for v in S["c"]["directions"]:
        whole = np.zeros(S["Jt"].shape[1])
        for i, off in enumerate(S["site"]):
            if off >= 0:
                whole[off:off + 3] = a[i] * np.array(v)
        rows.append(S["Jt"] @ whole)
    return np.array(rows)


def su_of(S, N, damp=None):
    """su of the independent parameters for the normal matrix N (damping DAMP/1000 of the diagonal when
    damp is not 0/None; default: as takanawa's final covariance does, 'damp_applied')."""
    if damp is None:
        damp = S["c"]["damping"] if S["c"]["damp_applied"] else 0.0
    Nd = N + damp / 1000 * np.diag(np.diag(N))
    return np.sqrt(S["k2"] * np.diag(np.linalg.inv(Nd)))


def covariance(S, N, damp=None):
    if damp is None:
        damp = S["c"]["damping"] if S["c"]["damp_applied"] else 0.0
    Nd = N + damp / 1000 * np.diag(np.diag(N))
    return S["k2"] * np.linalg.inv(Nd)


def shelxl_su(S, lst_text, iso=True):
    """SHELXL's su for each parameter name of S (nan where the .lst has none), from the atom table and the
    parameter table of the last cycle.  iso=False leaves the su of isotropic U unread (the first version)."""
    from takanawa.dev import shelxl
    lst = shelxl.read_listing(lst_text)
    atoms = {e.name.upper(): e for e in lst.atoms}
    out = np.full(len(S["names"]), np.nan)
    rp = S["c"]["rp"]
    for k, name in enumerate(S["names"]):
        word, atom = name.split(" ", 1)
        if word == "FVAR":
            p = lst.parameters.get("FVAR %s" % atom)
            if p:
                out[k] = p[1]
            continue
        e = atoms.get(atom.upper()) or atoms.get(strip(atom).upper())
        if e is None:
            continue
        if word == "U" and not iso:
            continue
        col = _ATOM_COLUMN.get(word)
        if col is None or col >= len(e.su) or e.su[col] is None:
            continue
        out[k] = e.su[col]
    return out


def to_cif_units(S, su):
    """The su of U* in the independent parameters as SHELXL's U (divide by the reciprocal cell lengths)."""
    out = su.copy()
    rp = S["c"]["rp"]
    for k, name in enumerate(S["names"]):
        word = name.split(" ", 1)[0]
        if word in _U_CIF:
            a, b = _U_CIF[word]
            out[k] = su[k] / (rp[a] * rp[b])
    return out


def kinds(S):
    """Index lists: polar coordinates are not known here; by axis letter and kind."""
    names = S["names"]
    out = {"x": [], "y": [], "z": [], "U": [], "FVAR": []}
    for k, name in enumerate(names):
        w = name.split(" ", 1)[0]
        if w in ("x", "y", "z", "FVAR"):
            out[w].append(k)
        elif w.startswith("U"):
            out["U"].append(k)
    return out


def element_of(S, k):
    label = strip(S["names"][k].split(" ", 1)[1])
    return re.match(r"[A-Za-z]{1,2}", label).group(0)


def outside(su, shx, idx, coordinate=False, floor=None, items=None):
    """Number of the su in `idx` outside the criteria of compare.py, and the number judged.

    A su is outside when it differs from SHELXL's by more than 1% of SHELXL's + half a unit of the 5th decimal.
    There is no lower limit on SHELXL's su (compare.py has none): every su that SHELXL prints and that is not 0 is
    judged; compare.py cannot resolve 1% below 5e-4 and does not count such a su as agreeing, which is not
    modelled here (a su below 5e-4 that is within the tolerance counts as judged and not outside).  A coordinate
    su printed as exactly 0.00002 only says "at most 0.00002": a smaller su of takanawa is not outside.
    `floor` (default None) is the lower limit of the first version of these probes (5e-4 for every kind).
    `items`, a list, collects (index, SHELXL's su, takanawa's su) of the su outside."""
    idx = [i for i in idx if shx[i] == shx[i] and shx[i] > 0 and (floor is None or shx[i] >= floor)]
    n_out = 0
    for i in idx:
        tol = SU_RELATIVE * shx[i] + SU_HALF_UNIT
        if abs(su[i] - shx[i]) <= tol + 1e-12:
            continue
        if coordinate and abs(shx[i] - SU_FLOOR) < 1e-12 and su[i] < shx[i]:
            continue
        n_out += 1
        if items is not None:
            items.append((i, float(shx[i]), float(su[i])))
    return n_out, len(idx)


def heavy_polar(S, shx, su):
    """The polar su of the heavy atoms (Z >= HEAVY_Z): for each, label, axis, SHELXL's su and takanawa's su.
    Polar axes are the axes of the origin-fixing directions (all three in P1)."""
    axes = sorted({"xyz"[int(np.argmax(np.abs(v)))] for v in S["c"]["directions"]})
    z_of = {strip(lab).upper(): z for lab, z in zip(S["labels"], S["Z"])}
    cell = S["c"].get("cell")
    out = []
    for k, name in enumerate(S["names"]):
        word, _, label = name.partition(" ")
        label = strip(label)
        if word in axes and z_of.get(label.upper(), 0) >= HEAVY_Z and shx[k] == shx[k] and shx[k] > 0:
            length = cell["xyz".index(word)] if cell else float("nan")
            out.append(dict(atom=label, Z=int(z_of[label.upper()]), axis=word, shelxl=float(shx[k]), su=float(su[k]),
                            shelxl_A=float(shx[k] * length), su_A=float(su[k] * length)))
    return out
