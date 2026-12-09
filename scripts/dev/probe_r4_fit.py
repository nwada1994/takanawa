"""Step R-4: hypotheses for the su that differ from SHELXL's in the new inputs of probe_r4_compare.py (numpy on the dumped normal matrix; nothing runs
but takanawa for the dump, and no SHELXL).

    PYTHONPATH=src:scripts/dev:tests/shelxl env/bin/python scripts/dev/probe_r4_fit.py CASE [CASE ...]

For each CASE (the converged runs of out/r4/cmp/conv-CASE) the normal matrix N of the data and restraints is made at SHELXL's final structure
(probe_r2_cov.dump into out/r4/fit/), the null vectors t of the polar directions come from the dense Jacobian of the dump (least squares for
J t = V), and the su of the row  f r r^T / T,  r_k = t_k N_kk^p  are counted outside the criteria of compare.py (probe_r2_lib.outside), over a grid of f
and p.  The row of the product is f = 1, p = 1.  Also: the weights from the diagonal of the matrix of the atoms before the constraint (the atoms of
a rigid group, special positions and riding atoms as plain atoms): `plain=True`."""
import json
import shutil
import sys
from pathlib import Path

import numpy as np

import probe_r2_cov as C
import probe_r2_lib as L

OUT = Path(__file__).resolve().parents[2] / "out" / "r4"
FIT = OUT / "fit"
C.OUT = L.OUT = FIT
F_VALUES = (0.5, 0.7, 1.0, 1.4, 2.0, 3.0)
P_VALUES = (0.8, 1.0, 1.2, 1.5, 2.0)


def state_of(case):
    d = FIT / "scan" / case
    d.mkdir(parents=True, exist_ok=True)
    src = OUT / "cmp" / ("conv-" + case) / "shelxl"
    for suffix, name in ((".res", "cmp.res"), (".hkl", "cmp.hkl"), (".lst", "cmp.lst")):
        shutil.copy(src / name, d / ("t" + suffix))
    state = "fit_" + case
    if not (FIT / state / "N0.npy").exists():
        C.dump(state, "scan/%s/t.res" % case, "scan/%s/t.hkl" % case)
    S = L.load(state)
    shx = L.shelxl_su(S, (d / "t.lst").read_text(encoding="latin-1"))
    return S, shx


def null_vectors(S):
    """t for each direction: the least-squares solution of Jt^T t = V from the dense Jacobian of the dump."""
    jt, site = S["Jt"], S["site"]
    out = []
    for v in S["c"]["directions"]:
        target = np.zeros(jt.shape[1])
        for off in site:
            if off >= 0:
                target[off:off + 3] = v
        out.append(np.linalg.lstsq(jt.T, target, rcond=None)[0])
    return out


def counts(S, shx, rows):
    """su outside the criteria for N0 + sum of the rows (a list of (vector, weight)), DAMP as the product."""
    n = S["N0"].copy()
    for r, w in rows:
        n += w * np.outer(r, r)
    su = L.to_cif_units(S, L.su_of(S, n, damp=S["c"]["damping"]))
    K = L.kinds(S)
    listed = []
    total = judged = 0
    for kind in ("x", "y", "z", "U", "FVAR"):
        n_out, n_all = L.outside(su, shx, K[kind], coordinate=kind in ("x", "y", "z"), items=listed)
        total += n_out
        judged += n_all
    return total, judged, [(S["names"][i], s, t) for i, s, t in listed]


def row_set(S, ts, f=1.0, p=1.0, weights=None):
    d = np.diag(S["N0"]) if weights is None else weights
    rows = []
    for t in ts:
        r = t * d ** p
        rows.append((r, f / float(r @ t)))
    return rows


def scan(case):
    S, shx = state_of(case)
    ts = null_vectors(S)
    base_total, judged, items = counts(S, shx, row_set(S, ts))
    print("\n## %s: %d directions, %d su judged; product's row: %d outside %s" % (
        case, len(ts), judged, base_total, ["%s %.2g/%.2g" % i for i in items][:8]))
    table = {}
    print("%6s" % "p \\ f" + " ".join("%5g" % f for f in F_VALUES))
    for p in P_VALUES:
        line = []
        for f in F_VALUES:
            n_out = counts(S, shx, row_set(S, ts, f, p))[0]
            table["p=%g f=%g" % (p, f)] = n_out
            line.append("%5d" % n_out)
        print("%6g" % p + " ".join(line))
    return dict(case=case, judged=judged, product=base_total, table=table)


if __name__ == "__main__":
    out = [scan(c) for c in sys.argv[1:]]
    (OUT / ("fit-%s.json" % "-".join(sys.argv[1:]))[:150]).write_text(json.dumps(out, indent=1))
