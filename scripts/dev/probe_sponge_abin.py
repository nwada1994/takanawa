"""Sponge combinations, step B: ABIN with a space group that has no centre of symmetry (docs/findings/sponge-combinations.md).

Experiments that were run to find out what shelxl does with a .fab when the group has no centre: which index of a Friedel
pair a line may be at, what the opposite index gets (the same A + iB, its conjugate, nothing), and the phase carried to the
other indices of a class.  Each `exp_*` is one question; the output goes to out/sponge/exp/<group>/<name>/ (outside git)
and the function returns the text that answers it.
`PYTHONPATH=src env/bin/python scripts/dev/probe_sponge_abin.py <exp name> ...` runs the ones named.

The synthetic structures, the data and the .fab text are those of hklf5_synth.py (step T-0) and probe_t3_abin.py (step T-3).
"""

from __future__ import annotations

import re
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))

import hklf5_synth as hs            # noqa: E402
import probe_t3_abin as t3          # noqa: E402
import t0_run                       # noqa: E402

t0_run.ROOT = Path(__file__).resolve().parents[2] / "out" / "sponge" / "exp"

K = 0.99
KEEP = [0, 1, 2, 3, 4]


def base(symbol="P 21 21 21", d_min=1.0, seed=7, cell=None, anomalous=True):
    return hs.structure(symbol, seed=seed, d_min=d_min, cell=cell, anomalous=anomalous)


def result(d):
    """(wR2, R1, the errors) that shelxl wrote for the run in the directory."""
    text = t0_run.text(d, ".lst")
    r1 = re.search(r"R1 = (\S+) for\s+\d+ Fo > 4sig\(Fo\) and (\S+) for all", text)
    wr2 = re.search(r"wR2 = (\S+), GooF", text)
    errors = [l.strip() for l in (d / "stdout.txt").read_text().splitlines() if "**" in l or "No partial" in l][:3]
    return {"wR2": wr2.group(1) if wr2 else None, "R1": r1.group(2) if r1 else None, "errors": errors}


def run(group, name, s, indices, fab_indices, fab_values, ls=0, extra=("ABIN",), noise=0.0, keep=KEEP, data_indices=None):
    """shelxl on the data of the whole structure at `indices` (k^2 |F_kept + F_omitted|^2) with the model of the atoms kept and a
    .fab of the lines at `fab_indices` with `fab_values`."""
    lines, _ = t3.data_lines(s, indices, keep, K, noise=noise)
    ins = hs.subset_ins(s, keep, ls=ls, extra_lines=list(extra), fvar="%g" % K)
    d = t0_run.run(group, name, ins, lines, fab=hs.fab_text(fab_indices, fab_values, "3I4-2F10.4"))
    return d, result(d)


def exp_friedel(symbol="P 21 21 21", seed=7):
    """The line of one member of a Friedel pair, and the other member: what A + iB does the opposite index get?"""
    s = base(symbol, seed=seed)
    idx = [tuple(h) for h in s.indices]
    _, f_omit = hs.partial_factors(s, KEEP, idx)
    f_omit = np.asarray(f_omit)
    by = dict(zip(idx, f_omit))
    out = ["%s: %d reflections, B nonzero for %d" % (symbol, len(idx), int(np.sum(np.abs(f_omit.imag) > 0.05)))]

    def lines_of(select):
        chosen = [h for h in idx if select(h)]
        return chosen, np.array([by[h] for h in chosen])

    def positive(h):
        return h > tuple(-v for v in h)

    cases = {
        "full": (idx, f_omit),
        "half_positive": lines_of(positive),
        "half_negative": lines_of(lambda h: not positive(h)),
        "full_minus_same": (idx, np.array([by[h] if positive(h) else by[tuple(-v for v in h)] for h in idx])),
        "full_minus_conj": (idx, np.array([by[h] if positive(h) else np.conj(by[tuple(-v for v in h)]) for h in idx])),
    }
    for name, (fab_idx, values) in cases.items():
        _, r = run("friedel_" + symbol.replace(" ", ""), name, s, idx, fab_idx, values)
        out.append("%-18s %s" % (name, r))
    return "\n".join(out)


def equivalents(s, indices, seed=3):
    """For each index a random index of its class under the proper operations of the group (no inversion), the index itself too."""
    import random
    from cctbx import miller
    rng = random.Random(seed)
    group = s.xs.space_group()
    out = []
    for h in indices:
        equivalent = list(miller.sym_equiv_indices(group, h).indices())
        images = sorted({tuple(int(v) for v in e.h()) for e in equivalent})
        out.append(rng.choice(images))
    return out


def exp_equivalent(symbol="P 21 21 21", seed=7):
    """A line at a random index of the class of the reflection (rotations and screws of the group, no inversion), with the true A + iB
    there: does shelxl carry A + iB to the index of the data with the phase of the operation?"""
    s = base(symbol, seed=seed)
    idx = [tuple(h) for h in s.indices]
    out = []
    for name, seed2 in (("random_a", 3), ("random_b", 4)):
        chosen = equivalents(s, idx, seed2)
        _, f_omit = hs.partial_factors(s, KEEP, chosen)
        _, r = run("equivalent_" + symbol.replace(" ", ""), name, s, idx, chosen, np.asarray(f_omit))
        out.append("%-12s %s" % (name, r))
    return "\n".join(out)


def pairs_of(idx):
    """([(h, -h) for the pairs of Friedel mates that are both in idx], [h for those whose mate is not])."""
    present = set(idx)
    pairs, singles, done = [], [], set()
    for h in idx:
        m = tuple(-v for v in h)
        if h in done:
            continue
        if m in present and m != h:
            pairs.append((h, m))
            done.update((h, m))
        else:
            singles.append(h)
            done.add(h)
    return pairs, singles


def exp_order(symbol="P 21 21 21", seed=7):
    """Both members of a Friedel pair in the .fab, the value of the second written wrongly (the same as the first, not the
    conjugate): which one does shelxl use for the second index -- the line at it, whatever the order, or the later of the two?
    wR2 0 means that the value at the index was the true one (the conjugate)."""
    s = base(symbol, seed=seed)
    idx = [tuple(h) for h in s.indices]
    pairs, singles = pairs_of(idx)
    _, f_omit = hs.partial_factors(s, KEEP, idx)
    by = dict(zip(idx, np.asarray(f_omit)))
    out = ["%d pairs, %d single indices" % (len(pairs), len(singles))]

    def fab(lines):
        return [h for h, _ in lines], np.array([v for _, v in lines])

    # a: h then -h, -h wrong (same as h)
    cases = {}
    cases["h_then_minus_wrong"] = [(h, by[h]) for h, m in pairs for h in (h,)] and \
        [item for h, m in pairs for item in ((h, by[h]), (m, by[h]))] + [(h, by[h]) for h in singles]
    cases["minus_then_h_wrong"] = [item for h, m in pairs for item in ((m, by[h]), (h, by[h]))] + [(h, by[h]) for h in singles]
    # b: -h right, h wrong -> in the two orders (h wrong means the same as the true value at -h)
    cases["h_wrong_then_minus_right"] = [item for h, m in pairs for item in ((h, by[m]), (m, by[m]))] + [(h, by[h]) for h in singles]
    cases["minus_right_then_h_wrong"] = [item for h, m in pairs for item in ((m, by[m]), (h, by[m]))] + [(h, by[h]) for h in singles]
    for name, lines in cases.items():
        fab_idx, values = fab(lines)
        _, r = run("order_" + symbol.replace(" ", ""), name, s, idx, fab_idx, values)
        out.append("%-26s %s" % (name, r))
    return "\n".join(out)


def exp_friedel_half(symbol="P 21 21 21", seed=7):
    """Only one member of each Friedel pair in the .fab (the single indices as well): the first of the pair in the order of the data,
    the second, a random one; does shelxl derive the other as the conjugate?"""
    import random
    s = base(symbol, seed=seed)
    idx = [tuple(h) for h in s.indices]
    pairs, singles = pairs_of(idx)
    _, f_omit = hs.partial_factors(s, KEEP, idx)
    by = dict(zip(idx, np.asarray(f_omit)))
    rng = random.Random(5)
    out = ["%d pairs, %d single indices" % (len(pairs), len(singles))]
    cases = {
        "first": [h for h, m in pairs] + singles,
        "second": [m for h, m in pairs] + singles,
        "random": [rng.choice(pair) for pair in pairs] + singles,
    }
    for name, chosen in cases.items():
        _, r = run("friedel_half_" + symbol.replace(" ", ""), name, s, idx, chosen, np.array([by[h] for h in chosen]))
        out.append("%-8s %s" % (name, r))
    return "\n".join(out)


def exp_twin(symbol="P 21 21 21", seed=20, fraction=0.3):
    """ABIN with an inversion twin: the data of the twin of the whole structure,
    Fo^2 = k^2 ((1 - x) |F_kept + A + iB|^2 (h) + x |F_kept + A + iB|^2 (-h)), the .fab of the omitted atoms for every index.  Does shelxl add
    A + iB of the component's own index (-h) to F of the second component?  wR2 0 and BASF = x say yes (the way the combination
    of a metric-preserving law and a centrosymmetric ABIN was seen to work, T-0)."""
    s = base(symbol, seed=seed)
    idx = [tuple(h) for h in s.indices]
    minus = [tuple(-v for v in h) for h in idx]
    f_keep, f_omit = hs.partial_factors(s, KEEP, idx)
    f_keep_m, f_omit_m = hs.partial_factors(s, KEEP, minus)
    values = K * K * ((1 - fraction) * np.abs(f_keep + f_omit) ** 2 + fraction * np.abs(f_keep_m + f_omit_m) ** 2)
    lines = [hs.hklf_line(h, float(x), 0.03 * abs(float(x)) + 2.0) for h, x in zip(idx, values)] + ["   0   0   0    0.00    0.00"]
    out = []
    for name, extra in (("twin_basf", ["ABIN", "TWIN", "BASF 0.2"]), ("twin_fixed", ["ABIN", "TWIN"])):
        ins = hs.subset_ins(s, KEEP, ls=8, extra_lines=extra, fvar="%g" % K)
        d = t0_run.run("twin_" + symbol.replace(" ", ""), name, ins, lines, fab=hs.fab_text(idx, np.asarray(f_omit), "3I4-2F10.4"))
        lst = t0_run.text(d, ".lst")
        basf = re.findall(r"^\s*\d+\s+(\S+)\s+(\S+)\s+\S+\s+BASF  1\s*$", lst, re.M)
        out.append("%-11s %s BASF rows %s" % (name, result(d), basf[-1:] if basf else None))
    return "\n".join(out)


def main(argv):
    names = argv or [n for n in globals() if n.startswith("exp_")]
    for name in names:
        print("#", name)
        print(globals()[name]())
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
