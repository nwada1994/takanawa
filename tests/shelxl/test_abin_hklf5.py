"""ABIN with HKLF 5 data against shelxl (issue #9, the second of the 0.4.0 steps, docs/findings/hklf5-abin-twst.md, `ABIN and HKLF 5`).

shelxl adds A + iB of name.fab to the structure factor of every line of a group, at the index written on the line:
Fc^2 of a measurement is k^2 sum_j x_j |F(h_j) + A(h_j) + iB(h_j)|^2 (the components too: the .fab has a line for every class that a
line of the data is in).  These tests hold takanawa to what `test_abin.agree` holds it to for HKLF 4 (the statistics and the parameters
at L.S. 0 and 15, the sections and lines of name.lst and of the standard output, the table of the most disagreeable reflections, the
.fcf of LIST 4 and 6, the difference map and the Q peaks), for the groups of the synthetic inputs of test_hklf5.py: the data are those of
the whole structure, the model has some of the atoms and name.fab the others (scripts/dev/hklf5_synth.py).
"""

import random
import re
from pathlib import Path

import numpy as np
import pytest

import test_abin as a
import test_hklf5 as t
from takanawa import job
from takanawa.dev import compare, shelxl

hs = t.hs
pytestmark = t.pytestmark

K = a.K
KEEP = a.KEEP
LAW2, LAW3 = t.LAW2, t.LAW3
# the laws that keep a monoclinic b or an orthorhombic cell's metric (hklf5_synth makes the data of any integer law)
LAW_P4 = (0, 1, 0, 1, 0, 0, 0, 0, -1)
LAW_P21 = (-1, 0, 0, 0, -1, 0, 0, 0, 1)

FORMS = {
    "P2(1)/c": dict(symbol="P 1 21/c 1", cell=t.CELL, laws=[LAW2], fractions=[0.3], anomalous=False, seed=7),
    "P-1": dict(symbol="P -1", cell=(7.9, 6.4, 10.8, 88.0, 97.5, 91.0), laws=[LAW2], fractions=[0.3], anomalous=False, seed=5, data=2),
    "P2(1)2(1)2(1) with f''": dict(symbol="P 21 21 21", cell=(7.9, 6.4, 10.8, 90.0, 90.0, 90.0), laws=[LAW2], fractions=[0.3], anomalous=True, seed=6),
    "P2(1) with f''": dict(symbol="P 1 21 1", cell=t.CELL, laws=[LAW_P21], fractions=[0.3], anomalous=True, seed=7),
    "P4 with f''": dict(symbol="P 4", cell=(7.1, 7.1, 9.3, 90, 90, 90), laws=[LAW_P4], fractions=[0.3], anomalous=True, seed=7),
    "P2(1)/c, three domains": dict(symbol="P 1 21/c 1", cell=t.CELL, laws=[LAW2, LAW3], fractions=[0.3, 0.2], anomalous=False, seed=7),
}
# The groups with a polar axis (P2(1): y, P4: z).  The origin along it is fixed by a row of each program that is not the same (spec D-127,
# I-9 (A)): shelxl's keeps the heavy atom's coordinate along the axis nearly where it was (its su 2e-5), takanawa's less.  Without ABIN the
# whole structure moves along the axis, the same for every atom (test_hklf5.POLAR_BOUNDS: 6e-5 at most); with ABIN the structure is no
# longer free to move (A + iB of name.fab is where it is), so the atoms differ by a different amount each, up to 0.3 su: the same structure as
# HKLF 4 data with ABIN does it by as much and with the other sign (`test_the_polar_axis_with_abin_differs_as_much_for_hklf4_data`; both
# programs converge: 40 and 100 cycles give the same).  The limits are the differences seen (y of P2(1) 1.5e-4 (0.0009 A), z of P4 7e-5
# (0.0006 A), the other coordinates 3e-5 (0.0003 A)) with a margin of a third.
POLAR = {"P2(1) with f''": "y", "P4 with f''": "z"}
POLAR_BOUNDS = {"y": {r"^S\d y su$": 2.5e-4, r"^\w+ y su$": 6e-5, r"^\w+ y$": 2e-4, r"^\w+ [xz]$": 4e-5, r"^\w+ [xz] su$": 4e-5},
                "z": {r"^S\d z su$": 2.5e-4, r"^\w+ z su$": 6e-5, r"^\w+ z$": 1e-4}}
POLAR_FCF = {"fc2": 0.12}


def indices_of(lines):
    """The indices written on the lines of an HKLF 5 file (not the terminating line), in the order of the file."""
    return [(int(l[0:4]), int(l[4:8]), int(l[8:12])) for l in lines if l[:12].split() != ["0", "0", "0"]]


def case(form, ls=0, noise=1.0, seed=1, lists=("LIST 6",), fmap=False, extra=("ABIN",), keep=KEEP, d_min=1.0, layout="3I4-2F10.4",
         hkl_seed=None, **kw):
    """(.ins, hkl lines, .fab text) for the form: the data are the whole structure's (the lines of `hs.hklf5` with k^2 = K^2: the
    intensity of every line is made of F of the atoms kept and F of the others at the index written on it), the model has the atoms `keep`,
    name.fab has A + iB of the others at every index that a line is written at, once."""
    f = dict(FORMS[form], **kw)
    seed = f.pop("data", seed)          # (the seed of the noise of the data: a form may have one that avoids a border of a printed digit)
    s = hs.structure(f["symbol"], seed=f["seed"], d_min=d_min, cell=f["cell"], anomalous=f["anomalous"])
    options = dict(overlap=0.6, seed=seed)
    scale = _scale(s, f, options)
    lines, rows = hs.hklf5(s, f["laws"], f["fractions"], noise=noise, scale=scale, **options)
    seen = sorted(set(indices_of(lines)))
    _, omitted = hs.partial_factors(s, list(keep), seen)
    extra = list(extra) + (["FMAP 2", "PLAN 20"] if fmap else []) + ["BASF " + " ".join("%g" % x for x in f["fractions"])]
    ins = hs.subset_ins(s, list(keep), ls=ls, hklf="HKLF 5", extra_lines=extra, fvar="%g" % K, lists=lists)
    return ins, lines, hs.fab_text(seen, omitted, layout)


def _scale(s, f, options):
    """The `scale` of `hs.hklf5` that makes K^2 the scale of the data: it scales the lines so that the largest intensity is `scale`, so
    the data are K^2 sum x_j |F|^2 when `scale` is K^2 times the largest sum x_j |F|^2."""
    _, rows = hs.hklf5(s, f["laws"], f["fractions"], noise=0.0, scale=1.0, **options)
    x = [1.0 - sum(f["fractions"])] + list(f["fractions"])
    # (the intensity of a measurement of a composite reflection is the sum over its domains, a single one has its domain's)
    keys = sorted({tuple(h) for r in rows for h in r["hs"]})
    values = dict(zip(keys, hs.intensities(s, keys)))
    mixed = [sum(x[k] * values[tuple(h)] for k, h in enumerate(r["hs"])) if r["kind"] == "composite" else x[r["batch"] - 1] * values[tuple(r["hs"][0])]
             for r in rows]
    return K * K * max(mixed)


def agree(tmp_path, form, ls, **kw):
    """`test_abin.agree` for the form: the lines of the absolute structure that shelxl writes and takanawa does not (a group with no centre:
    D-107, D-145) and the origin along a polar axis are the known differences; a map as flat as 0.12 e/A^3 is noise."""
    ins, lines, fab = case(form, ls=ls, fmap=True, **kw)
    polar = POLAR.get(form) if ls else None
    options = dict(known=POLAR_BOUNDS[polar] if polar else (), weak_peak=True, flat=0.12, table=not polar, known_fcf=POLAR_FCF if polar else None)
    if FORMS[form]["anomalous"]:
        options["known_check"] = dict.fromkeys(t.listing_check.ABSOLUTE)
    a.agree(tmp_path, ins, lines, fab, **options)


@pytest.mark.parametrize("ls", [0, 15])
def test_two_domains_with_abin_agree_with_shelxl(tmp_path, ls):
    agree(tmp_path, "P2(1)/c", ls)


@pytest.mark.slow
@pytest.mark.parametrize("ls", [0, 15])
@pytest.mark.parametrize("form", [f for f in FORMS if f != "P2(1)/c"])
def test_the_other_groups_and_three_domains_with_abin_agree_with_shelxl(tmp_path, form, ls):
    agree(tmp_path, form, ls)
