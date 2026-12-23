"""Compare the sections of name.lst about the reflections (step L-6b,
docs/findings/listing-reflections.md) with shelxl's.

From `Why rejected` (or the counts of the rejected reflections, or `Reflections read`) to the end of
`Reflection statistics`: the rows of the rejected reflections, the counts, `Reflections read`, the
ranges and Max. 2-theta, the absence violations, the inconsistent equivalents, `Unique reflections`,
R(int), the data memory (its figures are measured, so the line is compared by its layout) and the
statistics, line for line with the blank lines between them, and the blank lines in front of the block
(after the line `Floating origin restraints generated`, which takanawa writes where shelxl does
(listing_values.floating_origin), shelxl and takanawa leave one more: an input with that line is compared as the
others are).

Also the synthetic input of the survey of the step (the saved COD input 1573263 with its reflections
in a random order, SHEL and OMIT's limit together, absent measurements added and equivalents added so
that their esd of the mean is 4.6 ... 5.4 times their sigma), which the shelxl tests and
scripts/dev/probe_listing_reflections.py use.  Development tool (needs shelxl through dev.shelxl.run).
"""

from __future__ import annotations

import difflib
import math
import random
import re

import numpy as np

from . import listing_format_check as lfc

START = re.compile(r"Why rejected \(first 50|^ +\d+  (Reflections outside|Systematically absent reflections rejected)"
                   r"|^ +\d+  Reflections read, of which")
END = re.compile(r"^ Unique (reflections possible \(Laue group\)|Friedel pairs possible)")
MEMORY = re.compile(r"^ Maximum memory for data reduction =.*$")


def block(listing):
    """The lines of the reflection sections of a listing (the blank lines before the first line included,
    trailing blanks cut, the measured memory line replaced), or []."""
    lines = listing.split("\n")
    start = next((k for k, line in enumerate(lines) if START.search(line)), None)
    if start is None:
        return []
    stop = max((k for k, line in enumerate(lines) if END.match(line)), default=None)
    if stop is None:
        return []
    first = start
    # the heading has no line of its own before the rows: the block starts at the heading line
    while first > 0 and not lines[first - 1].strip():
        first -= 1
    return [" Maximum memory for data reduction = #" if MEMORY.match(line) else line.rstrip()
            for line in lines[first:stop + 1]]


def differences(shelxl_listing, takanawa_listing):
    """The unified diff (as a list of lines) of the reflection sections of the two listings; empty when they
    agree.  The number of blank lines in front of the block is compared as well."""
    a, b = block(shelxl_listing), block(takanawa_listing)

    def split(lines):
        n = 0
        while n < len(lines) and not lines[n]:
            n += 1
        return n, lines[n:]
    (na, ra), (nb, rb) = split(a), split(b)
    diff = list(difflib.unified_diff(ra, rb, "shelxl", "takanawa", lineterm="", n=2))
    if na != nb:
        diff.append("blank lines in front of the block: shelxl %d, takanawa %d" % (na, nb))
    return diff


# --- the synthetic input -------------------------------------------------------------------------

SEED = 20261121
TARGET_RATIOS = (4.6, 4.8, 4.9, 5.1, 5.2, 5.4)
CELL = (6.1616, 22.3074, 5.0396)
BETA = math.radians(99.356)


def read_hkl(text):
    rows = []
    for line in text.splitlines():
        h, k, l = int(line[0:4]), int(line[4:8]), int(line[8:12])
        if (h, k, l) == (0, 0, 0):
            break
        rows.append((h, k, l, float(line[12:20]), float(line[20:28])))
    return rows


def hkl_line(row):
    return "%4d%4d%4d%8.2f%8.2f" % row


def ratio_of(measurements):
    """The esd of the mean over the sigma of the measurements, as the listing works them (single precision)."""
    i = np.array([m[0] for m in measurements], dtype=np.float32)
    s = np.array([m[1] for m in measurements], dtype=np.float32)
    w = np.where(i > 3 * s, i / s**2, np.float32(3) / s).astype(np.float32)
    mean = (w * i).sum(dtype=np.float32) / w.sum(dtype=np.float32)
    n = np.float32(len(i))
    sigma_int = np.abs(i - mean).sum(dtype=np.float32) / (n * np.sqrt(n - 1))
    sigma_ext = np.sqrt(1 / (1 / s**2).sum(dtype=np.float32))
    return float(sigma_int / sigma_ext)


def with_ratio(first, target, n_extra):
    """The intensities of n_extra equivalents (the sigma of `first`) for which the esd of the mean is
    `target` times the sigma of the measurements: the first value written with two decimals."""
    i1, s1 = first
    lo, hi = i1, i1 * 400.0 + 1000.0
    for _ in range(80):
        mid = (lo + hi) / 2
        if ratio_of([first, *[(round(mid, 2), s1)] * n_extra]) < target:
            lo = mid
        else:
            hi = mid
    return [(round(hi, 2), s1)] * n_extra


def _d(h, k, l):
    sb = math.sin(BETA)
    s2 = ((h / CELL[0])**2 + (l / CELL[2])**2 - 2 * h * l * math.cos(BETA) / (CELL[0] * CELL[2])) / sb**2 \
        + (k / CELL[1])**2
    return 1 / math.sqrt(s2)


def synthetic_hkl(hkl_text):
    """The reflections of the saved input 1573263 (P2(1)/c) as the survey of step L-6b changed them: the
    classes of twelve general reflections replaced by 2 or 3 measurements of ours (the esd of the mean is
    4.6, 4.8, 4.9, 5.1, 5.2 and 5.4 times the sigma: the last three are the inconsistent equivalents),
    88 absent measurements (d > 0.9 A) added, and all in a random order.  Returns the text of the .hkl."""
    rng = random.Random(SEED)
    rows = read_hkl(hkl_text)

    def key(r):
        h, k, l = r[:3]
        return min((h, k, l), (-h, k, -l), (-h, -k, -l), (h, -k, l))
    classes = sorted({key(r) for r in rows if r[0] != 0 and r[1] != 0 and r[2] != 0
                      and 1.0 < _d(*r[:3]) < 3.0})
    rng.shuffle(classes)
    chosen = classes[:12]
    dropped = set(chosen)
    rows = [r for r in rows if key(r) not in dropped]
    added = []
    todo = [(n_extra, target) for n_extra in (1, 2) for target in TARGET_RATIOS]
    for (n_extra, target), (h, k, l) in zip(todo, chosen):
        i1, s1 = 120.0, 4.0
        added.append((h, k, l, i1, s1))
        for (eh, ek, el), (i2, s2) in zip([(h, -k, l), (-h, -k, -l)][:n_extra],
                                          with_ratio((i1, s1), target, n_extra)):
            added.append((eh, ek, el, i2, s2))
    for k in range(1, 24, 2):
        for rep in range(6):
            added.append((0, k if rep % 2 else -k, 0, round(30 + 3 * rep + k, 2), 1.0))
    for h in range(1, 5):
        for l in (1, 3):
            added.append((h, 0, l, 25.0 + h, 1.0))
            added.append((-h, 0, l, 25.0 + l, 1.0))
    everything = rows + added
    rng.shuffle(everything)
    return "\n".join(hkl_line(r) for r in everything) + "\n   0   0   0    0.00    0.00\n"


def shifted_hkl(hkl_text, scale, shift, fraction, noise, seed=1):
    """The reflections of a P 2(1)/c input with weak and negative intensities (step L-6s): every intensity
    becomes scale * I - shift * sigma + noise * sigma * N(0, 1), where the shift is for the classes picked
    with the probability `fraction` (the same for all the measurements of a class); the sigmas stay.  Where
    the data are weak the sum of the intensities is small beside the sum of the sigmas, and what
    R(sigma) = sum sigma / sum I makes of the negative ones shows (docs/findings/listing-reflections.md,
    section 11).  Returns the text of the .hkl."""
    rng = np.random.default_rng(seed)
    picked = {}
    out = []
    for h, k, l, i, sigma in read_hkl(hkl_text):
        key = min((h, k, l), (-h, k, -l), (-h, -k, -l), (h, -k, l))
        if key not in picked:
            picked[key] = rng.random() < fraction
        value = scale * i - (shift * sigma if picked[key] else 0.0) + noise * sigma * rng.standard_normal()
        out.append(hkl_line((h, k, l, value, sigma)))
    return "\n".join(out) + "\n   0   0   0    0.00    0.00\n"


def run_both(ins_text, hkl_text, workdir, name, mem="2g", flags=("-t1",), shelxl_may_stop=False):
    """shelxl and takanawa on the same input ({program: (standard output, name.lst)}); see
    listing_format_check.run_both."""
    return lfc.run_both(ins_text, hkl_text, workdir, name, mem=mem, flags=flags, shelxl_may_stop=shelxl_may_stop)
