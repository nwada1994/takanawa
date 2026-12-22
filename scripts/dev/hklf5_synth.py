"""Synthetic HKLF 5 and .fab inputs for step T-0 (issue takanawa_private#9, docs/findings/hklf5-abin-twst.md).

Made-up structures (tests/shelxl/groups_synth.py: seven atoms of C, N, O, S) and the data of
their twin domains, written the way SHELXL reads HKLF 5: every reflection line ends with a
batch number; the lines of a composite reflection come first with negative batch numbers (the
components), the last line of the group has the positive batch number and carries the
observation.  The structure factors of the components are those of the integer indices written
on the lines, so a twin law is only a bookkeeping device here: `domain_indices` maps the index
of a reflection of domain 1 to the index it has in domain 2 (the law is a 3x3 integer matrix
applied to h, as SHELXL's TWIN does) and `overlap` says which reflections of domain 1 are
observed together with the domain-2 reflection (the rest are seen alone, as the reflections of a
split twin are).

Also the .fab of a part of the structure that is left out of the model (ABIN): A and B of the
omitted atoms, for the indices of the data, in the layout `fab_lines` writes.

Nothing here is used by takanawa itself: it makes inputs for runs against shelxl.
"""

from __future__ import annotations

import random
import sys
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from cctbx import miller
from cctbx.array_family import flex

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "tests" / "shelxl"))
import fourier_synth                    # noqa: E402
import groups_synth                     # noqa: E402

from takanawa import fourier_data       # noqa: E402
from takanawa.shelx import build        # noqa: E402


@dataclass
class Synth:
    cell: tuple
    sg: object
    atoms: list
    ins: str                            # the complete model, L.S. 0, HKLF 4, no FMAP and PLAN
    xs: object                          # its xray structure
    anomalous: object                   # S has f' = 0.3, f'' = 0.8 (DISP) in every model made from it (True), or the f'' given
    indices: list                       # the unique reflections of domain 1 (Friedel opposites apart
                                        # when the group has no centre), (h, k, l) tuples


def with_disp(ins, anomalous):
    """`ins` with the DISP of S that `anomalous` asks for: True is f' 0.3, f'' 0.8, a number is its f''."""
    if not anomalous:
        return ins
    fpp = 0.8 if anomalous is True else float(anomalous)
    return ins.replace("DISP $S 0 0 0", "DISP $S 0.3 %g 0" % fpp)


def structure(symbol="P 1 21/c 1", seed=7, d_min=0.9, anomalous=False, cell=None, elements=None):
    """The complete structure of `seed` and the unique reflections to `d_min`.  `anomalous`: True (S has f'' 0.8) or the f'' of S.
    `elements`: {atom number: element} for the atoms whose element is not the seed's (so that the model and name.fab both have an
    atom with f'')."""
    c, sg, atoms = groups_synth.make(symbol, seed, special=False)
    if cell is not None:
        c = cell
    for k, element in (elements or {}).items():
        atoms[k] = (element, atoms[k][1], atoms[k][2])
    ins = with_disp(fourier_synth.ins_text(c, sg, atoms, False, ls=0).replace("FMAP 2\nPLAN 20\n", ""), anomalous)
    xs = build.build(ins).xray_structure
    ms = xs.build_miller_set(anomalous_flag=not sg.is_centric(), d_min=d_min)
    return Synth(c, sg, atoms, ins, xs, anomalous, [tuple(int(v) for v in h) for h in ms.indices()])


def intensities(synth, indices, xs=None):
    """|F|^2 of the structure at the integer indices (any of them, symmetry is not applied)."""
    xs = xs if xs is not None else synth.xs
    factors, _ = fourier_data.structure_factors([tuple(h) for h in indices], xs.crystal_symmetry(), xs)
    return np.abs(np.asarray(factors)) ** 2


def apply_law(law, h):
    """The index h' = law h (law: nine integers, rows)."""
    m = np.array(law, dtype=int).reshape(3, 3)
    return tuple(int(v) for v in m @ np.array(h))


def hklf_line(h, value, sigma, batch=None, width=8):
    """One line of a reflection file: 3I4, 2F8.2 and (HKLF 5) I4."""
    text = "%4d%4d%4d%8.2f%8.2f" % (*h, value, sigma)
    if batch is not None:
        text += "%4d" % batch
    return text


def exti_multiplier(x, intensity, d, wavelength=0.71073):
    """SHELXL's extinction multiplier m = (1 + 0.001 x I lambda^3 / sin 2 theta)^(-1/2) of the intensity I (before the
    correction) at the spacing d."""
    sin_theta = wavelength / (2.0 * d)
    sin_two_theta = 2.0 * sin_theta * (1.0 - sin_theta ** 2) ** 0.5
    return (1.0 + 0.001 * x * intensity * wavelength ** 3 / sin_two_theta) ** -0.5


def hklf5(synth, laws, fractions, overlap=0.6, noise=0.0, seed=1, scale=3000.0, component_values="composite",
          domain_only=0.15, sigma_rel=0.03, sigma_abs=2.0, convention="fraction", extinction=None):
    """The lines of an HKLF 5 file and the reflections (list of dicts) they came from.

    `laws`: the twin laws (integer 3x3, as nine numbers) of domains 2, 3, ...: the index in domain k
    of the reflection h of domain 1 is laws[k-2] h (what TWIN does).  `fractions`: the volume
    fractions of domains 2, 3, ...; domain 1 has 1 - sum.  `overlap`: the share of the reflections
    of domain 1 that are seen together with the reflections of all the other domains (a composite
    reflection: the lines of the components, batch -k, and then the line with the positive batch
    number 1); the others of domain 1 are seen alone (batch 1).  `domain_only`: the share of the
    reflections of each other domain that are seen alone (a line with the positive batch number
    k, the reflection of domain k only).  `component_values`: what the lines of the components
    carry, 'composite' (the observation of the composite reflection, as TWINABS writes), 'own' (the
    component's own intensity) or 'zero'.  `convention` 'fraction': Fo^2 = sum_k x_k |F(h_k)|^2
    with x_1 = 1 - sum x_k; 'ratio': x_1 = 1.  Intensities are scaled so that the largest is `scale`.
    `extinction`: the coefficient x of EXTI (step T-1c): the intensity of a measurement is made m I of the mixed intensity I (before the
    correction) and the spacing of the line of its observation (hs[0]), the multiplier as `exti_multiplier` has it."""
    rng = random.Random(seed)
    x = [1.0 - sum(fractions)] + list(fractions)
    if convention == "ratio":
        x = [1.0] + list(fractions)
    entries = []                        # (kind, indices of the domains, batch of the positive line)
    for h in synth.indices:
        if rng.random() < overlap:
            entries.append(("composite", [h] + [apply_law(law, h) for law in laws], 1))
        else:
            entries.append(("single", [h], 1))
    for k in range(1, len(laws) + 1):
        for h in synth.indices:
            if rng.random() < domain_only:
                entries.append(("domain", [apply_law(laws[k - 1], h)], k + 1))
    all_indices = sorted({tuple(h) for _, hs, _ in entries for h in hs})
    fsq = dict(zip(all_indices, intensities(synth, all_indices)))
    values = []
    for kind, hs, batch in entries:
        if kind == "composite":
            values.append(sum(x[k] * fsq[h] for k, h in enumerate(hs)))
        else:
            values.append(x[batch - 1] * fsq[hs[0]])
    if extinction is not None:
        uc = synth.xs.unit_cell()
        values = [v * exti_multiplier(extinction, v, uc.d(hs_[0])) for (_, hs_, _), v in zip(entries, values)]
    top = max(values)
    out_lines, rows = [], []
    for (kind, hs, batch), value in zip(entries, values):
        v = value * scale / top
        sigma = sigma_rel * abs(v) + sigma_abs
        observed = v + (rng.gauss(0, sigma) if noise else 0.0)
        if kind == "composite":
            for k in range(len(hs) - 1, 0, -1):
                if component_values == "composite":
                    cv = observed
                elif component_values == "own":
                    cv = x[k] * fsq[hs[k]] * scale / top
                else:
                    cv = 0.0
                out_lines.append(hklf_line(hs[k], cv, sigma, -(k + 1)))
        out_lines.append(hklf_line(hs[0], observed, sigma, batch))
        rows.append({"h": hs[0], "kind": kind, "fo": observed, "sigma": sigma, "hs": hs, "batch": batch})
    out_lines.append(hklf_line((0, 0, 0), 0.0, 0.0, 0))
    return out_lines, rows


def ins_for(synth, hklf="HKLF 5", basf=None, twin=None, extra_before_fvar="", ls=0, lists=("LIST 4",),
            extra_lines=(), after_hklf=()):
    """The .ins of the complete model for the data: L.S. `ls`, `lists`, BASF, TWIN, further lines."""
    ins = synth.ins.replace("L.S. 0", "L.S. %d" % ls)
    ins = ins.replace("HKLF 4", hklf)
    head = []
    if twin is not None:
        head.append(twin)
    if basf is not None:
        head.append("BASF " + " ".join("%g" % b for b in basf))
    head += list(extra_lines)
    head += list(lists)
    ins = ins.replace("FVAR 1.0", "\n".join(head + ["FVAR 1.0"]))
    if after_hklf:
        ins = ins.replace("END", "\n".join(list(after_hklf) + ["END"]), 1)
    return ins


def fab_lines(synth, omitted, indices, layout="3I5-2F10.2"):
    """A and B of the structure factor of the atoms `omitted` (indices of synth.atoms) at `indices`."""
    sub = [a for k, a in enumerate(synth.atoms) if k in omitted]
    ins = fourier_synth.ins_text(synth.cell, synth.sg, sub, False, ls=0).replace("FMAP 2\nPLAN 20\n", "")
    xs = build.build(ins).xray_structure
    factors, _ = fourier_data.structure_factors([tuple(h) for h in indices], xs.crystal_symmetry(), xs)
    lines = []
    for h, f in zip(indices, np.asarray(factors)):
        if layout == "3I5-2F10.2":
            lines.append("%5d%5d%5d%10.2f%10.2f" % (*h, f.real, f.imag))
        elif layout == "3I4-2F8.2":
            lines.append("%4d%4d%4d%8.2f%8.2f" % (*h, f.real, f.imag))
        else:
            lines.append("%d %d %d %.4f %.4f" % (*h, f.real, f.imag))
    return lines


def raw_lines(synth, groups, scale_of, scale=3000.0, noise=0.0, seed=1, sigma_rel=0.03, sigma_abs=2.0,
              absolute=None, transform=None):
    """HKLF 5 lines from explicit groups, to test how the batch numbers are read.

    `groups`: a list of groups, each a list of (index, batch) in the order of the lines (the components
    first, the observation last, its batch positive).  The observation of a group is
    sum scale_of(batch) |F(index)|^2 over its members (`scale_of`: batch -> scale, by the convention
    under test), scaled so that the largest is `scale`.  Returns the lines."""
    rng = random.Random(seed)
    all_indices = sorted({tuple(h) for g in groups for h, _ in g})
    fsq = dict(zip(all_indices, intensities(synth, all_indices)))
    if transform is None:
        values = [sum(scale_of(b) * fsq[tuple(h)] for h, b in g) for g in groups]
    else:
        # transform(g, fsq) gives the intensity of a group (the extinction of a mixture, for one)
        values = [transform(g, fsq) for g in groups]
    top = max(values)
    out = []
    for g, value in zip(groups, values):
        v = value * scale / top if absolute is None else value * absolute
        sigma = sigma_rel * abs(v) + sigma_abs
        obs = v + (rng.gauss(0, sigma) if noise else 0.0)
        for h, b in g:
            out.append(hklf_line(h, obs, sigma, b))
    out.append(hklf_line((0, 0, 0), 0.0, 0.0, 0))
    return out


def is_absent(synth, h):
    """Whether the index h is systematically absent in the space group of the structure."""
    return bool(miller.set(synth.xs.crystal_symmetry(), flex.miller_index([tuple(int(v) for v in h)]),
                           anomalous_flag=False).sys_absent_flags().data()[0])


def absent_observation_groups(synth, law, n_absent=40, n_normal=100, d_far=2.2, d_near=(0.95, 1.5), kinds=(-1, -2), seed=1):
    """Explicit groups (lists of (index, batch), for `raw_lines`) of two kinds, shuffled: `n_normal` ordinary groups (a component of
    batch -2 at the index law h and an observation of batch 1 at h) and `n_absent` groups whose observation (batch 1) is a
    systematically absent index at high angle (d inside `d_near`) and whose component (batch -1 or -2 in turn, from `kinds`) is a
    present index at low angle (d above `d_far`), so that the spacing of the index that the extinction multiplier is made from
    (SHELXL: the last line of the group that is not absent, which is the component here) is far from that of the observation
    line (step T-1c, M1).  The cell and the group are those of the structure (P2(1)/c: h 0 l with l odd, d in the range of the
    absent indices of the default cell)."""
    import random
    rng = random.Random(seed)
    uc = synth.xs.unit_cell()
    absent_pool = [(h, 0, l) for l in range(1, 14, 2) for h in range(-9, 10)
                   if is_absent(synth, (h, 0, l)) and d_near[0] <= uc.d((h, 0, l)) <= d_near[1]]
    near_pool = [h for h in synth.indices if not is_absent(synth, h) and uc.d(tuple(h)) > d_far]
    ordinary = [h for h in synth.indices if not is_absent(synth, h) and not is_absent(synth, apply_law(law, h))]
    rng.shuffle(absent_pool)
    groups = []
    for i in range(n_absent):
        groups.append([(near_pool[rng.randrange(len(near_pool))], int(kinds[i % len(kinds)])), (absent_pool[i % len(absent_pool)], 1)])
    for h in rng.sample(ordinary, min(n_normal, len(ordinary))):
        groups.append([(apply_law(law, h), -2), (h, 1)])
    rng.shuffle(groups)
    return groups


def subset_ins(synth, keep, ls=0, hklf="HKLF 4", extra_lines=(), fvar="1.0", lists=("LIST 4",)):
    """The .ins of the atoms `keep` (indices into synth.atoms) only; the omitted atoms come in the .fab."""
    sub = [a for k, a in enumerate(synth.atoms) if k in keep]
    ins = fourier_synth.ins_text(synth.cell, synth.sg, sub, False, ls=ls).replace("FMAP 2\nPLAN 20\n", "")
    ins = with_disp(ins, synth.anomalous)
    ins = ins.replace("HKLF 4", hklf)
    head = list(extra_lines) + list(lists)
    return ins.replace("FVAR 1.0", "\n".join(head + ["FVAR %s" % fvar]))


def partial_factors(synth, keep, indices):
    """(F of the atoms kept, F of the others) at the indices, both as complex arrays (no scale)."""
    out = []
    for subset in (set(keep), set(range(len(synth.atoms))) - set(keep)):
        sub = [a for k, a in enumerate(synth.atoms) if k in subset]
        ins = fourier_synth.ins_text(synth.cell, synth.sg, sub, False, ls=0).replace("FMAP 2\nPLAN 20\n", "")
        ins = with_disp(ins, synth.anomalous)
        xs = build.build(ins).xray_structure
        f, _ = fourier_data.structure_factors([tuple(h) for h in indices], xs.crystal_symmetry(), xs)
        out.append(np.asarray(f))
    return out


def fab_text(indices, factors, layout="3I5-2F10.2"):
    lines = []
    for h, f in zip(indices, factors):
        if layout == "3I5-2F10.2":
            lines.append("%5d%5d%5d%10.2f%10.2f" % (*h, f.real, f.imag))
        elif layout == "3I4-2F8.2":
            lines.append("%4d%4d%4d%8.2f%8.2f" % (*h, f.real, f.imag))
        elif layout == "3I4-2F10.4":
            lines.append("%4d%4d%4d%10.4f%10.4f" % (*h, f.real, f.imag))
        elif layout == "free":
            lines.append("%d %d %d %.4f %.4f" % (*h, f.real, f.imag))
        else:
            raise ValueError(layout)
    lines.append("   0   0   0    0.00    0.00" if layout != "3I5-2F10.2" else "    0    0    0      0.00      0.00")
    return "\n".join(lines) + "\n"
