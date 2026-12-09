"""Step R-2: made-up structures with iodine atoms (nothing of CCDC's coordinates, cell or reflections is used), in a polar
space group (C2, P2_1) and, as a control, in P2_1/c: the number of heavy atoms, the disorder (PART 1/2 tied by free
variables) and the restraints are varied, and the su of the first cycle of SHELXL (L.S. 1, the su of the matrix at the
input structure, which is the structure the data were made from) are put against those of takanawa's rows
(probe_r2_cov.dump and probe_r2_survey.evaluate, offline).

    PYTHONPATH=src:scripts/dev:tests/shelxl env/bin/python scripts/dev/probe_r2_synth.py CASE [CASE ...]
    PYTHONPATH=src:scripts/dev:tests/shelxl env/bin/python scripts/dev/probe_r2_synth.py recount CASE [CASE ...]   (offline)

CASE is one of CASES (the name says the group, the number of iodine atoms, d for disorder, r for restraints).
SHELXL goes through the cache of r2_plugin (one run per case, counted in out/r2/shelxl-runs.log).
"""
from __future__ import annotations

import io
import json
import random
import sys
from pathlib import Path

import numpy as np
from cctbx import crystal, sgtbx, uctbx, xray
from cctbx.array_family import flex

import eadp_synth as E
import probe_r2_cov as C
import probe_r2_lib as L
import probe_r2_survey as V
import r2_plugin
from takanawa.shelx import build

OUT = C.OUT
E.SYSTEMS.update({"C 1 2 1": "mono", "P 1 21 1": "mono", "P 1 21/c 1": "mono"})
E.DISP["I"] = (-0.3257, 6.8362)

# name: (space group symbol, number of iodine atoms, disorder, restraints, seed)
CASES = {
    "c2-i1": ("C 1 2 1", 1, False, False, 11),
    "c2-i4": ("C 1 2 1", 4, False, False, 12),
    "c2-i12": ("C 1 2 1", 12, False, False, 13),
    "c2-i12-d": ("C 1 2 1", 12, True, False, 14),
    "c2-i12-dr": ("C 1 2 1", 12, True, True, 15),
    "c2-i24-dr": ("C 1 2 1", 24, True, True, 16),
    "p21-i4": ("P 1 21 1", 4, False, False, 17),
    "p21-i12-dr": ("P 1 21 1", 12, True, True, 18),
    "p21c-i12-dr": ("P 1 21/c 1", 12, True, True, 19),
    "c2-i0-dr": ("C 1 2 1", 0, True, True, 20),
}


def make_atoms(symbol, n_heavy, disorder, seed, n_light=16):
    rng = random.Random(seed)
    sg = sgtbx.space_group_info(symbol).group()
    cell = E._cell("mono", rng)
    cell = tuple(round(x, 4) for x in sg.average_unit_cell(uctbx.unit_cell(cell)).parameters())
    scale = 1.25 + 0.04 * n_heavy
    cell = (round(cell[0] * scale, 3), round(cell[1] * scale, 3), round(cell[2] * scale, 3)) + cell[3:]
    uc = uctbx.unit_cell(cell)
    cs = crystal.symmetry(unit_cell=uc, space_group=sg)
    chain = None
    for _ in range(500):
        chain = E._chain(cell, sg, rng, n_light, ("C", "C", "C", "N"), 1.25)
        if chain is not None:
            break
    light = [(rng.choice(("C", "C", "C", "N")), [round(c, 5) for c in xyz], tuple(round(v, 5) for v in E._u_cif(uc, rng)))
             for xyz in chain]
    heavy = []
    sites = [xyz for _, xyz, _ in light]
    tries = 0
    while len(heavy) < n_heavy and tries < 20000:
        tries += 1
        xyz = [round(rng.random(), 5) for _ in range(3)]
        trial = sites + [xyz]
        xs = xray.structure(crystal.special_position_settings(cs, min_distance_sym_equiv=0.5))
        for k, s in enumerate(trial):
            xs.add_scatterer(xray.scatterer(label="A%d" % k, site=s, u=0.03, scattering_type="C"))
        if xs.special_position_indices().size():
            continue
        table = xs.pair_asu_table(distance_cutoff=3.0).extract_pair_sym_table()
        if any(len(row) for i, row in enumerate(table) if i == len(trial) - 1) or \
                any(len(row.get(len(trial) - 1, ())) for row in table):
            continue
        sites = trial
        u = tuple(round(v * 2.2, 5) for v in E._u_cif(uc, rng))
        heavy.append(("I", xyz, u))
    if len(heavy) < n_heavy:
        raise RuntimeError('only %d of %d iodine atoms placed' % (len(heavy), n_heavy))
    return cell, sg, light, heavy, rng


def ins_text(symbol, n_heavy, disorder, restraints, seed):
    cell, sg, light, heavy, rng = make_atoms(symbol, n_heavy, disorder, seed)
    n_free = 4
    fvar = "1.0 " + " ".join(["0.45", "0.55", "0.40", "0.60"][:n_free])
    elements = ["C", "N", "I"] if heavy else ["C", "N"]
    z = len(sg.all_ops())
    counts = {"C": sum(a[0] == "C" for a in light) * z, "N": sum(a[0] == "N" for a in light) * z, "I": len(heavy) * z}
    lines = E.header(cell, sg, elements, ls=1, wght="0.05 0.5", fvar=fvar, units=counts)
    lines = [l.replace("CELL 0.71073", "CELL 1.54184") for l in lines]
    extra = []
    names = []
    for k, (e, xyz, u) in enumerate(light):
        names.append("%s%d" % (e, k + 1))
    if restraints and len(light) > 3:
        for a, b in zip(names[:-1], names[1:]):
            extra.append("DFIX 1.50 0.02 %s %s" % (a, b))
        extra.append("SIMU 0.04 0.08 %s > %s" % (names[0], names[-1]))
        extra.append("RIGU %s > %s" % (names[0], names[-1]))
    atoms = []
    for k, (e, xyz, u) in enumerate(light):
        atoms.append(E.atom_line(names[k], elements.index(e) + 1, xyz, u=u))
    hnames = []
    if disorder and heavy:
        atoms.append("PART 1")
        for k, (e, xyz, u) in enumerate(heavy):
            fv = 2 + k % n_free
            atoms.append(E.atom_line("I%da" % (k + 1), elements.index("I") + 1, xyz, sof="%d1" % fv, u=u))
            hnames.append(k)
        atoms.append("PART 2")
        for k, (e, xyz, u) in enumerate(heavy):
            fv = 2 + k % n_free
            shifted = [xyz[0] + rng.uniform(-0.012, 0.012), xyz[1] + rng.uniform(0.012, 0.03), xyz[2] + rng.uniform(-0.012, 0.012)]
            atoms.append(E.atom_line("I%db" % (k + 1), elements.index("I") + 1, shifted, sof="-%d1" % fv, u=u))
        atoms.append("PART 0")
    else:
        for k, (e, xyz, u) in enumerate(heavy):
            atoms.append(E.atom_line("I%d" % (k + 1), elements.index("I") + 1, xyz, u=u))
    return "\n".join(lines + extra + atoms + ["HKLF 4", "END", ""])


def hkl(text, rel=0.08, absolute=20.0, d_min=0.9, seed=1):
    xs = build.build(text).xray_structure
    fc = xs.structure_factors(d_min=d_min, algorithm="direct").f_calc()
    i = fc.as_intensity_array()
    k = 3000.0 / flex.max(i.data())
    rng = random.Random(seed)
    data, sigmas = flex.double(), flex.double()
    for v in i.data():
        s = rel * k * v + absolute
        data.append(k * v + rng.gauss(0.0, s))
        sigmas.append(s)
    obs = i.customized_copy(data=data, sigmas=sigmas)
    f = io.StringIO()
    obs.export_as_shelx_hklf(file_object=f, normalise_if_format_overflow=True)
    return f.getvalue(), k


def run(case):
    symbol, n_heavy, disorder, restraints, seed = CASES[case]
    wd = OUT / "synth" / case
    wd.mkdir(parents=True, exist_ok=True)
    text = ins_text(symbol, n_heavy, disorder, restraints, seed)
    data, k = hkl(text)
    # Fo^2 = osf^2 Fc^2: the first FVAR is the square root of the scale the data were made with (the first batch of
    # these inputs, with FVAR 1.0, started SHELXL at a wrong scale and was not used)
    text = text.replace("FVAR 1.0 ", "FVAR %.7f " % (k ** 0.5), 1)
    (wd / "t.ins").write_text(text, encoding="latin-1")
    (wd / "t.hkl").write_text(data, encoding="latin-1")
    r2_plugin.cached_run(wd, "t", flags=("-t1",), mem="2g")
    C.dump("synth_" + case, "synth/%s/t.ins" % case, "synth/%s/t.hkl" % case)
    S = L.load("synth_" + case)
    shx = L.shelxl_su(S, (wd / "t.lst").read_text(encoding="latin-1"))
    result = V.evaluate(S, shx)
    # the su of the iodine atoms along the polar axes, in A: SHELXL, takanawa's row, the row made from the diagonal
    cell = S["c"]["cell"]
    axes = ["xyz"[int(np.argmax(np.abs(v)))] for v in S["c"]["directions"]]
    old = S["rows"].T @ S["rows"]
    dr = V.diag_rows(S)
    su_old = L.su_of(S, S["N0"] + old, damp=0.7)
    su_new = L.su_of(S, S["N0"] + dr.T @ dr, damp=0.7)
    detail = {}
    for a in axes:
        for i, name in enumerate(S["names"]):
            if name.startswith(a + " I") and shx[i] == shx[i]:
                detail[name] = dict(shelxl=float(shx[i]) * cell["xyz".index(a)], old=float(su_old[i]) * cell["xyz".index(a)],
                                    new=float(su_new[i]) * cell["xyz".index(a)])
    result["iodine_polar_su_A"] = detail
    result["cell"] = cell
    result["group"] = S["c"]["space_group"]
    (wd / "summary.json").write_text(json.dumps(result, indent=1, default=str))
    print(case, S["c"]["space_group"], {k: v["all"] for k, v in result.items() if isinstance(v, dict) and "all" in v}, flush=True)


def recount(cases):
    """The counts of `run` again from the states and the .lst files already there (nothing runs: no takanawa, no SHELXL):
    the criteria of compare.py (no lower limit on SHELXL's su, su of isotropic U read) and, as in the first version,
    only SHELXL's su of 5e-4 or more without the su of isotropic U.  Writes synth/CASE/summary_recount.json."""
    for case in cases:
        wd = OUT / "synth" / case
        S, shx = V.recount_state("synth_" + case, wd / "t.lst")
        _, shx_first = V.recount_state("synth_" + case, wd / "t.lst", iso=False)
        now, first = V.evaluate(S, shx), V.evaluate(S, shx_first, floor=5e-4)
        cell = S["c"]["cell"]
        axes = ["xyz"[int(np.argmax(np.abs(v)))] for v in S["c"]["directions"]]
        old = S["rows"].T @ S["rows"]
        dr = V.diag_rows(S)
        su_old = L.su_of(S, S["N0"] + old, damp=0.7)
        su_new = L.su_of(S, S["N0"] + dr.T @ dr, damp=0.7)
        detail = {}
        for a in axes:
            for i, name in enumerate(S["names"]):
                if name.startswith(a + " I") and shx[i] == shx[i]:
                    detail[name] = dict(shelxl=float(shx[i]) * cell["xyz".index(a)],
                                        old=float(su_old[i]) * cell["xyz".index(a)],
                                        new=float(su_new[i]) * cell["xyz".index(a)])
        result = dict(now=now, first=first, iodine_polar_su_A=detail, cell=cell, group=S["c"]["space_group"])
        (wd / "summary_recount.json").write_text(json.dumps(result, indent=1, default=str))
        print(case, {v: (now[v]["all"], first[v]["all"]) for v in now}, flush=True)


if __name__ == "__main__":
    if sys.argv[1] == "recount":
        recount(sys.argv[2:])
    else:
        for name in sys.argv[1:]:
            run(name)
